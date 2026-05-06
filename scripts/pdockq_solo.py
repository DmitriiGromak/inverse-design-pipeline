from itertools import chain
import os
import math
import json
import numpy as np

def parse_pdb_atom_line(line):
    atom_num = int(line[6:11].strip()); atom_name = line[12:16].strip(); residue_name = line[17:20].strip()
    if residue_name == 'LIG': return None
    chain_id = line[21].strip(); residue_seq_num = int(line[22:26].strip())
    x = float(line[30:38].strip()); y = float(line[38:46].strip()); z = float(line[46:54].strip())
    return {'atom_num': atom_num, 'atom_name': atom_name, 'residue_name': residue_name,
            'chain_id': chain_id, 'residue_seq_num': residue_seq_num, 'x': x, 'y': y, 'z': z}

def parse_cif_atom_line(line, fielddict):
    linelist = line.split()
    atom_num = int(linelist[fielddict['id']]); atom_name = linelist[fielddict['label_atom_id']]
    residue_name = linelist[fielddict['label_comp_id']]
    chain_id = linelist[fielddict['auth_asym_id']] if 'auth_asym_id' in fielddict else linelist[fielddict['label_asym_id']]
    residue_seq_num = linelist[fielddict['label_seq_id']]
    if residue_seq_num == '.': return None
    x = float(linelist[fielddict['Cartn_x']]); y = float(linelist[fielddict['Cartn_y']]); z = float(linelist[fielddict['Cartn_z']])
    return {'atom_num': atom_num, 'atom_name': atom_name, 'residue_name': residue_name,
            'chain_id': chain_id, 'residue_seq_num': int(residue_seq_num), 'x': x, 'y': y, 'z': z}

def compute_metrics(json_file, model_file, pae_cutoff, dist_cutoff, regions=None, load_file=None):
    if load_file and os.path.exists(load_file):
        with open(load_file) as f: return json.load(f)

    pae_file_path = json_file
    pdb_path = model_file
    cif = '.cif' in pdb_path
    af2 = ('.pdb' in pdb_path and pae_file_path.endswith('.json'))
    af3 = ('.cif' in pdb_path and pae_file_path.endswith('.json'))
    boltz = pae_file_path.endswith('.npz')

    residues = []
    cb_residues = []
    chains = []
    atomsitefield_dict = {}; atomsitefield_num = 0

    with open(pdb_path) as PDB:
        for line in PDB:
            if cif and line.startswith('_atom_site.'):
                atomsitefield_dict[line.strip().split('.')[-1]] = atomsitefield_num
                atomsitefield_num += 1
                continue
            if line.startswith('ATOM') or line.startswith('HETATM'):
                atom = parse_cif_atom_line(line, atomsitefield_dict) if cif else parse_pdb_atom_line(line)
                if atom is None: continue

                if atom['atom_name'] == 'CA' or "C1'" in atom['atom_name']:
                    residues.append({'coor': np.array([atom['x'], atom['y'], atom['z']]),
                                     'chainid': atom['chain_id'], 'resnum': atom['residue_seq_num']})
                    chains.append(atom['chain_id'])

                if atom['atom_name'] == 'CB' or "C3'" in atom['atom_name'] or (atom['residue_name'] == 'GLY' and atom['atom_name'] == 'CA'):
                    cb_residues.append({'atom_num': atom['atom_num'],
                                        'coor': np.array([atom['x'], atom['y'], atom['z']])})

    if len(residues) == 0: return {}
    numres = len(residues)
    coordinates = np.array([r['coor'] for r in cb_residues])
    chains = np.array(chains)
    resnums = np.array([r['resnum'] for r in residues])
    unique_chains = np.unique(chains)
    if len(unique_chains) < 2: return {}

    distances = np.sqrt(np.sum((coordinates[:, np.newaxis, :] - coordinates[np.newaxis, :, :]) ** 2, axis=2))

    regions = regions or {}
    mask_per_chain = {}
    for c in unique_chains:
        val = regions.get(c, None)
        if val is None:
            mask_per_chain[c] = (chains == c)
            continue
        arr = np.array(val)
        if arr.dtype == bool:
            if len(arr) != numres:
                raise ValueError(f'Boolean mask for chain {c} must be length {numres}')
            mask_per_chain[c] = arr & (chains == c)
        elif arr.size == 2 and np.issubdtype(arr.dtype, np.integer):
            start, end = int(arr[0]), int(arr[1])
            mask_per_chain[c] = (chains == c) & (resnums >= start) & (resnums <= end)
        else:
            vals = set(map(int, arr.tolist()))
            mask_per_chain[c] = (chains == c) & np.isin(resnums, list(vals))

    CB_atom_num = np.array([r['atom_num'] - 1 for r in cb_residues]) if cb_residues else np.array([])
    cb_plddt = np.zeros(numres)

    if af2 or af3:
        if not os.path.exists(pae_file_path):
            raise FileNotFoundError('PAE/JSON file not found')
        with open(pae_file_path) as f:
            data = json.load(f)
        if af2:
            plddt = data.get('plddt', None)
            if plddt is not None:
                cb_plddt = np.array(plddt)
        elif af3:
            atom_plddts = data.get('atom_plddts', None)
            if atom_plddts is not None and len(atom_plddts) > 0 and len(CB_atom_num) == numres:
                cb_plddt = np.array(atom_plddts)[CB_atom_num]
    elif boltz:
        plddt_file_path = pae_file_path.replace('pae', 'plddt')
        if os.path.exists(plddt_file_path):
            data_plddt = np.load(plddt_file_path)
            raw_plddt = data_plddt['plddt']
            cb_plddt = raw_plddt * 100.0 if np.max(raw_plddt) <= 1.0 else raw_plddt

    chain_indices = {c: np.where(chains == c)[0] for c in unique_chains}

    results = {}
    unique_chains_sorted = sorted(unique_chains)

    for i in range(len(unique_chains_sorted)):
        for j in range(i + 1, len(unique_chains_sorted)):
            chain1 = unique_chains_sorted[i]
            chain2 = unique_chains_sorted[j]
            key = f"{chain1}-{chain2}"

            idx1 = chain_indices[chain1]
            idx2 = chain_indices[chain2]

            dist12 = distances[np.ix_(idx1, idx2)]
            close = dist12 <= 8.0
            npairs_full = int(close.sum())

            if npairs_full > 0:
                contact1 = np.any(close, axis=1)
                contact2 = np.any(close, axis=0)
                interface_idx = np.concatenate((idx1[contact1], idx2[contact2]))
                mean_plddt = float(cb_plddt[interface_idx].mean())
                x = mean_plddt * math.log10(npairs_full)
                pdockq = 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018
            else:
                pdockq = 0.0

            mask1 = mask_per_chain[chain1][idx1]
            mask2 = mask_per_chain[chain2][idx2]
            idx1_masked = idx1[mask1]
            idx2_masked = idx2[mask2]

            npairs_masked = 0
            if len(idx1_masked) > 0 and len(idx2_masked) > 0:
                dist_masked = distances[np.ix_(idx1_masked, idx2_masked)]
                npairs_masked = int((dist_masked <= 8.0).sum())

            results[key] = {'pdockq': float(pdockq), 'res_pairs': int(npairs_masked)}

    return results