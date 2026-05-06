from itertools import chain
import os
import math
import json
import numpy as np
np.set_printoptions(threshold=np.inf)

def ptm_func(x, d0):
    return 1.0 / (1 + (x / d0)**2.0)
ptm_func_vec = np.vectorize(ptm_func)

def calc_d0(L, pair_type):
    L = float(L); min_value = 2.0 if pair_type == 'nucleic_acid' else 1.0
    d0 = 1.24 * (L - 15)**(1.0/3.0) - 1.8 if L > 27 else 1.0
    return max(min_value, d0)

def calc_d0_array(L, pair_type):
    L = np.array(L, dtype=float); L = np.maximum(26, L)
    min_value = 2.0 if pair_type == 'nucleic_acid' else 1.0
    return np.maximum(min_value, 1.24 * (L - 15)**(1.0/3.0) - 1.8)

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

# small inits
def init_chainpairdict_zeros(chainlist):
    return {c1: {c2: 0 for c2 in chainlist if c1 != c2} for c1 in chainlist}

def init_chainpairdict_npzeros(chainlist, arraysize):
    return {c1: {c2: np.zeros(arraysize) for c2 in chainlist if c1 != c2} for c1 in chainlist}

def init_chainpairdict_set(chainlist):
    return {c1: {c2: set() for c2 in chainlist if c1 != c2} for c1 in chainlist}

def classify_chains(chains, residue_types):
    nuc = {"DA","DC","DT","DG","A","C","U","G"}
    chain_types = {}
    _, first_idx = np.unique(chains, return_index=True)
    unique_chains = chains[np.sort(first_idx)]
    for chain in unique_chains:
        idx = np.where(chains == chain)[0]; rr = residue_types[idx]
        chain_types[chain] = 'nucleic_acid' if sum(r in nuc for r in rr) > 0 else 'protein'
    return chain_types

def compute_metrics(json_file, model_file, pae_cutoff, dist_cutoff, regions=None, load_file=None):
    """
    regions example:
      {'A':[10,50], 'B':[1,120]}    -> range (inclusive)
      {'A':[10,12,15]}             -> include residues with these sequence numbers in chain A
      {'A': boolean_array}        -> boolean mask length == total residues (True=keep); will be intersected with chain
    If load_file exists, metrics are loaded from it.
    """
    if load_file and os.path.exists(load_file):
        with open(load_file) as f: return json.load(f)

    pae_file_path = json_file; pdb_path = model_file
    pae_cutoff = float(pae_cutoff); dist_cutoff = float(dist_cutoff)
    af2 = ('.pdb' in pdb_path and pae_file_path.endswith('.json'))
    af3 = ('.cif' in pdb_path and pae_file_path.endswith('.json'))
    boltz = pae_file_path.endswith('.npz')
    cif = '.cif' in pdb_path

    residues=[]; cb_residues=[]; chains=[]; atomsitefield_dict={}; atomsitefield_num=0; token_mask=[]
    residue_set = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL","DA","DC","DT","DG","A","C","U","G"}

    with open(pdb_path) as PDB:
        for line in PDB:
            if line.startswith('_atom_site.'):
                atomsitefield_dict[line.strip().split('.')[-1]] = atomsitefield_num; atomsitefield_num += 1; continue
            if line.startswith('ATOM') or line.startswith('HETATM'):
                atom = parse_cif_atom_line(line, atomsitefield_dict) if cif else parse_pdb_atom_line(line)
                if atom is None:
                    token_mask.append(0); continue
                if atom['atom_name'] == 'CA' or 'C1' in atom['atom_name']:
                    token_mask.append(1)
                    residues.append({'atom_num': atom['atom_num'], 'coor': np.array([atom['x'],atom['y'],atom['z']]), 'res': atom['residue_name'], 'chainid': atom['chain_id'], 'resnum': atom['residue_seq_num'], 'residue': f"{atom['residue_name']:3}   {atom['chain_id']:3} {atom['residue_seq_num']:4}"})
                    chains.append(atom['chain_id'])
                if atom['atom_name'] == 'CB' or 'C3' in atom['atom_name'] or (atom['residue_name']=='GLY' and atom['atom_name']=='CA'):
                    cb_residues.append({'atom_num': atom['atom_num'], 'coor': np.array([atom['x'],atom['y'],atom['z']]), 'res': atom['residue_name'], 'chainid': atom['chain_id'], 'resnum': atom['residue_seq_num'], 'residue': f"{atom['residue_name']:3}   {atom['chain_id']:3} {atom['residue_seq_num']:4}"})
                if atom['atom_name'] != 'CA' and 'C1' not in atom['atom_name'] and atom['residue_name'] not in residue_set:
                    token_mask.append(0)

    numres = len(residues)
    if numres == 0: return {}
    CA_atom_num = np.array([r['atom_num'] - 1 for r in residues])
    CB_atom_num = np.array([r['atom_num'] - 1 for r in cb_residues])
    coordinates = np.array([r['coor'] for r in cb_residues])
    chains = np.array(chains)
    _, first_idx = np.unique(chains, return_index=True)
    unique_chains = chains[np.sort(first_idx)]
    token_array = np.array(token_mask)
    residue_types = np.array([r['res'] for r in residues])
    resnums = np.array([r['resnum'] for r in residues])

    distances = np.sqrt(((coordinates[:, None, :] - coordinates[None, :, :]) ** 2).sum(axis=2))
    chain_dict = classify_chains(chains, residue_types)

    regions = regions or {}
    mask_per_chain = {}
    for c in unique_chains:
        val = regions.get(c, None)
        if val is None:
            mask_per_chain[c] = (chains == c)
            continue
        arr = np.array(val)
        if arr.dtype == bool:
            if arr.shape[0] != numres:
                raise ValueError(f'Boolean mask for chain {c} must be length {numres}')
            mask_per_chain[c] = arr & (chains == c)
        elif arr.size == 2 and np.issubdtype(arr.dtype, np.integer):
            start, end = int(arr[0]), int(arr[1])
            mask_per_chain[c] = (chains == c) & (resnums >= start) & (resnums <= end)
        else:
            vals = set(map(int, arr.tolist()))
            mask_per_chain[c] = (chains == c) & np.isin(resnums, list(vals))

    selected_mask = np.zeros(numres, dtype=bool)
    for c in unique_chains:
        selected_mask |= mask_per_chain[c]
    if not selected_mask.any():
        return {}

    if selected_mask.sum() < numres:
        idx = np.where(selected_mask)[0]
        residues = [residues[i] for i in idx]
        coordinates = coordinates[idx]
        chains = chains[idx]
        resnums = resnums[idx]
        residue_types = residue_types[idx]
        cb_plddt = None
        distances = distances[np.ix_(idx, idx)]
        pae_matrix_small = None
        for c in list(mask_per_chain.keys()):
            mask_per_chain[c] = mask_per_chain[c][idx]
        numres = len(residues)
        if numres == 0: return {}
    else:
        idx = np.arange(numres)

    if af2:
        if not os.path.exists(pae_file_path): raise FileNotFoundError('AF2 PAE file does not exist')
        with open(pae_file_path) as file:
            data = json.load(file)
        iptm_af2 = float(data.get('iptm', -1.0))
        plddt = np.array(data.get('plddt', np.zeros(len(residue_types))))
        cb_plddt = plddt.copy()
        pae_matrix = np.array(data.get('pae', data.get('predicted_aligned_error', np.zeros((len(cb_plddt), len(cb_plddt))))))
    elif boltz:
        plddt_file_path = pae_file_path.replace('pae', 'plddt')
        if os.path.exists(plddt_file_path):
            data_plddt = np.load(plddt_file_path)
            raw_plddt = data_plddt['plddt']
            plddt = (100.0 * raw_plddt) if np.max(raw_plddt) <= 1.0 else raw_plddt
            cb_plddt = plddt
        else:
            cb_plddt = np.zeros(len(residue_types))
        if os.path.exists(pae_file_path):
            data_pae = np.load(pae_file_path)
            pae_matrix = data_pae['pae']
        else:
            raise FileNotFoundError('Boltz PAE file does not exist')
    elif af3:
        if not os.path.exists(pae_file_path): raise FileNotFoundError('AF3 PAE file does not exist')
        with open(pae_file_path) as file: data = json.load(file)
        summary_path = pae_file_path.replace("full_data", "summary_confidences")
        with open(summary_path) as file: summ = json.load(file)
        iptm_af3 = float(summ.get('chain_iptm', -1.0)[0])
        atom_plddts = np.array(data.get('atom_plddts', np.zeros(0)))
        if atom_plddts.size:
            cb_plddt = atom_plddts[CB_atom_num] if 'CB_atom_num' in locals() else atom_plddts[:len(residue_types)]
        else:
            cb_plddt = np.zeros(len(residue_types))
        if 'pae' in data:
            pae_matrix = np.array(data['pae'])
        else:
            raise ValueError('no PAE data in AF3 json file')
    else:
        raise ValueError('Wrong PDB or PAE file type')

    if selected_mask.sum() < len(selected_mask):
        pae_matrix = pae_matrix[np.ix_(idx, idx)]
        cb_plddt = np.array(cb_plddt)[idx]
    else:
        pae_matrix = pae_matrix
        cb_plddt = np.array(cb_plddt)

    _, first_idx = np.unique(chains, return_index=True)
    unique_chains = chains[np.sort(first_idx)]

    chain_pair_type = init_chainpairdict_zeros(unique_chains)
    for c1 in unique_chains:
        for c2 in unique_chains:
            if c1 == c2: continue
            chain_pair_type[c1][c2] = 'nucleic_acid' if (chain_dict.get(c1) == 'nucleic_acid' or chain_dict.get(c2) == 'nucleic_acid') else 'protein'

    valid_pair_counts = init_chainpairdict_zeros(unique_chains)
    dist_valid_pair_counts = init_chainpairdict_zeros(unique_chains)
    unique_residues_chain1 = init_chainpairdict_set(unique_chains)
    unique_residues_chain2 = init_chainpairdict_set(unique_chains)
    dist_unique_residues_chain1 = init_chainpairdict_set(unique_chains)
    dist_unique_residues_chain2 = init_chainpairdict_set(unique_chains)
    pDockQ_unique_residues = init_chainpairdict_set(unique_chains)
    pDockQ = init_chainpairdict_zeros(unique_chains)
    pDockQ2 = init_chainpairdict_zeros(unique_chains)
    LIS = init_chainpairdict_zeros(unique_chains)
    pDockQ_cutoff = 8.0

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2: continue
            npairs = 0
            for i in range(numres):
                if not mask_per_chain[chain1][i]: continue
                valid_pairs = (chains == chain2) & (distances[i] <= pDockQ_cutoff) & mask_per_chain[chain2]
                npairs += np.sum(valid_pairs)
                if valid_pairs.any():
                    pDockQ_unique_residues[chain1][chain2].add(i)
                    for residue in np.where(valid_pairs)[0]: pDockQ_unique_residues[chain1][chain2].add(residue)

            if npairs > 0:
                mean_plddt = cb_plddt[list(pDockQ_unique_residues[chain1][chain2])].mean()
                x = mean_plddt * math.log10(npairs)
                pDockQ[chain1][chain2] = 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018
            else:
                pDockQ[chain1][chain2] = 0.0

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2: continue
            npairs = 0; sum_ptm = 0.0
            for i in range(numres):
                if not mask_per_chain[chain1][i]: continue
                valid_pairs = (chains == chain2) & (distances[i] <= pDockQ_cutoff) & mask_per_chain[chain2]
                if valid_pairs.any():
                    npairs += np.sum(valid_pairs)
                    pae_list = pae_matrix[i][valid_pairs]
                    pae_list_ptm = ptm_func_vec(pae_list, 10.0)
                    sum_ptm += pae_list_ptm.sum()
            if npairs > 0:
                mean_plddt = cb_plddt[list(pDockQ_unique_residues[chain1][chain2])].mean()
                mean_ptm = sum_ptm / npairs
                x = mean_plddt * mean_ptm
                pDockQ2[chain1][chain2] = 1.31 / (1 + math.exp(-0.075 * (x - 84.733))) + 0.005
            else:
                pDockQ2[chain1][chain2] = 0.0

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2: continue
            mask = (chains[:, None] == chain1) & (chains[None, :] == chain2)
            mask &= np.outer(mask_per_chain[chain1], mask_per_chain[chain2])
            selected_pae = pae_matrix[mask]
            if selected_pae.size > 0:
                valid_pae = selected_pae[selected_pae < 12]
                LIS[chain1][chain2] = np.mean((12 - valid_pae) / 12) if valid_pae.size else 0.0
            else:
                LIS[chain1][chain2] = 0.0

    iptm_d0chn_byres = init_chainpairdict_npzeros(unique_chains, numres)
    ipsae_d0chn_byres = init_chainpairdict_npzeros(unique_chains, numres)
    ipsae_d0dom_byres = init_chainpairdict_npzeros(unique_chains, numres)
    ipsae_d0res_byres = init_chainpairdict_npzeros(unique_chains, numres)

    iptm_d0chn_asym = init_chainpairdict_zeros(unique_chains)
    ipsae_d0chn_asym = init_chainpairdict_zeros(unique_chains)
    ipsae_d0dom_asym = init_chainpairdict_zeros(unique_chains)
    ipsae_d0res_asym = init_chainpairdict_zeros(unique_chains)

    iptm_d0chn_max = init_chainpairdict_zeros(unique_chains)
    ipsae_d0chn_max = init_chainpairdict_zeros(unique_chains)
    ipsae_d0dom_max = init_chainpairdict_zeros(unique_chains)
    ipsae_d0res_max = init_chainpairdict_zeros(unique_chains)

    n0chn = init_chainpairdict_zeros(unique_chains)
    n0dom = init_chainpairdict_zeros(unique_chains)
    n0dom_max = init_chainpairdict_zeros(unique_chains)
    n0res = init_chainpairdict_zeros(unique_chains)
    n0res_max = init_chainpairdict_zeros(unique_chains)
    n0res_byres = init_chainpairdict_npzeros(unique_chains, numres)

    d0chn = init_chainpairdict_zeros(unique_chains)
    d0dom = init_chainpairdict_zeros(unique_chains)
    d0dom_max = init_chainpairdict_zeros(unique_chains)
    d0res = init_chainpairdict_zeros(unique_chains)
    d0res_max = init_chainpairdict_zeros(unique_chains)
    d0res_byres = init_chainpairdict_npzeros(unique_chains, numres)

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2: continue
            n0chn[chain1][chain2] = int(np.sum(mask_per_chain[chain1]) + np.sum(mask_per_chain[chain2]))
            d0chn[chain1][chain2] = calc_d0(n0chn[chain1][chain2], chain_pair_type[chain1][chain2])
            ptm_matrix_d0chn = ptm_func_vec(pae_matrix, d0chn[chain1][chain2])
            valid_pairs_iptm = mask_per_chain[chain2]
            valid_pairs_matrix = np.outer(mask_per_chain[chain1], mask_per_chain[chain2]) & (pae_matrix < pae_cutoff)
            for i in range(numres):
                if not mask_per_chain[chain1][i]: continue
                valid_pairs_ipsae = valid_pairs_matrix[i]
                iptm_d0chn_byres[chain1][chain2][i] = ptm_matrix_d0chn[i, valid_pairs_iptm].mean() if valid_pairs_iptm.any() else 0.0
                ipsae_d0chn_byres[chain1][chain2][i] = ptm_matrix_d0chn[i, valid_pairs_ipsae].mean() if valid_pairs_ipsae.any() else 0.0
                valid_pair_counts[chain1][chain2] += int(np.sum(valid_pairs_ipsae))
                if valid_pairs_ipsae.any():
                    unique_residues_chain1[chain1][chain2].add(residues[i]['resnum'])
                    for j in np.where(valid_pairs_ipsae)[0]: unique_residues_chain2[chain1][chain2].add(residues[j]['resnum'])
                valid_pairs = mask_per_chain[chain2] & (pae_matrix[i] < pae_cutoff) & (distances[i] < dist_cutoff)
                dist_valid_pair_counts[chain1][chain2] += int(np.sum(valid_pairs))
                if valid_pairs.any():
                    dist_unique_residues_chain1[chain1][chain2].add(residues[i]['resnum'])
                    for j in np.where(valid_pairs)[0]: dist_unique_residues_chain2[chain1][chain2].add(residues[j]['resnum'])

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2: continue
            residues_1 = len(unique_residues_chain1[chain1][chain2])
            residues_2 = len(unique_residues_chain2[chain1][chain2])
            n0dom[chain1][chain2] = residues_1 + residues_2
            d0dom[chain1][chain2] = calc_d0(n0dom[chain1][chain2], chain_pair_type[chain1][chain2])
            ptm_matrix_d0dom = ptm_func_vec(pae_matrix, d0dom[chain1][chain2])
            valid_pairs_matrix = np.outer(mask_per_chain[chain1], mask_per_chain[chain2]) & (pae_matrix < pae_cutoff)
            n0res_byres_all = np.sum(valid_pairs_matrix, axis=1)
            d0res_byres_all = calc_d0_array(n0res_byres_all, chain_pair_type[chain1][chain2])
            n0res_byres[chain1][chain2] = n0res_byres_all
            d0res_byres[chain1][chain2] = d0res_byres_all
            for i in range(numres):
                if not mask_per_chain[chain1][i]: continue
                valid_pairs = valid_pairs_matrix[i]
                ipsae_d0dom_byres[chain1][chain2][i] = ptm_matrix_d0dom[i, valid_pairs].mean() if valid_pairs.any() else 0.0
                ptm_row_d0res = ptm_func_vec(pae_matrix[i], d0res_byres[chain1][chain2][i])
                ipsae_d0res_byres[chain1][chain2][i] = ptm_row_d0res[valid_pairs].mean() if valid_pairs.any() else 0.0

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2: continue
            inter = iptm_d0chn_byres[chain1][chain2]; max_index = int(np.argmax(inter))
            iptm_d0chn_asym[chain1][chain2] = inter[max_index]
            inter = ipsae_d0chn_byres[chain1][chain2]; max_index = int(np.argmax(inter))
            ipsae_d0chn_asym[chain1][chain2] = inter[max_index]
            inter = ipsae_d0dom_byres[chain1][chain2]; max_index = int(np.argmax(inter))
            ipsae_d0dom_asym[chain1][chain2] = inter[max_index]
            inter = ipsae_d0res_byres[chain1][chain2]; max_index = int(np.argmax(inter))
            ipsae_d0res_asym[chain1][chain2] = inter[max_index]
            n0res[chain1][chain2] = int(n0res_byres[chain1][chain2][max_index])
            d0res[chain1][chain2] = float(d0res_byres[chain1][chain2][max_index])
            if chain1 > chain2:
                iptm_d0chn_max[chain1][chain2] = iptm_d0chn_max[chain2][chain1] = max(iptm_d0chn_asym[chain1][chain2], iptm_d0chn_asym[chain2][chain1])
                ipsae_d0chn_max[chain1][chain2] = ipsae_d0chn_max[chain2][chain1] = max(ipsae_d0chn_asym[chain1][chain2], ipsae_d0chn_asym[chain2][chain1])
                ipsae_d0dom_max[chain1][chain2] = ipsae_d0dom_max[chain2][chain1] = max(ipsae_d0dom_asym[chain1][chain2], ipsae_d0dom_asym[chain2][chain1])
                n0dom_max[chain1][chain2] = n0dom[chain1][chain2]; n0dom_max[chain2][chain1] = n0dom[chain2][chain1]
                d0dom_max[chain1][chain2] = d0dom[chain1][chain2]; d0dom_max[chain2][chain1] = d0dom[chain2][chain1]
                ipsae_d0res_max[chain1][chain2] = ipsae_d0res_max[chain2][chain1] = max(ipsae_d0res_asym[chain1][chain2], ipsae_d0res_asym[chain2][chain1])
                n0res_max[chain1][chain2] = n0res[chain1][chain2]; n0res_max[chain2][chain1] = n0res[chain2][chain1]
                d0res_max[chain1][chain2] = d0res[chain1][chain2]; d0res_max[chain2][chain1] = d0res[chain2][chain1]

    results = {}
    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 >= chain2: continue
            key = f"{chain1}-{chain2}"
            sum_pae = 0.0; count = 0; unique_res_set = set()
            for i in range(numres):
                if not mask_per_chain[chain1][i]: continue
                valid = mask_per_chain[chain2] & (distances[i] < dist_cutoff)
                sum_pae += pae_matrix[i, valid].sum()
                count += int(np.sum(valid))
                if np.any(valid): unique_res_set.add(i); unique_res_set.update(np.where(valid)[0])
            avg_ipae = float(sum_pae / count) if count > 0 else 15.0
            avg_iplddt = float(np.mean(cb_plddt[list(unique_res_set)])) if unique_res_set else 0.0
            ipsae_val = float(ipsae_d0res_max[chain1][chain2])
            pdockq_val = float(max(pDockQ[chain1][chain2], pDockQ[chain2][chain1]))
            pdockq2_val = float(max(pDockQ2[chain1][chain2], pDockQ2[chain2][chain1]))
            iptm_val = 0
            if af2:
                iptm_val = float(iptm_af2)
            elif af3:
                iptm_val = float(iptm_af3)
            results[key] = {'iplddt': avg_iplddt, 'ipae': avg_ipae, 'ipsae': ipsae_val, 'pdockq': pdockq_val, 'pdockq2': pdockq2_val, 'iptm': iptm_val}

    return results
