# RFdiffusion Custom Potential Modifications

This study uses a modified fork of Sergey Ovchinnikov's RFdiffusion repository:
[https://github.com/DmitriiGromak/RFdiffusion](https://github.com/DmitriiGromak/RFdiffusion) (pinned as a git submodule at `external/RFdiffusion`).

## Summary of Changes

For Batches 3 and 4 of backbone generation (1,200 total backbones across 4 batches), we implemented a custom guiding potential that favors backbone atom alignment to the C2′ atoms of Z-DNA/Z-RNA bound to the ADAR1 Zα domain.

### Modified Files
- `potentials/potentials.py`: Added custom C2′-alignment potential class.
- `potentials/manager.py`: Registered the custom potential in the potential manager.
- `inference/model_runners.py`: Minor integration updates for potential evaluation during inference.
- `diffusion.ipynb`: Notebook configured for running the 4-batch Zα binder generation workflow.

## Inspecting or Applying the Patch

To inspect the exact diff against upstream RFdiffusion, view `zalpha_c2prime_potential.patch` in this directory. To apply it to a fresh upstream clone:

```bash
git apply /path/to/rfdiffusion_mod/zalpha_c2prime_potential.patch
```
