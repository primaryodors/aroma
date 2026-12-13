# Standalone receptor membrane simulations

The membrane workflow reads active and inactive receptor models from the selected data root's `pdbs/` directory. The inactive model is an analysis reference. A production trajectory starts from one ligand pose and the active receptor model, in hydrated POPC with approximately 0.15 M salt.

Use Python 3.10 or later with NumPy, SciPy, RDKit, and natsort for the driver, and put GROMACS on `PATH`. The tested setup used GROMACS 2023.3, AmberTools 26, and ParmEd 4.3.1. Pass `--tools` for a directory containing `env/bin/antechamber`, `env/bin/parmchk2`, `env/bin/tleap`, and `env/bin/python` with ParmEd. The supplied POPC PDB must use Lipid21's linked PA, PC, and OL residues, explicit water, a `CRYST1` line, and a `TER` entry between molecules. Pass its path with `--membrane`, or place it at `reference/input_POPC_128.pdb` under the tools directory.

From the repository root, run a single pose with the following arguments.

```sh
python3 analysis/agonist_prediction/or3a1_md.py \
  --root /path/to/aroma-data --tools /path/to/md-tools \
  --membrane /path/to/input_POPC_128.pdb --receptor OR3A1 \
  --condition helional --pose /path/to/helional.model1.pdb \
  --sdf /path/to/helional.sdf --ps 10 --threads 2 --output /path/to/runs
```

The panel driver uses `bin/aromadock`, the data root's empirical pair catalogue, and its SDFs. Use a fresh output directory to freeze a new panel. Add `--plan-only` to inspect the selected pairs or `--dock-only` to stop after measuring the starting poses.

```sh
OPENBLAS_NUM_THREADS=1 python3 analysis/agonist_prediction/membrane_panel.py \
  --root /path/to/aroma-data --tools /path/to/md-tools \
  --output /path/to/panel-runs --receptors 24
```

The driver alternates families and prioritizes documented antagonists, shared assay references, moderate to very strong agonists, and structurally similar comparators. It skips pairs with identical molecular connectivity. It stores the selected pairs in `panel.json` before docking and uses the same receptor-specific pocket settings for both ligands. The results record per-pair failures and update as trajectories finish. Repeating the command with the same inputs reuses finished stages.

Each ligand gets 5 ps of restrained constant-volume equilibration, 10 ps of restrained semi-isotropic pressure equilibration, and 10 ps of unrestrained dynamics. All three stages use a 310.15 K thermostat setpoint. A TM bridge requires two ligand heavy atoms within the cutoff of side chains on each helix and at least three distinct ligand atoms overall. The matched comparison counts receptors per metric. Each short trajectory measures pose and receptor geometry over its sampled window.
