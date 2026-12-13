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

## Empirical expansion and calibration

Expand a completed pilot panel using both assay classes for each receptor. The example targets three usable trajectories per class, including the pilot. Before passing an archived pose to MD, the driver checks the completed dock report, the atom order, bond lengths, and assigned stereochemistry against the current ligand SDF, and a 2 Å minimum heavy-atom separation after alignment to the active receptor. It tries fresh docking when both archives lack a compatible pose. Use a new output directory for a fresh selection or keep the original directory to resume with the same manifest. Add `--retry-failures` when resuming to revisit unsuccessful cases.

```sh
OPENBLAS_NUM_THREADS=1 python3 analysis/agonist_prediction/empirical_md_panel.py \
  --root /path/to/aroma-data --tools /path/to/md-tools \
  --base /path/to/panel-runs --output /path/to/expanded-md
OPENBLAS_NUM_THREADS=1 python3 analysis/agonist_prediction/empirical_md_accuracy.py \
  --root /path/to/aroma-data --run /path/to/expanded-md
```

The dock-free benchmark uses ligand conformers and pocket geometry from the standalone active and inactive models. The optional placement calculation tests conformer fits against these maps. Outer validation folds keep every occurrence of a chemical cluster together across receptors. Assay-neighbor features use only training ligands from other clusters. Inner validation folds set cutoffs, giving priority to recall on experimentally observed moderate to very strong agonists.

```sh
OPENBLAS_NUM_THREADS=1 python3 analysis/agonist_prediction/empirical_receptor_screen.py \
  --root /path/to/aroma-data --output /path/to/empirical-screen --placement --selective
```

Use a fresh output directory after changing the assay catalogue or receptor structures. The driver caches features in the output directory. The `--selective` experiment compares receptor-specific cutoffs with a pooled cutoff on the same held-out predictions. A receptor qualifies when its inner folds contain at least eight agonist clusters and twelve non-agonist clusters, its AUROC is at least 0.70, and the cutoff improves balanced accuracy by at least two percentage points at the required recall.

On 3,171 scored records from 24 receptors, the pooled and selective cutoffs gave 78.2% and 77.5% balanced accuracy, with 41 and 47 misses among 390 moderate to very strong agonists, respectively. Moving halfway from the pooled cutoff to each selective cutoff gave 78.2% balanced accuracy and 42 misses. Individual gains were larger. OR1D2 improved from 55.1% to 66.6% with four additional moderate-to-very-strong misses. OR7A17 improved from 75.4% to 80.5% with zero misses of that strength under either cutoff. These are experimental operating points. The dock-list prediction does not use them.

The benchmark also reports the equal-weight mean of the pocket and chemistry model scores, with its own inner-fold cutoff. The blend gave 78.5% balanced accuracy and 39 moderate-to-very-strong misses. The chemistry model alone gave 79.3% balanced accuracy and 43 such misses.

A pocket-centered OR56B4 trial rotated the His111 and Phe114 side chains while holding the original backbone fixed. In matched searches, the trial accepted delta-decalactone at −5.13 kcal/mol with zero reported clash, and the original rejected the sampled poses. Under the standard pocket search, the trial rejected the sampled poses, while a longer run on the original model accepted a stereochemically verified pose at −2.43 kcal/mol. The standard model remains the reference.

See the [OR7D4 assay audit](OR7D4_ASSAY_AUDIT.md) for the provenance of the legacy weak-response annotations.
