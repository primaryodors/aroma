# OR7D4 assay audit

The standalone OR7D4 model has the reference RT residues Arg88 and Thr133. Keller and colleagues reported activation by androstenone and androstadienone, and no detected response to 64 other odorants or the two solvents under their conditions. The WM variant has lower activity and is a separate assay construct. [Keller et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17873857/)

The raw evidence export lists 52 reference OR7D4 ligands as very weak agonists solely through legacy annotations attributed to Keller et al. Those annotations report adjusted curve tops from 0.1 to 0.4 and explicitly mark them as unverified against the publication. Two further legacy entries name the reported steroid agonists. The other 24 positive observations in the export include 19 androstenone and three androstadienone records. These counts describe records and can include multiple reports of the same experiment.

The remaining two positive observations are acetophenone and galaxolide. Each is a curated single-concentration call at 100 µM, with one and two replicates respectively. The curated catalogue marks acetophenone as ungraded and galaxolide as non-agonist, retaining the conflicting positive source for galaxolide. [Mainland et al. dataset](https://doi.org/10.1038/sdata.2015.2) · [M2OR curation](https://doi.org/10.1093/nar/gkad886)

The curated OR7D4 evaluation has four positive records for two steroid compounds. All four landed in the same test fold, leaving no OR7D4 positives in its training folds, and the dock-free benchmark missed all four. The 52 unverified weak annotations contribute no positive labels to that evaluation. The difference between the raw export and the curated catalogue can be inspected without changing either file.

The older ligand catalogue left both steroids' stereochemistry unspecified, and the generated SDFs had different stereocenters from the compounds in the assay. The current catalogue and SDFs encode 5α-androst-16-en-3-one and androsta-4,16-dien-3-one. The MD workflow checks assigned stereochemistry in the docked coordinates before parameterizing a ligand. [Androstenone structure](https://pubchem.ncbi.nlm.nih.gov/compound/6852393) · [Androstadienone structure](https://pubchem.ncbi.nlm.nih.gov/compound/92979)

```sh
python3 analysis/agonist_prediction/or7d4_assay_audit.py \
  --published /path/to/published.json --pairs data/pairs.json
```

## Androstadienone docking recovery

The [alternate active model](../../pdbs/OR7/OR7D4.active.androstadienone.pdb) rotates the Thr203 and Tyr278 side chains of the standalone model. The backbone, residue identities, and disulfides retain their original coordinates. The serialized geometry passes the receptor steric and covalent geometry audit.

Starting both models from the same androstadienone conformer, the original rejected the sampled pose and the alternate accepted a pose at −4.40 kcal/mol. A rerun with the supplied repository configuration produced a pose at −5.36 kcal/mol. Both accepted poses preserve the ligand stereochemistry and bridge TM3, TM5, and TM6 to TM7 at a 4.5 Å contact cutoff. This was a targeted recovery using a known agonist and a guided starting position. Use the alternate with the supplied configuration from the repository root.

```sh
mkdir -p tmp
AROMA_RANDOM_SEED=61573 nice -n 10 bin/aromadock \
  analysis/agonist_prediction/dock_recovery/or7d4_androstadienone.config --ns
```
