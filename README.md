
https://www.primaryodors.org

# Dependencies

## Build, docking, and receptor modeling

The package names below are for Ubuntu 24.04. Install these for the native tools, `dock.sh`, and the default REEC workflows in `hm/dohm.py` and `hm/fixfail.py`.

```sh
sudo apt install build-essential bash coreutils findutils grep sed debianutils \
    python3 php-cli openbabel python3-biopython python3-numpy python3-natsort python3-rdkit
```

- `build-essential` provides GNU Make and GCC for all native Make targets, including developer utilities and regression binaries. The C++ build uses C++14, OpenMP, and link-time optimization. The benchmark clock also uses GCC's C compiler and the system dynamic loader library.
- The shell wrappers and test harness use Bash and the GNU command-line utilities above. The native SMILES fallback uses `which` from `debianutils` and `timeout` from `coreutils`.
- `php-cli` provides `php` for data tools and for ligand ordering in commands such as `./dock.sh all top noi`.
- `openbabel` provides the `obabel` command used by ligand utilities and the native SMILES fallback. `python3-rdkit` provides the RDKit Python interface used for ligand preparation and includes its native library and data packages through APT.
- `python3-biopython` provides `Bio` for sequence alignment in the default modeler and for tree processing. `python3-numpy` provides `numpy` for side-chain orientation, benchmarks, and analysis. `python3-natsort` provides `natsort` for receptor and alignment ordering.

If you see `ModuleNotFoundError: No module named 'Bio'`, check the Python executable that launches the workflow.

```sh
python3 -c 'import sys; print(sys.executable, flush=True); import Bio; print(Bio.__version__)'
```

For Ubuntu's `/usr/bin/python3`, install `python3-biopython` with APT. Inside an active virtual environment, use that interpreter's `python3 -m pip install biopython numpy natsort rdkit` for the four core Python libraries. Ubuntu provides `python3-venv` for creating environments.

## Analysis, maintenance, and alternate tooling

| Workflow | Additional software |
| --- | --- |
| Fetching structures in `phew`, `www/getpdbs.php`, and `hm/build_alignment_file.py` | `wget` for the native and PHP download commands, `ca-certificates` for HTTPS, and network access to the configured structure repositories. The Python alignment downloader uses its standard library for HTTPS. |
| Thermal monitoring and benchmarks | `lm-sensors` provides `sensors`, and the guarded runners use `sensors -j` with a usable CPU temperature sensor on the execution host. `hm/performance_ablation.py` uses `taskset` from `util-linux` for CPU affinity. If `lm-sensors` is unavailable, monitor CPU temperature during concurrent docks by other means. |
| Alternate modeling backend | Install MODELLER into the Python environment running `--backend modeller`, `hm/relax_model.py`, or the local `hm/custtpltest.py`. Follow the vendor's installation and license registration steps. [MODELLER installation](https://www.salilab.org/modeller/download_installation.html) |
| Receptor tree generation | `clustalw` supplies the ClustalW 2.1 command used by `data/btree.php` and `analysis/receptor_phylogeny/`. Install IQ-TREE 3 for likelihood analyses under `analysis/receptor_phylogeny/` and pass its executable with `--iqtree` where prompted. The analysis was run with IQ-TREE 3.1.4. [IQ-TREE 3 releases](https://github.com/iqtree/iqtree3/releases) |
| Plots and local placement review | `python3-matplotlib` for `hm/reec_review.py --plot` and phylogeny rendering. `python3-scipy` for the local `out/OR1D2_placement_review_2026-11-11/seed_from_template.py`. In a virtual environment the packages are `matplotlib` and `scipy`. |
| Alternate builds and debugger configurations | `cmake` 3.14 or later and GCC for the `src/classes/` library with coverage. The local Code::Blocks project uses `codeblocks` and GCC. The local VS Code launch settings use Makefile Tools, C/C++ with `gdb`, and CodeLLDB. The single-file task selects `clang`. Install `lldb` for standalone LLDB debugging and `valgrind` if using the Makefile's Valgrind workflow. |

## Web application and browser tests

Install these packages alongside the command-line dependencies for the web application. For Apache with PHP loaded as a module, also install `apache2` and `libapache2-mod-php`. A web server configured for PHP-FPM can use `php-fpm` instead.

```sh
sudo apt install php-curl php-gd procps woff2 ca-certificates
```

- PHP cURL supports PubChem image requests. GD with FreeType supports image and chart rendering. When the Montserrat font is absent from the font cache, charts use HTTPS via PHP's `allow_url_fopen` setting and then run `woff2_decompress`.
- PHP must be able to launch subprocesses for the chemistry and repair endpoints. Process status uses `ps` from `procps` and Linux `/proc`.
- The browser loads jQuery 3.6.0, OpenChemLib 5.2.0, and NGL 0.10.4 from their CDNs. The 3D viewer uses WebGL.
- Install `nodejs` to run the JavaScript tests, including the viewer check in `test/unit_tests.sh`. `test/dock_diagram_test.js` also accepts the path to a local OpenChemLib CommonJS bundle for its optional chemistry checks. The PHP integration tests use the `php` CLI and a local loopback port.

When adding a library, external command, or browser asset, update the applicable installation instructions here, including for local tools and tests.


# Performing Docks

First navigate to the AROMA root folder and run `make`. Note all command line tools must be run from this project root folder.

Next, type `./dock.sh` with the receptor as the first argument and the odorant as the second argument. This will attempt to dock the ligand
inside the active and inactive models of the receptor.

In lieu of a receptor, you may specify:
- `all` meaning to run for all receptors;
- `emp` meaning all empirical pairs for the odorant(s);
- `ago` meaning all receptors where each odorant is a known agonist;
- `e1` ~ `e100` meaning only receptors whose rate of expression in the human population is known to be at least the number (percentage) specified.

Regarding expression rates, it was found by Verbeurgt et al (2014) that each olfactory receptor is expressed in a subset of individuals.
They searched whole olfactory mucosa of 26 cadavers for RNA signatures of the ORs and found that some receptors were expressed in all subjects,
while others ranged from common to rare in their expression rates. Therefore, AromaDock allows filtering for only those receptors expressed
at or above some user specified percentage. No subject in the study expressed the full set of all ~400 receptors.

In lieu of an odorant, you may specify:
- `all` meaning all odorants in the database;
- `emp` meaning all empirical pairs (i.e. known agonists and known non-agonists) for the receptor(s);
- `ago` meaning all known agonists of the receptor(s);
- `top` meaning the strongest known agonist of each receptor;
- a perceptual note from the odorants in the database, such as `citrus`, `dairy`, or `acrid`.

You may also optionally specify:
- `noa` meaning do not run an active-state dock;
- `noi` meaning do not run an inactive-state dock;


# Web Application

You may optionally host your own AROMA web interface.

To enable the web app:
- Either set up a local web server or checkout this repository in a folder on a web host.
- Install the packages in [Web application and browser tests](#web-application-and-browser-tests).
- After installing the PHP extensions, restart the service that runs PHP. For Apache with the PHP module, run `sudo apache2ctl -k restart`.
- Then open the `www/symlink.sh` file in a text editor, make sure the destination folder is correct (by default it will show `/var/www/html/`
  which is usually correct for Apache2 installations), make sure you have write permissions in the 
  folder (or use `sudo`), and execute `www/symlink.sh` i n a command line.
- The `data` and `www/assets` folders and all contents must also be recursively made writable by the web user.
- If on a local server, you will now have an instance of the web app at http://127.0.0.1/aroma/ whereas if you are using a web host
  then you may have to configure your hosting to point one of your registered domains or subfolders to the `aroma/www` folder.

If you get a 403 Forbidden error, please make sure that every containing folder of the `aroma/www` folder has public execute access.


# Homology Modeling

To create an active-state homology model, run `python3 hm/dohm.py OR###` from the `aroma/` project root, replacing `OR###` with the receptor ID.
This overwrites the existing active model. Older local `hm*.sh` batch scripts may still point to the retired `hm/dohm.php` entry point.

REEC (Restrained Ensemble Energy Conformer) is the default engine for `hm/dohm.py` and `hm/fixfail.py`. Pass `--backend modeller` to select MODELLER.
Preparation, restraint definitions, postprocessing, and retries live in these scripts and run for both engines.
`hm/modeling_backend.py` adapts the numerical modeling calls. Changes to the workflow stay in the entry point scripts.

You can also adjust an active-state model if a known agonist fails to dock, by running `hm/fixfail.py` from the `aroma/` folder. The receptor ID 
and the docked PDB model are the only required parameters. WARNING: This action WILL OVERWRITE existing active models. An example usage might be:

`python3 hm/fixfail.py OR1A2 out/OR1/OR1A2/OR1A2~nerolidol.active.model1.pdb`

This example will recreate the active-state OR1A2 model using the output PDB as the template and the docked ligand from the PDB as a rigid body.
See https://salilab.org/modeller/9v1/manual/node94.html for more information on rigid bodies. After running `hm/fixfail.py`, it is a good idea to
retry the dock that previously failed in order to check whether the new model is satisfactory. If not, `hm/fixfail.py` can be rerun an unlimited
number of times, retrying the dock after each time.


# Tools

Note: All AROMA tools are designed to be run in a command prompt from the `aroma/` project root folder. Running them from any other working
directory may result in errors, file-not-found messages, exceptions, and undefined behavior.

`bin/aromadock`
The molecular docker.

`bin/cavity_fit`
A tool for placing odorant molecules inside cavities identified by bin/cavity_search.

`bin/cavity_search`
A tool for scanning proteins for ligand binding cavities.

`bin/ic`
A tool for scanning proteins for internal contacts (e.g. inter-residue hydrogen bonds, salt bridges, etc.) as well as limited protein editing,
internal clash minimization, and hydrogen position optimization.

`bin/molsurf`
A tool for estimating the surface are of molecules.

`bin/olfactophore`
A tool for superimposing odorant molecules in space in order to identify the spatial and electrostatic features of collections of odorants,
such as those with a common aroma note or the agonists of a given receptor.

`bin/phew`
Protein Editing and Hydrogenation Workspace. A script interpreter for more advanced protein editing.

`bin/protseq`
Reads a PDB file and outputs the amino acid sequence.

`bin/qc`
Reads a multi-strand PDB file and scans for contacts (e.g. hydrogen bonds, salt bridges, etc.) between two indicated strands.

`bin/ramachandran`
Outputs Ramachandran diagrams of PDB files.

`bin/ringflip`
Edits SDF files, performing "flips" of ring atoms, for example to toggle between chair and boat forms of cyclohexane or hexoses, etc.

`bin/scorpion`
Formerly ScorePDB, a tool that reads a ligand-bound PDB and re-runs the same scoring code as AromaDock to generate .dock format output.

`data/btree.php`
A script to rebuild the phylogenic tree of receptors. WARNING: This script WILL OVERWRITE data/receptor.json and data/treenodes.json!

`data/comparison.py`
A tool for comparing the amino acids at one or more Ballesteros-Weinstein residues across multiple receptors.

`data/conserved.py`
A tool for finding the distribution of aminos at a single Ballesteros-Weinstein position across all receptors.

`data/dyncenter.py`
Used by the docking script. Finds the correct binding site residues (BSRs) for a given receptor+ligand pair.

`data/generate_fasta.php`
Outputs FASTA format for one receptor or all receptors.

`data/gensdf.py`
A tool for adding new odorants to the database or generating 3D SDF structures of existng odorants.

`data/measurebw.py`
A tool for measuring distances between residues in a PDB.

`data/odordupes.php`
A tool for finding possible duplicate entries in the odorants database.

`data/sequence_update.php`
Updates the receptors database with information from the data/sequences_aligned.txt file. WARNING: This script WILL OVERWRITE data/receptor.json.

`hm/dohm.py`
The homology modeling utility. Uses REEC by default; select MODELLER with `--backend modeller`. OR5K receptors use the tracked `pdbs/_validated/OR5K1.active.pdb` template. WARNING: This script WILL OVERWRITE receptor PDB models.

Metal placement remains controlled by ligand odorophore rules during docking. For a geometry check, `python3 hm/dohm.py OR2T11 --coordinate-metals --output tmp/OR2T11.copper-check.pdb` explicitly fits the configured metal site after final coordinate processing. This option defaults off. The diagnostic PDB and its sidecar record the fitted donor geometry.

`hm/fixfail.py`
A script for recreating new active-state homology models based off of failed agonist docks. WARNING: This script WILL OVERWRITE existing models.

`dock.sh`
A shell wrapper for run.py.

`reec.py`
A work in progress. Receptor Energetic Efficacy Calculator. Ultimately a script to examine dock results and make predictions about receptor responses
to odorants.

`run.py`
Accepts a receptor filter and a ligand filter and performs active and inactive docks on one or more matching receptor+ligand pairs.
