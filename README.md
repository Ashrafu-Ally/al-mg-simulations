# Al–Mg Metallic-Glass Simulation Research

A research-code portfolio for computational studies of aluminum–magnesium alloys: constructing periodic cells, running melt/hold/quench molecular-dynamics workflows, managing HPC jobs, and evaluating pair structure with radial distribution functions (RDFs).

> **Scope and evidence note:** this repository contains code from several stages of exploration, not one uniformly validated production workflow. Historical scheduler logs and large restart data are kept locally and excluded from Git. Treat a script's settings as a proposed protocol—not proof that a run completed or produced a glass—unless a corresponding, reviewed result is included.

## Featured workflows

- **Configurable DFTpy/ASE melt–quench and RDF analysis — [`NPT/`](NPT/)**
  - Reusable driver, temperature/volume schedule, checkpointing, serial/MPI job templates, smoke-test templates, and partial-RDF analysis.
  - The driver uses ASE's Langevin dynamics and a *prescribed* cell-volume schedule. Its source explicitly says this is **not a true NPT barostat**.
  - Its `--wt-al` input is **weight percent Al**, not atomic percent.
- **Composition-specific OF-DFT/ASE NPT experiments — [`NPT_Glass/`](NPT_Glass/)**
  - Five 108-atom fcc-derived cells, with Mg fractions set in the scripts as atomic fractions; melt at 1200 K, quench to 300 K over 20 ps, and hold.
  - The corresponding retained scheduler logs show dependency/launcher failures before production for these runs; do not cite them as completed glass results.
- **Classical LAMMPS/EAM input — [`Fall/`](Fall/)**
  - An NPT heating/holding/quenching input and Slurm template. The input's random substitution is 20% Mg by atom count (nominal Al80Mg20), and it references `AlMg.eam.alloy`, which is not included. No matching run output is present in this repository.
- **Earlier composition and protocol explorations — [`Al100/`](Al100/), [`Al10_Mg90/`](Al10_Mg90/), [`Al25_Mg75/`](Al25_Mg75/), [`Al50_Mg50/`](Al50_Mg50/), [`Al75_Mg25/`](Al75_Mg25/), [`Al90_Mg10/`](Al90_Mg10/), [`Mg100/`](Mg100/), [`Quench/`](Quench/), [`npt/`](npt/), and [`Nov/`](Nov/)**
  - These preserve earlier scripts, composition sweeps, temperature ramps, and exploratory attempts. Their directory labels and conventions are not uniform; inspect the script before comparing compositions or protocols.

A more detailed inventory is in [`docs/experiment-map.md`](docs/experiment-map.md). Evidence and validation limits are in [`docs/validation-status.md`](docs/validation-status.md).

## Important composition and method distinctions

- The generalized `NPT/md_dftpy_glass.py` accepts **weight-% Al** and converts it to integer atom counts.
- `NPT_Glass/` scripts set **atomic Mg fractions** (`X_MG`). Their folder names are rounded labels; the actual atom counts are printed in each script.
- The `Fall/in.almg_glass` LAMMPS input uses an atomic fraction (`type/fraction 2 0.20`).
- Some older directories use different conventions. Never infer at.% from a directory name alone.
- Cooling rates differ between workflows. For example, the `NPT_Glass/` scripts specify 1200→300 K over 20 ps (4.5×10¹³ K/s), while the LAMMPS input specifies 1500→300 K over 1200 ps (1×10¹² K/s).

## Repository guide

```text
.
├── NPT/                 Reusable DFTpy/ASE driver, RDF code, and batch templates
├── NPT_Glass/           Composition-specific true-NPT DFTpy/ASE experiments
├── Fall/                LAMMPS/EAM input and Slurm template
├── Al*/ Mg100/          Earlier composition-specific simulations
├── Quench/              Earlier pure-metal quench workflows
├── npt/                 Temperature-ramp and composition-series experiments
├── Nov/                 Later DFTpy/ASE prototype
├── docs/                Experiment map, reproducibility notes, validation status
└── tests/               Lightweight tests for schedule and RDF helper functions
```

The folders are kept in their original experiment groupings to preserve context and relative file relationships. The documentation provides the curated reading order; historical files have not been mixed into a new layout that could silently break their run paths.

## Getting started

### Run the lightweight tests

The tests require NumPy and SciPy:

```bash
python3 -m unittest discover -s tests -v
```

### Prepare the reusable DFTpy workflow

`NPT/setup_env.sh` is written for the SDSC Expanse module/Conda environment and is not a general-purpose local installer. The local `dftpy_env/` is cluster-specific and intentionally ignored. The Al/Mg pseudopotential files are also excluded; place authorized copies in a local `NPT/pp/` directory and confirm their redistribution terms before publishing any such files.

After installing a compatible ASE/DFTpy/MPI stack and supplying the required pseudopotentials, the serial smoke-test command is:

```bash
python NPT/md_dftpy_glass.py \
  --wt-al 50 --tag Al50Mg50 --mode serial --smoke \
  --pp-dir NPT/pp --pp-al al.lda.recpot --pp-mg mg.lda.recpot
```

The smoke test still performs DFTpy calculations, so it is not dependency-free. The included Slurm scripts target Expanse-style modules; check and adapt partitions, modules, MPI launch mode, memory, and time limits for your cluster. Add a site-specific Slurm account directive locally if your cluster requires one; account identifiers have been removed from the portfolio scripts.

See [`docs/reproducibility.md`](docs/reproducibility.md) before treating any workflow as portable or production-ready.

## Data, privacy, and licensing

- Large `.out`/`.err` logs, checkpoints, generated trajectories/structures, the local environment, and potential files remain on disk but are excluded by [`.gitignore`](.gitignore).
- The resume PDF in this working directory is explicitly ignored because it contains personal contact information. Do not add it to the public repository.
- The LAMMPS EAM potential referenced by `Fall/in.almg_glass` is not present. The RDF analysis uses heuristic labels and should be checked against plots, finite-size effects, and appropriate structural references.
- No license has been selected for this research code. Confirm code, potential, and institutional requirements before making the repository public.
