<h1 align="center"><strong>Al–Mg Metallic-Glass Simulation Research</strong></h1>

<p align="center"><strong>Computational materials science · Molecular dynamics · HPC workflows · Structural analysis</strong></p>

A research-code portfolio exploring how alloy composition and thermal history shape aluminum–magnesium (Al–Mg) structures. It brings together simulation inputs, Python workflows, Slurm job templates, and radial-distribution-function (RDF) analysis developed across several stages of exploration.

**Research context:** Undergraduate computational materials-science research at Alfred University, advised by Dr. Zachary Knepp; methodology and structural findings were presented at the Materials Science & Technology (MS&T) 2026 Conference.

**Core stack:** Python · NumPy · SciPy · ASE · DFTpy · LAMMPS · Slurm · MPI · `unittest`

> **Research status:** This is an evolving code portfolio, not a single fully validated production campaign. A script documents a method; it does not by itself prove a run completed or formed a metallic glass. See the [validation notes](docs/validation-status.md) for what the retained run records support.

## **What the codebase demonstrates**

- Building composition-controlled periodic atomic systems and melt–hold–quench schedules.
- Connecting ASE and DFTpy calculations with checkpoint/restart and wall-time handling.
- Preparing serial and MPI Slurm workflows for HPC systems, including SDSC Expanse-oriented templates.
- Computing total and species-partial RDFs and using structural descriptors as **heuristic** glass/crystal diagnostics.
- Comparing exploratory approaches across alloy compositions and simulation protocols.

## **Featured workflows**

| Workflow | What’s included | Important status note |
|---|---|---|
| [`NPT/`](NPT/) | Configurable DFTpy/ASE driver, schedule helpers, serial/MPI job templates, restart support, and RDF analysis. | Uses Langevin dynamics with a prescribed cell-volume schedule; this is **not a true NPT barostat**. No curated production trajectory is included. |
| [`NPT_Glass/`](NPT_Glass/) | Five composition-specific, 108-atom OF-DFT/ASE scripts using ASE NPT dynamics. | The retained scheduler records show setup/launcher failures before production for these jobs; they are not completed glass results. |
| [`Fall/`](Fall/) | LAMMPS/EAM NPT input and an Expanse Slurm template. | Configured for nominal Al80Mg20 by atom count; the referenced `AlMg.eam.alloy` and matching run output are absent. |
| Earlier studies | Composition-specific scripts, pure-metal quenches, temperature ramps, and exploratory prototypes in [`Al100/`](Al100/), [`Al10_Mg90/`](Al10_Mg90/), [`Al25_Mg75/`](Al25_Mg75/), [`Al50_Mg50/`](Al50_Mg50/), [`Al75_Mg25/`](Al75_Mg25/), [`Al90_Mg10/`](Al90_Mg10/), [`Mg100/`](Mg100/), [`Quench/`](Quench/), [`npt/`](npt/), and [`Nov/`](Nov/). | These preserve the experiment history. Their naming and composition conventions vary, so check each script before comparing results. |

For a guided tour, see the [experiment map](docs/experiment-map.md). For setup and provenance requirements, see [reproducibility](docs/reproducibility.md).

## **Composition and protocol conventions**

Composition labels are not interchangeable across workflows. Always check the parameter and actual atom counts in the script.

| Workflow | Composition convention | Protocol represented in source |
|---|---|---|
| `NPT/md_dftpy_glass.py` | Al **weight percent** (`--wt-al`), converted to atom counts | ASE Langevin dynamics; prescribed volume schedule |
| `NPT_Glass/` | Mg **atomic fraction** (`X_MG`) | 1200→300 K over 20 ps, nominally 4.5×10¹³ K/s |
| `Fall/in.almg_glass` | Atomic fraction; 20% Mg substitution (nominal Al80Mg20) | LAMMPS NPT input; 1500→300 K over 1200 ps, nominally 1×10¹² K/s |

The `NPT_Glass/` directory names are rounded labels; the integer atom counts in each script are authoritative. Some older folders use other conventions. Do not infer atomic percent from a folder name alone.

## **Repository map**

```text
.
├── NPT/                 Reusable DFTpy/ASE driver, RDF tools, and batch templates
├── NPT_Glass/           Composition-specific ASE NPT experiments
├── Fall/                LAMMPS/EAM input and Slurm template
├── Al*/ Mg100/          Earlier composition-specific simulations
├── Quench/              Earlier pure-metal quench workflows
├── npt/                 Temperature-ramp and composition-series experiments
├── Nov/                 DFTpy/ASE prototype
├── docs/                Experiment map, reproducibility, validation notes
└── tests/               Tests for schedule and RDF helper functions
```

The experiment folders retain their original grouping and relative file relationships. The documentation provides a curated reading order without silently relocating legacy scripts or their run files.

## **Getting started**

### **Run the helper tests**

The tests require NumPy and SciPy:

```bash
python3 -m unittest discover -s tests -v
```

### **Try the DFTpy smoke workflow**

The local `dftpy_env/` is cluster-specific and ignored. `NPT/setup_env.sh` documents an Expanse module/Conda setup; it is not a general-purpose installer. The smoke workflow also requires a compatible ASE/DFTpy/MPI environment and authorized Al/Mg pseudopotential files placed in a local `NPT/pp/` directory.

After preparing those dependencies, run from the project root:

```bash
python NPT/md_dftpy_glass.py \
  --wt-al 50 --tag Al50Mg50 --mode serial --smoke \
  --pp-dir NPT/pp --pp-al al.lda.recpot --pp-mg mg.lda.recpot
```

This test exercises DFTpy calculations; it is not dependency-free. The Slurm templates target Expanse-style modules. Adapt the modules, MPI launcher, partition, memory, and time limit to your system. If your cluster requires an account directive, add it to a private site-specific copy rather than publishing an allocation ID.

## **Data, privacy, and licensing**

- Large scheduler logs, checkpoints, trajectories, generated structures, the local environment, and potential files are kept out of Git by [`.gitignore`](.gitignore). Curate small, reviewed plots or result tables when they are ready to share.
- The resume PDF in the working directory is ignored because it contains personal contact information; it is not part of this public repository.
- The RDF phase labels are heuristic and should be checked against the plots, known structural references, and finite-size limitations.
- No license has been selected for this research code. Confirm institutional requirements and potential-file redistribution terms before granting reuse rights or adding external potential files.
