# Experiment map

This index is the recommended reading order. The repository preserves the original experiment folders rather than relocating scripts whose working directories, restart files, or scheduler templates may depend on their current relative layout.

## 1. Reusable DFTpy melt–quench and structural analysis

**Directory:** `NPT/`

- `md_dftpy_glass.py` — command-line OF-DFT/DFTpy calculation driven through ASE; accepts Al weight percent, builds a random-substitution cell, records a melt–quench–hold schedule, writes restart state, and invokes RDF analysis.
- `glass_protocol.py` — composition conversion, initial-cell construction, temperature/volume schedule, atomic restart writing, and wall-clock guard.
- `rdf_tools.py` — total and partial `g(r)`, Wendt–Abraham-style ratio, second-shell peak splitting, deep-valley counts, summary JSON/CSV, and diagnostic plot.
- `env_common.sh`, `setup_env.sh`, `jobs/`, `smoke_test_*.sbatch`, `submit_all.sh` — Expanse-oriented environment and job templates.

**Method caveat:** the driver uses ASE Langevin dynamics and prescribes the cell volume as a schedule; it is not an NPT barostat. The RDF classifier is explicitly heuristic, not a validated phase classifier.

## 2. Composition-specific OF-DFT true-NPT scripts

**Directory:** `NPT_Glass/`

The scripts use a 3×3×3 fcc conventional-cell repeat (108 atoms), random Mg substitution, ASE NPT dynamics, and DFTpy with WT kinetic-energy functional and LDA exchange-correlation. The target protocol is 1200 K melt for 20 ps, linear quench to 300 K over 20 ps, and 300 K hold for 10 ps. The nominal quench rate is 4.5×10¹³ K/s.

| Directory | Mg fraction in script | Integer atoms (Al/Mg) | Targeted MPI mode |
|---|---:|---:|---|
| `Al40_Mg60/` | 0.60 | 43 / 65 | 16 ranks |
| `Al50_Mg50/` | 0.50 | 54 / 54 | 16 ranks |
| `Al60_Mg40/` | 0.40 | 65 / 43 | 16 ranks |
| `Al75_Mg25/` | 0.25 | 81 / 27 | single core |
| `Al87_Mg13/` | 0.13 | 94 / 14 | single core |

These are **atomic fractions**, not weight percentages. The actual integer counts are authoritative for a 108-atom cell. The Slurm templates include checks for MPI setup, restarts, wall-time handling, and failure status; consult the scripts for details.

## 3. Classical LAMMPS/EAM input

**Directory:** `Fall/`

- `in.almg_glass` — periodic fcc-based alloy input with an NPT heat/hold/quench/hold sequence, 2 fs timestep, and a random 20% Mg substitution by atom count.
- `submit_lammps.sb` — Expanse Slurm template.

The input references an external `AlMg.eam.alloy` file that is not in this repository. The nominal composition is Al80Mg20 by atom count, not Al67Mg33. The region dimensions and fcc lattice create `4 × 35³ = 171,500` atoms. No matching `Fall/` production output or final structure is present.

## 4. Earlier exploratory work

| Path | Contents and reading note |
|---|---|
| `Al100/`, `Al10_Mg90/`, `Al25_Mg75/`, `Al50_Mg50/`, `Al75_Mg25/`, `Al90_Mg10/`, `Mg100/` | Composition-specific earlier ASE/DFTpy scripts and local scheduler outputs. Older scripts may use hard-coded working paths or pseudopotential names; they are not the preferred portable entry point. |
| `Quench/` | Pure-metal quench scripts. The retained Al log has a successful completion marker; the Mg log was stopped at the scheduler time limit. |
| `npt/` | Earlier pure-metal, alloy, temperature-series, and ramp prototypes. Some logs indicate completed stages; others record time limits, memory limits, or path/runtime errors. These are exploratory history, not a unified validated sweep. |
| `Nov/` | A 64-atom random-structure DFTpy/ASE prototype. It is configured for 85% Al by atom fraction and its test mode is enabled by default; the retained scheduler log records a Conda import failure. |

The local run logs are ignored by Git. Their existence, completion markers, and failures should not be converted into a scientific conclusion without checking the associated trajectory and structural analysis.
