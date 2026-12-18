# Reproducibility and execution notes

## Supported by the current tree

- Python source and Slurm templates for several ASE/DFTpy experiments, including one reusable command-line driver in `NPT/`.
- A LAMMPS input template in `Fall/`.
- Local historical scheduler output and restart files that are excluded from Git.
- Unit-test scaffolding for the NumPy schedule and SciPy/NumPy RDF helpers.

## Not currently packaged

- A portable, pinned dependency lock file. The scripts span different ASE/DFTpy/MPI generations; do not assume one environment works for every historical experiment.
- The cluster-built `dftpy_env/` (its Python executable is linked to a cluster installation and is intentionally not published).
- Licensed/redistributable potential files. `NPT/` expects Al and Mg pseudopotentials in `NPT/pp/`; `NPT_Glass/` expects the Mi OEPP files next to each composition script. `Fall/` expects `AlMg.eam.alloy`. None of these should be committed until their provenance and redistribution terms are confirmed.
- Curated production trajectories, RDF plots, final structures, or a numerical comparison across compositions.

## Generalized `NPT/` workflow

1. Install compatible Python, NumPy, SciPy, Matplotlib, ASE, DFTpy, and (for MPI mode) matching MPI/`mpi4py` components. `NPT/setup_env.sh` documents one Expanse-specific environment, but its module names and MPI ABI need to match the actual cluster.
2. Put authorized pseudopotentials in a local `NPT/pp/` directory. The default names expected by the driver are `al.lda.recpot` and `mg.lda.recpot`; override with `--pp-al`/`--pp-mg` if your authorized files have different names.
3. Run the lightweight tests from the project root:

   ```bash
   python3 -m unittest discover -s tests -v
   ```

4. Run the DFTpy-backed smoke test only after the environment and potential files are ready:

   ```bash
   python NPT/md_dftpy_glass.py \
     --wt-al 50 --tag Al50Mg50 --mode serial --smoke \
     --pp-dir NPT/pp --pp-al al.lda.recpot --pp-mg mg.lda.recpot
   ```

5. For a full job, use a matching site configuration and review every parameter. The Slurm templates are examples, not universal resource prescriptions. The workflow's `--wt-al` parameter is weight percent, and the volume is prescribed rather than barostatted.

Expected run products include `md.log`, `run_meta.json`, a trajectory, restart state, RDF summaries, CSV metrics, and an RDF plot under the chosen output root. These generated products are intentionally not versioned by default; curate a small, reviewed result subset if it is needed for a public research record.

## Composition-specific `NPT_Glass/` workflow

Each composition directory contains a DFTpy/ASE script, a Slurm template, and local pseudopotential inputs. Its script uses an atomic Mg fraction and ASE's NPT dynamics. The retained batch logs show environment setup failures for the checked jobs (missing `mpi4py`/`mpi4py-fft` or an unavailable `libmpi`), so the source protocol is present but those logs do not validate completed production trajectories. Resolve the MPI/DFTpy compatibility, rerun, and preserve the log plus final trajectory/structure and analysis before claiming a completed result.

## Classical LAMMPS workflow

`Fall/in.almg_glass` references `AlMg.eam.alloy`, which is absent. Obtain a compatible, redistributable potential, confirm its parameterization covers the intended Al–Mg compositions, verify the input's atom-count and quench-rate settings, then run a small validation job before scaling up. The input describes Al80Mg20 by atom count and a nominal 1×10¹² K/s quench; it is not evidence for the 67/33-at.% or 10¹¹ K/s case without a corresponding, reviewed input/output record.

## Provenance checklist for a publishable result

For each composition and protocol, retain a small result record containing:

- exact composition **and unit basis** (at.% or wt.%), actual integer atom counts, atom count, and seed;
- potential/functional, pseudopotential provenance, cutoff/grid and convergence settings;
- ensemble, pressure target, thermostat/barostat parameters, timestep, melt/hold/quench schedule, and computed cooling rate;
- code revision, software versions, MPI rank count, cluster/resource context, and job ID if appropriate;
- completion/exit status, thermodynamic diagnostics, final structure/trajectory checksum or stable artifact location;
- RDF/partial-RDF plot and quantitative metrics, plus the criterion used to distinguish amorphous, liquid-like, and crystalline-like structure;
- limitations such as finite size, high MD cooling rate, cell-shape restrictions, and classifier heuristic status.

Avoid publishing raw multi-gigabyte scheduler logs. A concise, reproducible result table and selected small figures/data are more useful to reviewers.
