# Validation and evidence status

This page separates source-code coverage from evidence of completed, analyzed simulations. It is intentionally conservative: a configured job is not the same as a completed run, and a completed run is not by itself proof of glass formation.

## What the repository currently demonstrates

- A configurable DFTpy/ASE melt–quench driver with seed control, composition conversion from Al weight percent, wall-time checkpoint/restart handling, metadata output, and a serial/MPI interface (`NPT/md_dftpy_glass.py`, `NPT/glass_protocol.py`).
- Separate composition-specific ASE NPT/DFTpy scripts with NVE drift checks, temperature guards, logging, trajectory capture, and restart logic (`NPT_Glass/`).
- A structural-analysis implementation for total/partial RDFs and heuristic descriptors (`NPT/rdf_tools.py`).
- HPC workflow development across Slurm, MPI, single-core and multi-rank templates, and restartable temperature ramps.

## What local logs support (not included in Git)

- `Quench/Al100/quench_51699496.out` contains a “Simulation finished successfully” marker.
- `npt/17_temp_ramp/` logs contain completion markers for both the reduced stepped and continuous schedules.
- Some earlier pure-metal and temperature-series logs also contain completion markers.
- The checked `NPT_Glass/` jobs did **not** enter production: three logs report missing `mpi4py`/`mpi4py-fft`, and two report an unavailable `libmpi` shared library.
- Other exploratory logs record scheduler timeouts, an out-of-memory termination, or path/runtime errors.

These statements establish only what the scheduler output says. The associated trajectories and final structures are not curated in this repository, so the completion messages do not establish that the samples are amorphous or that a result is physically converged.

## Analysis limitations

`NPT/rdf_tools.py` computes total and species-partial RDFs and assigns rule-based labels using peak splitting, a Wendt–Abraham-style ratio, and deep-valley counts. The code itself calls the labels heuristic and recommends checking the plot. This repository does not currently include an independent validation dataset, automated structural-analysis tests against known glass/crystal references, or OVITO workflows for coordination number/packing fraction.

## Evidence needed to support stronger claims

Before citing a particular alloy ratio or cooling rate as a completed result, add a small, public-safe record linking that exact parameter set to a successful run and reviewed structural analysis. At minimum include the input/config, actual atom counts, completion status, final structure or trajectory artifact, RDF plot/metrics, and a brief interpretation with limitations. Keep private contact details, unlicensed potentials, and raw bulky HPC files out of the public tree.
