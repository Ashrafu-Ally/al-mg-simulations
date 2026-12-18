Al–Mg Metallic-Glass Simulation Research

A research-code portfolio for computational studies of aluminum–magnesium alloys: constructing periodic cells, running melt/hold/quench molecular-dynamics workflows, managing HPC jobs on SDSC Expanse, and evaluating pair structure with radial distribution functions (RDFs).
• Research Context: Undergraduate research in Computational Materials Science at Alfred University (advised by Dr. Zachary Knepp), presented at the Materials Science & Technology (MS&T) 2026 Conference.
• Core Stack: Python · NumPy · SciPy · ASE · DFTpy · LAMMPS · Slurm · MPI · unittest
Scope and evidence note: This repository contains code from several stages of exploration, not one uniformly validated production workflow. Historical scheduler logs and large restart data are kept locally and excluded from Git. Treat a script's settings as a proposed protocol—not proof that a run completed or produced a glass—unless a corresponding, reviewed result is included.

Featured workflows

• Configurable DFTpy/ASE melt–quench and RDF analysis — NPT/
	• Reusable driver, temperature/volume schedule, checkpointing, serial/MPI job templates, smoke-test templates, and partial-RDF analysis.
	• The driver uses ASE's Langevin dynamics and a prescribed cell-volume schedule (its source explicitly notes this is not a true NPT barostat).
	• Its --wt-al input specifies weight percent Al, not atomic percent.
• Composition-specific OF-DFT/ASE NPT experiments — NPT_Glass/
	• Five 108-atom fcc-derived cells, with Mg fractions set in the scripts as atomic fractions; melt at 1200 K, quench to 300 K over 20 ps, and hold.
	• Retained scheduler logs show dependency/launcher failures prior to production for these runs; do not cite them as completed glass results.
• Classical LAMMPS/EAM input — Fall/
	• An NPT heating/holding/quenching input and Slurm template. The input's random substitution is 20% Mg by atom count (nominal \(\text{Al}_{80}\text{Mg}_{20}\)), and it references AlMg.eam.alloy, which is not included. No matching run output is present in this repository.
• Earlier composition and protocol explorations — Al100/, Al10_Mg90/, Al25_Mg75/, Al50_Mg50/, Al75_Mg25/, Al90_Mg10/, Mg100/, Quench/, npt/, and Nov/
	• Preserves earlier scripts, composition sweeps, temperature ramps, and exploratory attempts. Directory labels and conventions are not uniform; inspect individual scripts before comparing compositions or protocols.
A detailed inventory is available in docs/experiment-map.md, and evidence/validation limits are documented in docs/validation-status.md.

Important composition and method distinctions

• Mass vs. Atomic Fractions: The generalized NPT/md_dftpy_glass.py accepts weight-% Al and converts it to integer atom counts, whereas NPT_Glass/ scripts set atomic Mg fractions (X_MG) (folder names are rounded labels; exact atom counts are printed in each script).
• LAMMPS Substitution: Fall/in.almg_glass uses an atomic fraction (type/fraction 2 0.20). Never infer at.% from a directory name alone.
• Cooling Rates: Quench protocols vary across workflows—for example, NPT_Glass/ scripts specify \(1200 \rightarrow 300\text{ K}\) over \(20\text{ ps}\) (\(4.5 \times 10^{13}\text{ K/s}\)), while the LAMMPS input specifies \(1500 \rightarrow 300\text{ K}\) over \(1200\text{ ps}\) (\(1 \times 10^{12}\text{ K/s}\)).

Repository guide

Show Code
Download diagram SVG
Folders are preserved in their original experiment groupings to maintain context and relative file paths. See docs/ for the curated reading order.

Getting started


Run the lightweight unit tests

The test suite requires NumPy and SciPy:
bash
python3 -m unittest discover -s tests -v
Use code with caution.

Prepare the reusable DFTpy workflow

NPT/setup_env.sh targets the SDSC Expanse module/Conda environment and is not a general-purpose local installer. The cluster-specific dftpy_env/ and Al/Mg pseudopotential files are excluded via .gitignore; place authorized copies in a local NPT/pp/ directory and confirm redistribution terms before publishing.
After configuring a compatible ASE/DFTpy/MPI stack and supplying pseudopotentials, run the serial smoke test:
bash
python NPT/md_dftpy_glass.py \
  --wt-al 50 --tag Al50Mg50 --mode serial --smoke \
  --pp-dir NPT/pp --pp-al al.lda.recpot --pp-mg mg.lda.recpot
Use code with caution.
Note: The smoke test executes live DFTpy calculations. Included Slurm scripts target SDSC Expanse modules; adapt partitions, MPI launch modes, memory, wall-time limits, and local Slurm account directives for your cluster. Review docs/reproducibility.md before treating any workflow as portable.

Data, privacy, and licensing

• Excluded Artifacts: Large .out/.err logs, checkpoints, generated trajectories/structures, local environments, potential files, and personal documents are excluded via .gitignore.
• Validation Caveats: The LAMMPS EAM potential referenced by Fall/in.almg_glass is omitted. The RDF analysis uses heuristic peak labels and should be cross-checked against plots, finite-size effects, and structural references.
• Licensing: No open-source license has been selected yet; confirm code, pseudopotential, and institutional requirements before redistributing.
