"""
glass_protocol.py  --  pure-numpy helpers (no ASE / DFTpy needed)

  * weight-% -> atom counts
  * initial simple-cubic 10x10x10 (=1000 atom) random-substitution cell
  * melt -> quench -> hold schedule (temperature + prescribed volume)
  * atomic restart files and a wall-clock guard
"""
import os
import time
import numpy as np

# atomic masses (g/mol) and ambient-crystal atomic volumes (A^3/atom):
#   fcc Al  a=4.05 A  -> 16.6 ;  hcp Mg  a=3.21, c=5.21 A -> 23.0 (22.9 used)
MASS = {"Al": 26.9815385, "Mg": 24.305}
V_AMBIENT = {"Al": 16.60, "Mg": 22.90}


def composition_counts(wt_al, n_atoms):
    """Return (n_Al, n_Mg) for a given weight-% of Al (rest is Mg)."""
    mol_al = wt_al / MASS["Al"]
    mol_mg = (100.0 - wt_al) / MASS["Mg"]
    x_al = mol_al / (mol_al + mol_mg)
    n_al = int(round(n_atoms * x_al))
    return n_al, n_atoms - n_al


def ambient_box_length(n_al, n_mg):
    """Cubic box edge (A) at ambient-crystal volume (Vegard's law)."""
    return (n_al * V_AMBIENT["Al"] + n_mg * V_AMBIENT["Mg"]) ** (1.0 / 3.0)


def build_initial(wt_al, n_side, vf_melt, seed):
    """Simple-cubic n_side^3 lattice, random Al/Mg substitution, small rattle.
    Box volume = vf_melt * ambient volume.  Returns symbols, positions, L0, L."""
    n = n_side ** 3
    n_al, n_mg = composition_counts(wt_al, n)
    L0 = ambient_box_length(n_al, n_mg)
    L = L0 * vf_melt ** (1.0 / 3.0)
    a = L / n_side
    g = (np.arange(n_side) + 0.5) * a
    pos = np.array([[x, y, z] for x in g for y in g for z in g])
    rng = np.random.default_rng(seed)
    pos = pos + rng.normal(0.0, 0.05 * a, pos.shape)
    sym = np.array(["Al"] * n_al + ["Mg"] * n_mg)
    rng.shuffle(sym)
    return sym.tolist(), pos, L0, L


class Schedule:
    """melt (T_hi) -> linear quench (T_hi->T_lo) -> hold (T_lo).
    Cell edge follows the volume factor vf (relative to ambient volume):
    vf_hi during melt, linear vf_hi->vf_lo during quench, vf_lo during hold."""

    def __init__(self, n_melt, n_quench, n_hold, t_hi, t_lo, vf_hi, vf_lo, L0):
        self.n_melt, self.n_quench, self.n_hold = int(n_melt), int(n_quench), int(n_hold)
        self.t_hi, self.t_lo = float(t_hi), float(t_lo)
        self.vf_hi, self.vf_lo = float(vf_hi), float(vf_lo)
        self.L0 = float(L0)

    @property
    def total(self):
        return self.n_melt + self.n_quench + self.n_hold

    def rescale(self, new_total):
        """Keep the melt:quench:hold ratios, change the overall length."""
        old = self.total
        f = new_total / old
        self.n_melt = max(1, int(round(self.n_melt * f)))
        self.n_hold = max(1, int(round(self.n_hold * f)))
        self.n_quench = max(1, int(round(new_total)) - self.n_melt - self.n_hold)

    def stage(self, step):
        if step < self.n_melt:
            return "melt"
        if step < self.n_melt + self.n_quench:
            return "quench"
        return "hold"

    def _frac(self, step):
        if step <= self.n_melt:
            return 0.0
        if step >= self.n_melt + self.n_quench:
            return 1.0
        return (step - self.n_melt) / float(self.n_quench)

    def temperature(self, step):
        f = self._frac(step)
        return self.t_hi + f * (self.t_lo - self.t_hi)

    def vol_factor(self, step):
        f = self._frac(step)
        return self.vf_hi + f * (self.vf_lo - self.vf_hi)

    def length(self, step):
        return self.L0 * self.vol_factor(step) ** (1.0 / 3.0)

    def as_dict(self):
        return dict(n_melt=self.n_melt, n_quench=self.n_quench, n_hold=self.n_hold,
                    t_hi=self.t_hi, t_lo=self.t_lo, vf_hi=self.vf_hi, vf_lo=self.vf_lo,
                    L0=self.L0)


def save_restart(path, step, positions, velocities, symbols, sched):
    """Atomic write (tmp file + rename) so a kill mid-write cannot corrupt it."""
    tmp = path + ".tmp"
    with open(tmp, "wb") as fh:
        np.savez(fh, step=int(step), positions=positions, velocities=velocities,
                 symbols=np.array(symbols), n_melt=sched.n_melt,
                 n_quench=sched.n_quench, n_hold=sched.n_hold)
    os.replace(tmp, path)


def load_restart(path):
    d = np.load(path, allow_pickle=False)
    return dict(step=int(d["step"]), positions=d["positions"], velocities=d["velocities"],
                symbols=[str(s) for s in d["symbols"]],
                n_melt=int(d["n_melt"]), n_quench=int(d["n_quench"]), n_hold=int(d["n_hold"]))


class WallClock:
    """Tells the MD loop when to stop so a final restart + analysis fit in the job."""

    def __init__(self, limit_hours, reserve_s=600.0):
        self.t0 = time.time()
        self.limit = limit_hours * 3600.0
        self.reserve = reserve_s

    def elapsed(self):
        return time.time() - self.t0

    def remaining_for_md(self):
        return self.limit - self.reserve - self.elapsed()

    def must_stop(self, last_chunk_seconds):
        return self.remaining_for_md() < 1.5 * last_chunk_seconds
