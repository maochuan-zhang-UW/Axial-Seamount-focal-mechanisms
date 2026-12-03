"""Table S5 for the REGROUPED final catalogue (2026-09-01).

Reads the stress-inversion outputs written by Run_StressInversion_ext2026.m for
tag `regroup` and emits TableS5_regroup.csv.

Derived from make_TableS5_QC.py, which is left untouched. Only the tag and the
output filename differ. Note n_distinct matters more here than before: a group
split by the regrouping inherits its parent's solution, so N (rows inverted)
exceeds the number of independent mechanisms.

Column semantics, decoded from the ext2026 table by matching its printed values
against the stored variables (verified on East DeepNorth After):

    N              n_mechanisms, i.e. rows in the .dat input = events inverted
    n_distinct     distinct (strike,dip,rake) triples among those rows, which is
                   the number of separate composite solutions represented
    sigma1/2/3     trend/plunge, degrees, from sigma_1 / sigma_2 / sigma_3
    MAD            round(mean(slip_deviation_1)), the mean angular deviation
    Friction       friction
    R              shape_ratio
    base2021 N     the published-catalogue inversion, for comparison; the screen
                   does not touch it, so those outputs still stand

NOT REPRODUCED. The ext2026 table has two further columns, "base composites"
and the second figure in its "N" cell (e.g. "276/64"). No script on this machine
writes that table, and neither number agrees with the TableS5_ext2026_Ncounts.csv
that accompanies it (which gives 29 and 77 for the same row). They are therefore
left out rather than guessed at.
"""
import csv
import numpy as np
import scipy.io
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "data"
OUT = ROOT / "stress_inversion/output"

GROUPS = ["West_North", "West_South", "East_Shallow",
          "East_Deep North", "East_Deep South", "ID_"]
PRETTY = {"West_North": "Northwest", "West_South": "Southwest",
          "East_Shallow": "Shallow East", "East_Deep North": "East DeepNorth",
          "East_Deep South": "East DeepSouth", "ID_": "ID"}
PERIODS = ["Before", "During", "After"]


def read(tag, project):
    f = OUT / tag / f"{project}_Output_P.mat"
    if not f.exists():
        return None
    return scipy.io.loadmat(f, squeeze_me=True)


def tp(v):
    a = np.asarray(v).ravel()[0]
    return f"{a[0]:.0f}/{a[1]:.0f}"


def distinct_mechs(tag, project):
    dat = ROOT / "stress_inversion/input" / tag / f"{project}.dat"
    if not dat.exists():
        return ""
    m = np.loadtxt(dat, comments="%")
    if m.ndim == 1:
        m = m.reshape(1, -1)
    return len(np.unique(np.round(m, 5), axis=0))


rows = []
for g in GROUPS:
    for p in PERIODS:
        project = f"{g}_{p}"
        d = read("regroup", project)
        if d is None:
            print(f"  MISSING regroup {project}")
            continue
        b = read("base2021", project)
        rows.append({
            "Region/Period": f"{PRETTY[g]} {p}",
            "N": int(d["n_mechanisms"]),
            "n_distinct": distinct_mechs("regroup", project),
            "sigma1": tp(d["sigma_1"]),
            "sigma2": tp(d["sigma_2"]),
            "sigma3": tp(d["sigma_3"]),
            "MAD": round(float(np.mean(d["slip_deviation_1"]))),
            "Friction": f'{float(d["friction"]):.2f}',
            "R": f'{float(d["shape_ratio"]):.2f}',
            "base2021 N": int(b["n_mechanisms"]) if b is not None else "",
        })

dst = ROOT / "04-final-paper/TableS5_regroup.csv"
with open(dst, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print(f"wrote {dst}  ({len(rows)} rows)\n")
hdr = list(rows[0].keys())
print("  ".join(f"{h:>14s}" for h in hdr))
for r in rows:
    print("  ".join(f"{str(r[h]):>14s}" for h in hdr))
