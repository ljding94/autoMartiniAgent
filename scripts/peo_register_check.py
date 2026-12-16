"""PEO-20: score the three bead-boundary registers of the one-bead-per-monomer mapping.

With one SN3r bead per -O-CH2-CH2- repeat, the only rule-valid alternatives to the
library mapping keep three heavy atoms per bead and shift where the bead boundaries
fall along the chain. ``agent.validate.valid_neighbours`` cannot reach them (its moves
stay inside a monomer), so this script builds all three directly:

  OCC_library  bead i = O1, C1, C2 of residue i          (Polyply's mapping)
  COC_shift1   bead i = C2(i-1), O1(i), C1(i)            (ether O at the centre)
  CCO_shift2   bead i = C1(i-1), C2(i-1), O1(i)

End beads absorb or give up the leftover atoms (2-4 heavy atoms each, so all three
pass the hard rules). Each is checked with ``rules.hard_violations`` and scored with
the Gaussianity objective. Outputs go to ``derived/PEO20/validate/registers`` (git-ignored).

Usage:
    python scripts/peo_register_check.py [AA_TRAJ ...]
    (default: the two 10-frame segments in reference/gromacs/)
"""

from __future__ import annotations

import copy
import json
import sys
import warnings
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from agent import evaluate, repair, rules  # noqa: E402

MAP = REPO / "reference/polyply_PEO20/PEO20_mapping.json"
ITP = REPO / "reference/polyply_PEO20/PEO20.itp"
TOP = REPO / "reference/gromacs/equil.gro"
DEFAULT_TRAJ = [REPO / "reference/gromacs/step5_4_center.xtc",
                REPO / "reference/gromacs/step5_200_center.xtc"]
OUT = REPO / "derived/PEO20/validate/registers"
MASS = {"H": 1.008, "C": 12.011, "O": 15.999}
N_RES = 20

# Bead boundaries as [start, stop) slices of the chain's heavy-atom sequence
# O1(1) C1(1) C2(1) O1(2) ... C2(20); 60 atoms, 20 beads.
REGISTERS = {
    "OCC_library": [(3 * k, 3 * k + 3) for k in range(N_RES)],
    "COC_shift1": [(0, 2)] + [(3 * k - 1, 3 * k + 2) for k in range(1, N_RES - 1)] + [(56, 60)],
    "CCO_shift2": [(0, 4)] + [(3 * k + 1, 3 * k + 4) for k in range(1, N_RES - 1)] + [(58, 60)],
}


def _owner(name: str) -> str:
    """Heavy atom an ETHOX atom belongs to (hydrogens follow their carbon/oxygen)."""
    if name == "O1" or name.startswith("HO"):
        return "O1"
    return "C1" if name == "C1" or name.startswith("H1") else "C2"


def build(label: str, bounds, base: dict) -> dict:
    groups: dict[tuple[int, str], list[tuple[int, str]]] = {}
    for b in base["beads"]:
        for i, nm in zip(b["atom_indices"], b["atom_names"]):
            groups.setdefault((b["aa_residue"], _owner(nm)), []).append((i, nm))
    heavy = {i for b in base["beads"] for i in b["heavy_atom_indices"]}
    seq = [(r, nm) for r in range(1, N_RES + 1) for nm in ("O1", "C1", "C2")]
    assert bounds[0][0] == 0 and bounds[-1][1] == len(seq)
    assert all(bounds[k][1] == bounds[k + 1][0] for k in range(len(bounds) - 1))
    m = copy.deepcopy(base)
    m["beads"] = []
    for k, (a, z) in enumerate(bounds, 1):
        atoms = [x for g in seq[a:z] for x in groups[g]]
        idx = [i for i, _ in atoms]
        names = [n for _, n in atoms]
        hv = [i for i in idx if i in heavy]
        m["beads"].append({
            "bead_id": k, "bead_name": "EC", "bead_type": "SN3r", "cg_mass": 0.0,
            "aa_residue": seq[a][0], "aa_resname": "ETHOX",
            "atom_indices": idx, "atom_names": names,
            "heavy_atom_indices": hv, "heavy_atom_count": len(hv),
            "aa_mass_sum": round(sum(MASS[n[0]] for n in names), 4),
        })
    m["rule"] = f"PEO register {label}"
    return m


def main(argv: list[str]) -> None:
    warnings.filterwarnings("ignore")
    trajs = [Path(t) for t in argv] or DEFAULT_TRAJ
    base = json.loads(MAP.read_text())
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for label, bounds in REGISTERS.items():
        path = OUT / f"PEO20_{label}.json"
        path.write_text(json.dumps(build(label, bounds, base), indent=1) + "\n")
        state = repair.load_state(path, ITP)
        bad = rules.hard_violations(state)
        res = evaluate.evaluate_state(state, aa_top=TOP, aa_traj=trajs, work_root=OUT / "work")
        rows.append({"register": label, "valid": not bad, "violations": bad,
                     "objective": res.objective, "n_frames": res.n_frames})
        print(f"{label:12s} valid {not bad!s:5s} objective {res.objective:.4f}  ({res.n_frames} frames)")
    (OUT / "register_report.json").write_text(json.dumps(
        {"trajectories": [str(t) for t in trajs], "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
