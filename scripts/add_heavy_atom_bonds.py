"""Store a molecule's AA heavy-atom bonds in its mapping JSON, so the rule checker
can require every bead to be one connected fragment without the trajectory.

Bonds are inferred like ``--show-atom-bonds`` (``agent.loop.infer_heavy_atom_bonds``:
median heavy-atom distance over ~200 frames, cutoff 0.17 nm, 0.19 nm for S/P/Cl,
0.21 nm for Br) and written under ``agent.rules.HEAVY_BONDS_KEY`` as 1-based index
pairs, with a provenance note. Rerun after regenerating a mapping with its builder.

Usage:
    python scripts/add_heavy_atom_bonds.py MAPPING.json AA_TOP AA_TRAJ [AA_TRAJ ...]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from agent import rules  # noqa: E402
from agent.loop import infer_heavy_atom_bonds  # noqa: E402


def add_bonds(mapping_path: str | Path, aa_top: str | Path, aa_traj, *, n_frames: int = 200) -> int:
    mapping_path = Path(mapping_path)
    mapping = json.loads(mapping_path.read_text())
    pairs = infer_heavy_atom_bonds(aa_top, aa_traj, n_frames=n_frames)
    mapping[rules.HEAVY_BONDS_KEY] = [list(p) for p in pairs]
    traj = aa_traj if isinstance(aa_traj, (list, tuple)) else [aa_traj]
    import MDAnalysis as mda
    n_total = len(mda.Universe(str(aa_top), [str(t) for t in traj]).trajectory)
    n_used = len(range(0, n_total, max(1, n_total // max(1, n_frames))))
    mapping.setdefault("provenance", {})["heavy_atom_bonds"] = (
        f"median heavy-atom distance over {n_used} frames of {', '.join(Path(t).name for t in traj)}; "
        "cutoff 0.17 nm (0.19 S/P/Cl, 0.21 Br); scripts/add_heavy_atom_bonds.py")
    mapping_path.write_text(json.dumps(mapping, indent=2) + "\n")
    return len(pairs)


def main(argv: list[str]) -> None:
    if len(argv) < 3:
        raise SystemExit(__doc__)
    n = add_bonds(argv[0], argv[1], argv[2:] if len(argv) > 3 else argv[2])
    print(f"{argv[0]}: {n} heavy-atom bonds stored")


if __name__ == "__main__":
    main(sys.argv[1:])
