"""AA→CG trajectory projector.

Reads an atomistic trajectory + a mapping JSON in the autoMartiniAgent
schema, projects each AA frame through mass-weighted COMs into a
coarse-grained trajectory, and writes a CG ``.xtc`` plus a single-frame
CG ``.gro`` for downstream analysis tools.

Mapping JSON contract (see ``reference/polyply_PEO20/PEO20_mapping.json``):
  - ``beads``: list of {``bead_id``, ``bead_name``, ``bead_type``,
    ``cg_mass``, ``aa_resname``, ``atom_indices`` (1-based GROMACS
    convention), ...}.
  - ``molecule``: short name used for residue label in the CG ``.gro``.

CLI::

  python -m agent.project \\
    --aa-top reference/gromacs/equil.tpr \\
    --aa-traj reference/gromacs/step5_200_center.xtc \\
    --mapping reference/polyply_PEO20/PEO20_mapping.json \\
    --out-dir derived/PEO20

A trajectory that resolves to a single frame is rejected unless
``--allow-single-frame`` is given (MDAnalysis silently reads only the first
frame of a multi-frame ``.gro``; use ``.xtc`` for trajectories).

Output filenames default to ``<molecule>_cg.xtc`` and ``<molecule>_cg.gro``
inside ``--out-dir`` (the dir is created if absent).
"""

from __future__ import annotations

import argparse
import glob as _glob
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import minimize_vectors


def _natural_key(s: str) -> list:
    """Sort key that treats embedded integers numerically (foo_2 < foo_10)."""
    return [int(tok) if tok.isdigit() else tok for tok in re.split(r"(\d+)", str(s))]


@dataclass(frozen=True)
class ProjectionResult:
    n_frames: int
    n_beads: int
    out_traj: Path
    out_struct: Path


def load_mapping(path: str | Path) -> dict:
    path = Path(path)
    with path.open() as f:
        return json.load(f)


def _build_bead_groups(universe: mda.Universe, mapping: dict) -> list[mda.AtomGroup]:
    """Resolve each bead's 1-based atom_indices to an MDAnalysis AtomGroup.

    GROMACS indices are 1-based; MDAnalysis is 0-based — we shift here.
    """
    groups: list[mda.AtomGroup] = []
    n_atoms = len(universe.atoms)
    for bead in mapping["beads"]:
        idxs = np.asarray(bead["atom_indices"], dtype=int) - 1
        if idxs.min() < 0 or idxs.max() >= n_atoms:
            raise ValueError(
                f"bead {bead['bead_id']} atom_indices out of range "
                f"for universe with {n_atoms} atoms "
                f"(got min={idxs.min() + 1}, max={idxs.max() + 1})"
            )
        groups.append(universe.atoms[idxs])
    return groups


def _validate_mass_sums(
    groups: list[mda.AtomGroup], mapping: dict, tol: float = 0.02
) -> None:
    """Check each bead's AA mass sum agrees with the mapping's recorded value.

    Catches index off-by-ones (the most common projection bug) before any
    expensive trajectory IO.
    """
    for bg, bead in zip(groups, mapping["beads"]):
        if "aa_mass_sum" not in bead:
            continue
        got = float(bg.total_mass())
        expected = float(bead["aa_mass_sum"])
        if abs(got - expected) > tol:
            raise ValueError(
                f"bead {bead['bead_id']} mass mismatch: "
                f"AtomGroup={got:.4f} g/mol, "
                f"mapping={expected:.4f} g/mol (tol {tol})"
            )


def _build_cg_universe(mapping: dict) -> mda.Universe:
    """Construct a CG Universe sized to the bead list, ready to receive frames.

    Topology attributes attached: names, types, resnames, resids, masses,
    segids. One bead per residue per Martini convention.
    """
    beads = mapping["beads"]
    n = len(beads)
    cg_u = mda.Universe.empty(
        n_atoms=n,
        n_residues=n,
        n_segments=1,
        atom_resindex=np.arange(n, dtype=int),
        residue_segindex=np.zeros(n, dtype=int),
        trajectory=True,
    )
    cg_u.add_TopologyAttr("names", [b["bead_name"] for b in beads])
    cg_u.add_TopologyAttr("types", [b["bead_type"] for b in beads])
    cg_u.add_TopologyAttr(
        "resnames", [mapping.get("molecule", "MOL")[:4].upper()] * n
    )
    cg_u.add_TopologyAttr("resids", [b["bead_id"] for b in beads])
    cg_u.add_TopologyAttr("masses", [b["cg_mass"] for b in beads])
    cg_u.add_TopologyAttr("segids", ["A"])
    return cg_u


def _bead_com(bead_group, box) -> np.ndarray:
    """Mass-weighted center of mass of one bead, unwrapped across PBC.

    MDAnalysis' ``center_of_mass()`` averages raw coordinates, so a bead whose
    atoms straddle a periodic boundary collapses to a spurious point near the box
    centre — which shows up downstream as impossible ~2.5 nm "bonds" and a fake
    small-angle peak. We instead shift every atom to its minimum image relative
    to the bead's first atom (a bead is far smaller than half the box, so any
    atom is a safe anchor), making the bead whole before averaging. This needs no
    bond information (the AA universe may carry none). ``box`` is the MDAnalysis
    ``dimensions`` array (or None, e.g. a non-periodic system).
    """
    pos = bead_group.positions.astype(np.float64)
    masses = bead_group.masses.astype(np.float64)
    if box is not None and pos.shape[0] > 1:
        anchor = pos[0]
        disp = minimize_vectors((pos - anchor).astype(np.float32), box=box)
        pos = anchor + np.asarray(disp, dtype=np.float64)
    return (masses[:, None] * pos).sum(axis=0) / masses.sum()


class SingleFrameTrajectoryError(ValueError):
    """The AA trajectory resolved to a single frame when many were expected."""


def _check_frame_count(
    universe: mda.Universe, traj_arg: str | list[str], allow_single_frame: bool
) -> None:
    """Refuse a one-frame AA trajectory unless the caller opted in.

    MDAnalysis' GRO reader is single-frame: given a multi-frame ``.gro`` it
    silently returns only the first frame. Every downstream bond/angle
    distribution would then be built from one snapshot, so fail loudly here.
    """
    n_frames = universe.trajectory.n_frames
    if n_frames != 1 or allow_single_frame:
        return
    paths = [traj_arg] if isinstance(traj_arg, str) else list(traj_arg)
    hint = ""
    if any(Path(p).suffix.lower() == ".gro" for p in paths):
        hint = (
            " MDAnalysis reads only the FIRST frame of a .gro file, even a "
            "multi-frame one; convert it to .xtc (e.g. "
            "mdtraj.load(gro, top=...).save_xtc(out)) and pass that instead."
        )
    raise SingleFrameTrajectoryError(
        f"AA trajectory {paths} resolved to a single frame; bonded "
        f"distributions need many frames.{hint} If one frame is intended, "
        "pass allow_single_frame=True (CLI: --allow-single-frame)."
    )


def project_trajectory(
    aa_top: str | Path,
    aa_traj: str | Path | Sequence[str | Path],
    mapping: dict | str | Path,
    out_traj: str | Path,
    out_struct: str | Path,
    frame_stride: int = 1,
    allow_single_frame: bool = False,
) -> ProjectionResult:
    """Project an AA trajectory through ``mapping`` into a CG trajectory.

    Parameters
    ----------
    aa_top : path
        AA topology (``.tpr``, ``.psf``, ``.gro``, ``.pdb``, ...). Must include
        masses for correct mass-weighted COM.
    aa_traj : path | list of paths
        AA trajectory (``.xtc``, ``.trr``, ``.dcd``, ...). A list is chained in
        the given order, so the caller is responsible for time ordering. Do not
        pass a multi-frame ``.gro``: MDAnalysis reads only its first frame.
    mapping : dict | path
        Mapping in the autoMartiniAgent schema. If a path, it is read first.
    out_traj : path
        Destination CG ``.xtc`` (extension drives the writer).
    out_struct : path
        Destination single-frame CG ``.gro`` (written from frame 0).
    frame_stride : int
        Keep every Nth AA frame (default 1 = all).
    allow_single_frame : bool
        Permit an AA trajectory that resolves to a single frame. Off by
        default: bonded distributions need many frames, and MDAnalysis reads
        only the *first* frame of a multi-frame ``.gro`` without any warning,
        so a one-frame trajectory almost always means the wrong file or
        format was passed. Opt in for deliberate single-structure
        projections (e.g. mapping sanity checks).

    Raises
    ------
    SingleFrameTrajectoryError
        If the AA trajectory has exactly one frame and ``allow_single_frame``
        is False.
    """
    mapping_dict = (
        mapping if isinstance(mapping, dict) else load_mapping(mapping)
    )
    out_traj = Path(out_traj)
    out_struct = Path(out_struct)
    out_traj.parent.mkdir(parents=True, exist_ok=True)
    out_struct.parent.mkdir(parents=True, exist_ok=True)

    if isinstance(aa_traj, (str, Path)):
        traj_arg: str | list[str] = str(aa_traj)
    else:
        traj_arg = [str(p) for p in aa_traj]

    u = mda.Universe(str(aa_top), traj_arg)
    _check_frame_count(u, traj_arg, allow_single_frame)
    bead_groups = _build_bead_groups(u, mapping_dict)
    _validate_mass_sums(bead_groups, mapping_dict)

    cg_u = _build_cg_universe(mapping_dict)
    n_beads = len(bead_groups)

    n_frames = 0
    stride = max(1, int(frame_stride))
    with mda.Writer(str(out_traj), n_atoms=n_beads) as writer:
        for ts in u.trajectory[::stride]:
            positions = np.vstack(
                [_bead_com(bg, ts.dimensions) for bg in bead_groups]
            )
            cg_u.atoms.positions = positions
            if ts.dimensions is not None:
                cg_u.dimensions = ts.dimensions
            writer.write(cg_u.atoms)
            if n_frames == 0:
                cg_u.atoms.write(str(out_struct))
            n_frames += 1

    return ProjectionResult(
        n_frames=n_frames,
        n_beads=n_beads,
        out_traj=out_traj,
        out_struct=out_struct,
    )


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Project an AA trajectory through a Martini mapping JSON"
    )
    p.add_argument("--aa-top", required=True, help="AA topology (.tpr/.psf/.gro/.pdb)")
    p.add_argument(
        "--aa-traj",
        required=True,
        nargs="+",
        help=(
            "AA trajectory file(s). Pass multiple files to chain them in time order, "
            "or a single quoted glob like 'dir/step5_*.dcd' (natural-sorted so "
            "step5_2 < step5_10)."
        ),
    )
    p.add_argument("--mapping", required=True, help="mapping JSON path")
    p.add_argument(
        "--out-dir",
        default=None,
        help="output directory (default: derived/<molecule>)",
    )
    p.add_argument(
        "--out-traj",
        default=None,
        help="override CG trajectory filename (default: <molecule>_cg.xtc)",
    )
    p.add_argument(
        "--out-struct",
        default=None,
        help="override CG structure filename (default: <molecule>_cg.gro)",
    )
    p.add_argument(
        "--frame-stride", type=int, default=1,
        help="keep every Nth AA frame (default 1 = all). Use >1 for a fast, "
             "lower-resolution projection during the repair loop.",
    )
    p.add_argument(
        "--allow-single-frame", action="store_true",
        help="accept an AA trajectory with only one frame (default: error, since "
             "MDAnalysis silently reads just the first frame of a multi-frame .gro).",
    )
    return p.parse_args(argv)


def _resolve_traj_args(traj_args: list[str]) -> list[str]:
    """Expand a glob-only single arg; otherwise return args in user-given order."""
    if len(traj_args) == 1 and any(c in traj_args[0] for c in "*?["):
        expanded = sorted(_glob.glob(traj_args[0]), key=_natural_key)
        if not expanded:
            raise SystemExit(f"glob matched no files: {traj_args[0]}")
        return expanded
    return traj_args


def main(argv: list[str] | None = None) -> None:
    args = _parse_args(argv)
    mapping = load_mapping(args.mapping)
    molecule = mapping.get("molecule", "MOL")
    out_dir = Path(args.out_dir or f"derived/{molecule}")
    out_traj = Path(args.out_traj) if args.out_traj else out_dir / f"{molecule}_cg.xtc"
    out_struct = (
        Path(args.out_struct) if args.out_struct else out_dir / f"{molecule}_cg.gro"
    )

    traj_paths = _resolve_traj_args(args.aa_traj)
    traj_label = (
        Path(traj_paths[0]).name
        if len(traj_paths) == 1
        else f"{len(traj_paths)} files ({Path(traj_paths[0]).name} … {Path(traj_paths[-1]).name})"
    )

    result = project_trajectory(
        aa_top=args.aa_top,
        aa_traj=traj_paths if len(traj_paths) > 1 else traj_paths[0],
        mapping=mapping,
        out_traj=out_traj,
        out_struct=out_struct,
        frame_stride=args.frame_stride,
        allow_single_frame=args.allow_single_frame,
    )
    print(
        f"projected {result.n_frames} frame(s) of {traj_label} "
        f"through {len(mapping['beads'])}-bead mapping "
        f"({mapping.get('molecule', 'MOL')})"
    )
    print(f"  CG trajectory : {result.out_traj}")
    print(f"  CG structure  : {result.out_struct}")


if __name__ == "__main__":
    main()
