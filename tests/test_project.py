"""Smoke tests for ``agent.project``.

Strategy: project the equilibrated single-frame ``.gro`` through the
PEO-20 mapping and assert (a) the output shape is right, (b) the bead
positions match a from-scratch mass-weighted COM computed in plain
Python with no MDAnalysis. Catches index off-by-ones and mass-weighting
regressions — the two ways the projector can silently lie.
"""

from __future__ import annotations

import math
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pytest

from agent.project import (
    SingleFrameTrajectoryError,
    _bead_com,
    _build_bead_groups,
    _build_cg_universe,
    load_mapping,
    project_trajectory,
)

REPO = Path(__file__).resolve().parents[1]
AA_GRO = REPO / "reference/gromacs/equil.gro"
AA_TPR = REPO / "reference/gromacs/equil.tpr"
MAPPING = REPO / "reference/polyply_PEO20/PEO20_mapping.json"

ATOMIC_MASS = {"O": 15.9994, "C": 12.011, "H": 1.008, "N": 14.007, "S": 32.06}


@pytest.fixture(scope="module")
def mapping() -> dict:
    return load_mapping(MAPPING)


@pytest.fixture(scope="module")
def projected(tmp_path_factory) -> dict:
    out_dir = tmp_path_factory.mktemp("PEO20")
    out_traj = out_dir / "PEO20_cg.xtc"
    out_struct = out_dir / "PEO20_cg.gro"
    result = project_trajectory(
        aa_top=AA_TPR,
        aa_traj=AA_GRO,
        mapping=MAPPING,
        out_traj=out_traj,
        out_struct=out_struct,
        allow_single_frame=True,  # deliberate single-structure smoke test
    )
    return {"result": result, "traj": out_traj, "struct": out_struct}


def _parse_gro_peo(gro: Path) -> dict[int, dict]:
    """Pull only ETHOX atoms from a .gro file, keyed by 1-based atom index."""
    text = gro.read_text().splitlines()
    n = int(text[1].strip())
    coords = {}
    for line in text[2 : 2 + n]:
        resname = line[5:10].strip()
        if resname != "ETHOX":
            continue
        idx = int(line[15:20])
        aname = line[10:15].strip()
        x = float(line[20:28])
        y = float(line[28:36])
        z = float(line[36:44])
        coords[idx] = {"name": aname, "xyz": (x, y, z)}
    return coords


def _python_com(mapping: dict, coords: dict[int, dict]) -> list[tuple[float, float, float]]:
    out = []
    for bead in mapping["beads"]:
        ms = mx = my = mz = 0.0
        for idx, name in zip(bead["atom_indices"], bead["atom_names"]):
            x, y, z = coords[idx]["xyz"]
            m = ATOMIC_MASS[name[0].upper()]
            ms += m
            mx += m * x
            my += m * y
            mz += m * z
        out.append((mx / ms, my / ms, mz / ms))
    return out


def test_bead_com_unwraps_across_pbc():
    """A bead whose atoms straddle a periodic boundary must be made whole before
    averaging. Two equal-mass atoms at x=9.8 and x=0.2 in a 10 Å box are really
    0.4 Å apart across the boundary, so their COM is at x=10.0 (≡0.0), NOT the
    naive mid-box x=5.0 that ``center_of_mass()`` would return. This is the bug
    that produced the spurious ~2.5 nm bonds / 10° angle peak."""
    from types import SimpleNamespace

    box = np.array([10.0, 10.0, 10.0, 90.0, 90.0, 90.0], dtype=np.float32)
    positions = np.array([[9.8, 5.0, 5.0], [0.2, 5.0, 5.0]], dtype=np.float32)
    bg = SimpleNamespace(positions=positions, masses=np.array([1.0, 1.0]))

    com = _bead_com(bg, box)
    assert abs(com[0] - 10.0) < 1e-3      # true unwrapped midpoint at the boundary
    assert abs(com[0] - 5.0) > 1.0        # and NOT the mid-box averaging artifact
    np.testing.assert_allclose(com[1:], [5.0, 5.0], atol=1e-3)

    # non-straddling bead: unwrap is a no-op, COM is the plain average
    bg2 = SimpleNamespace(
        positions=np.array([[4.8, 5.0, 5.0], [5.2, 5.0, 5.0]], dtype=np.float32),
        masses=np.array([1.0, 1.0]),
    )
    np.testing.assert_allclose(_bead_com(bg2, box), [5.0, 5.0, 5.0], atol=1e-3)


def test_load_mapping_has_expected_shape(mapping):
    assert mapping["molecule"] == "PEO20"
    assert len(mapping["beads"]) == 20
    assert all(b["bead_type"] == "SN3r" for b in mapping["beads"])
    assert mapping["beads"][0]["aa_residue"] == 1
    assert mapping["beads"][-1]["aa_residue"] == 20


def test_bead_groups_match_mapping_atom_counts(mapping):
    u = mda.Universe(str(AA_TPR), str(AA_GRO))
    groups = _build_bead_groups(u, mapping)
    assert len(groups) == 20
    for bg, bead in zip(groups, mapping["beads"]):
        assert len(bg) == len(bead["atom_indices"])


def test_cg_universe_metadata(mapping):
    cg_u = _build_cg_universe(mapping)
    assert len(cg_u.atoms) == 20
    assert list(cg_u.atoms.names) == [b["bead_name"] for b in mapping["beads"]]
    assert list(cg_u.atoms.types) == [b["bead_type"] for b in mapping["beads"]]
    np.testing.assert_allclose(
        cg_u.atoms.masses,
        [b["cg_mass"] for b in mapping["beads"]],
    )


def test_projected_output_shape(projected):
    cg_u = mda.Universe(str(projected["struct"]), str(projected["traj"]))
    assert len(cg_u.atoms) == 20
    assert len(cg_u.trajectory) == 1
    assert projected["result"].n_frames == 1
    assert projected["result"].n_beads == 20


def test_projected_positions_match_python_com(projected, mapping):
    cg_u = mda.Universe(str(projected["struct"]), str(projected["traj"]))
    aa_coords = _parse_gro_peo(AA_GRO)
    expected = _python_com(mapping, aa_coords)

    cg_u.trajectory[0]
    got = cg_u.atoms.positions / 10.0  # Å → nm

    for i, (gx, gy, gz) in enumerate(expected):
        dx, dy, dz = got[i] - np.array([gx, gy, gz])
        d = math.sqrt(dx * dx + dy * dy + dz * dz)
        assert d < 1e-3, f"bead {i + 1} drift {d:.4f} nm exceeds tolerance"


# --- single-frame guard ----------------------------------------------------

NEW_POLYMERS = ["pp", "pla", "ps", "pvp", "pmma"]


def test_single_frame_trajectory_rejected_by_default(tmp_path):
    """A one-frame AA trajectory must fail loudly, not silently project one
    snapshot into the bonded distributions."""
    with pytest.raises(SingleFrameTrajectoryError, match="single frame"):
        project_trajectory(
            aa_top=AA_TPR,
            aa_traj=AA_GRO,
            mapping=MAPPING,
            out_traj=tmp_path / "cg.xtc",
            out_struct=tmp_path / "cg.gro",
        )
    assert not (tmp_path / "cg.xtc").exists()
    assert not (tmp_path / "cg.gro").exists()


def test_single_frame_cli_flag(tmp_path):
    from agent.project import main

    args = [
        "--aa-top", str(AA_TPR), "--aa-traj", str(AA_GRO),
        "--mapping", str(MAPPING), "--out-dir", str(tmp_path),
    ]
    with pytest.raises(SingleFrameTrajectoryError):
        main(args)
    main(args + ["--allow-single-frame"])
    assert (tmp_path / "PEO20_cg.xtc").exists()


def test_multiframe_gro_is_read_as_one_frame_and_rejected(tmp_path):
    """Regression for the test-set trajectories: MDAnalysis reads only frame 0
    of the 2000-frame ``pp_no_water_1-200ns.gro``. The guard must catch it and
    point at the .gro → .xtc fix."""
    top = REPO / "reference/pp/pp_no_water.gro"
    gro_traj = REPO / "reference/pp/pp_no_water_1-200ns.gro"
    if not gro_traj.exists():
        pytest.skip("multi-frame .gro trajectory not present")
    assert mda.Universe(str(top), str(gro_traj)).trajectory.n_frames == 1
    pp_mapping = {
        "molecule": "PP",
        "beads": [
            {"bead_id": 1, "bead_name": "B1", "bead_type": "C1",
             "cg_mass": 42.0, "atom_indices": [1, 2, 3]},
        ],
    }
    with pytest.raises(SingleFrameTrajectoryError, match=r"\.xtc"):
        project_trajectory(
            aa_top=top, aa_traj=gro_traj, mapping=pp_mapping,
            out_traj=tmp_path / "cg.xtc", out_struct=tmp_path / "cg.gro",
        )


@pytest.mark.parametrize("poly", NEW_POLYMERS)
def test_new_polymer_xtc_trajectories_have_all_frames(poly):
    """The committed .xtc conversions must expose all 2000 frames (100 ps
    spacing, 100 ps → 200 ns) to MDAnalysis."""
    top = REPO / f"reference/{poly}/{poly}_no_water.gro"
    xtc = REPO / f"reference/{poly}/{poly}_no_water_1-200ns.xtc"
    u = mda.Universe(str(top), str(xtc))
    assert u.trajectory.n_frames == 2000
    assert u.trajectory[0].time == pytest.approx(100.0)
    assert u.trajectory[-1].time == pytest.approx(200000.0)
    assert u.trajectory.dt == pytest.approx(100.0)
