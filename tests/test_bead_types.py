"""Bead-type hints from fragment partitioning, and the retype op."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from agent import bead_types as ty, loop, repair, validate

REPO = Path(__file__).resolve().parents[1]
MAPS = {
    "pvp": ("reference/pvp", "PVP20"),
    "ps": ("reference/ps", "PS20"),
    "peo": ("reference/polyply_PEO20", "PEO20"),
    "psbma": ("reference/PSBMA_20mer", "PSBMA20"),
}


def _state(key):
    d, n = MAPS[key]
    return repair.load_state(REPO / d / f"{n}_mapping.json", REPO / d / f"{n}.itp")


def test_table_twins_and_sizes():
    assert ty.DG_OW["P5a"] == ty.DG_OW["P5d"] == -7.0
    assert ty.size_prefix(2) == "T" and ty.size_prefix(3) == "S" and ty.size_prefix(4) == ""
    acc = ty.candidate_types(3, charged=False, donor=False, acceptor=True)
    assert acc and all(t.startswith("S") and t.endswith("a") for t in acc)
    assert all(t[0] in ("Q", "D") for t in ty.candidate_types(4, charged=True, donor=False, acceptor=False))


def test_report_follows_the_library_where_it_exists():
    pytest.importorskip("rdkit")
    ps = ty.type_report(_state("ps"))
    assert all("TC5" in [t for t, _ in x["candidates"][:2]] for x in ps[:3])   # Polyply's rings
    assert ps[0]["source"].startswith("1/3 of ring c1ccccc1, measured")  # share of benzene
    assert ps[3]["fragment"] == "CC" and ps[3]["source"].startswith("measured, ethane; caps C3")
    assert ps[3]["candidates"][0][0] == "TC3"          # Polyply's backbone, once caps are corrected
    raw = ty.type_report(_state("ps"), cap_correction=0.0)
    assert raw[3]["candidates"][0][0] == "TC1" and raw[0]["candidates"][0][0] == "TC5"
    peo = ty.type_report(_state("peo"))
    assert all(t.endswith("a") for t, _ in peo[0]["candidates"])   # ether O: acceptor, not -OH donor


def test_report_labels_donors_from_the_parent_molecule():
    pytest.importorskip("rdkit")
    st = _state("pvp")
    ref = repair.load_ref_positions(REPO / "reference/pvp/pvp_no_water.gro")
    c4 = next(s for lab, _n, _o, s in validate.valid_neighbours(st, 1, ref_positions=ref) if lab == "C4 3→2")
    amide = ty.type_report(c4)[1]
    assert amide["fragment"] == "CC(N)=O"          # capped like acetamide ...
    assert all(t.endswith("a") for t, _ in amide["candidates"])   # ... but the lactam N has no H
    assert amide["source"].startswith("measured, acetamide")
    assert {t for t, _ in ty.type_report(c4, cap_correction=0.0)[1]["candidates"][:2]} == {"P5a", "P6a"}
    assert amide["candidates"][0][0] == "P4a"          # Crippen alone gave P3a
    charged = ty.type_report(_state("psbma"))
    assert charged[3]["candidates"][0][0] == "Q1" and charged[5]["candidates"][0][0] == "Q1"


def test_report_is_none_without_smiles():
    st = _state("pvp")
    st.mapping.pop("monomer_smiles")
    assert ty.type_report(st) is None


def test_retype_is_tiled_and_checked():
    st = _state("pvp")
    out = loop.apply_ops(st, [{"op": "retype", "role": 2, "bead_type": "SP5a"}])
    assert {b["bead_type"] for b in out.beads if b["bead_name"] == "AM"} == {"SP5a"}
    assert {b["bead_type"] for b in st.beads if b["bead_name"] == "AM"} == {"SP3a"}   # input untouched
    with pytest.raises(ValueError, match="unknown Martini 3 bead type"):
        loop.apply_ops(st, [{"op": "retype", "role": 2, "bead_type": "SP9"}])
    with pytest.raises(ValueError, match="charged type"):
        loop.apply_ops(st, [{"op": "retype", "role": 2, "bead_type": "SQ1"}])


def test_loop_keeps_a_retype_without_rescoring():
    st = _state("pvp")
    calls = []

    def fake_eval(s):
        calls.append(1)
        return SimpleNamespace(objective=0.18, breakdown=SimpleNamespace(terms=[]))

    policy = loop.ScriptedPolicy([loop.Action(ops=[{"op": "retype", "role": 1, "bead_type": "TC4"}]),
                                  loop.Action(submit=True)])
    best, res = loop.run_loop(st, policy, fake_eval, max_iters=4, plateau_k=1)
    assert len(calls) == 1                                  # only the initial evaluation
    assert res.trajectory[0].accepted and not res.trajectory[0].improved
    assert {b["bead_type"] for b in best.beads if b["bead_name"] == "B"} == {"TC4"}
    assert res.stop_reason == "submit"


def test_reassign_to_the_same_role_is_rejected():
    st = _state("pvp")
    with pytest.raises(ValueError, match="changes nothing"):
        loop.apply_ops(st, [{"op": "reassign", "atom_names": ["C2"], "from_role": 1, "to_role": 1}])


def test_measured_table_keys_are_canonical_and_cited():
    rdkit = pytest.importorskip("rdkit")
    from rdkit import Chem
    for smi, (logp, name, cid, source) in ty.MEASURED_LOGP.items():
        assert Chem.MolToSmiles(Chem.MolFromSmiles(smi)) == smi, smi
        assert -3 < logp < 4 and name and cid > 0 and source


def test_cap_correction_lowers_the_error_against_the_polyply_library():
    pytest.importorskip("rdkit")
    rows = {c: err for c, _h1, _h2, _n, err in ty.calibrate([0.0, ty.CAP_CORRECTION, 2.5])}
    assert rows[ty.CAP_CORRECTION] < rows[0.0] - 0.5      # 2.0 → 1.4 kJ/mol
    assert rows[ty.CAP_CORRECTION] < rows[2.5]            # not a run-away
