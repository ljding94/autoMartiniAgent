"""Tests for the rank validation harness (``agent.validate``).

Trajectory-free: the perturbations (named + random scramble) are pure mapping
transforms, so they are checked for validity (partition intact, deterministic)
without projecting; the rank driver is exercised with a fake evaluator.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from agent import loop, repair, validate

REPO = Path(__file__).resolve().parents[1]
MAP = REPO / "reference/PSBMA_20mer/PSBMA20_mapping.json"
ITP = REPO / "reference/PSBMA_20mer/PSBMA20.itp"
GRO = REPO / "reference/PSBMA_20mer/PSBMA_20mer_no_water.gro"


@pytest.fixture(scope="module")
def state() -> repair.MappingState:
    return repair.load_state(MAP, ITP)


@pytest.fixture(scope="module")
def ref():
    return repair.load_ref_positions(GRO)


def _atoms(st):
    return sum(len(b["atom_indices"]) for b in st.beads)


def test_scramble_preserves_partition(state, ref):
    s = validate.scramble(state, 5, seed=0, ref_positions=ref)
    assert s.n_beads == 120                 # reassignments keep bead count fixed
    assert _atoms(s) == 782
    repair.validate_state(s)                # no lost atoms, no empty beads


def test_scramble_is_deterministic(state):
    a = validate.scramble(state, 4, seed=3)
    b = validate.scramble(state, 4, seed=3)
    assert [bd["atom_indices"] for bd in a.beads] == [bd["atom_indices"] for bd in b.beads]


def test_scramble_actually_moves_atoms(state, ref):
    s = validate.scramble(state, 6, seed=1, ref_positions=ref)
    changed = any(a["atom_indices"] != b["atom_indices"]
                  for a, b in zip(state.beads, s.beads))
    assert changed


def test_named_perturbations_are_valid(state, ref):
    for name, ops in validate.NAMED_PERTURBATIONS_PSBMA.items():
        s = loop.apply_ops(state, ops, ref_positions=ref)
        assert _atoms(s) == 782, name
        repair.validate_state(s)


def test_run_recover_mechanics(state, ref):
    # perturbation: split_ammonium (C7 role4->role5). A scripted policy that moves
    # C7 back (role5->role4) should fully recover. Fake objective = # atoms off their
    # good-mapping role (0 = perfect), so we can check recovery_fraction/grouping_match
    # without projecting or calling an LLM.
    good_roles = validate._atom_roles(state)

    def fake(st):
        rr = validate._atom_roles(st)
        off = sum(1 for a, r in good_roles.items() if rr.get(a) != r)
        return SimpleNamespace(objective=float(off), breakdown=SimpleNamespace(terms=[]))

    def make_policy():
        return loop.ScriptedPolicy([loop.Action(
            ops=[{"op": "reassign", "atom_names": ["C7"], "from_role": 5, "to_role": 4}])])

    rows = validate.run_recover(
        state, make_policy, fake, ref_positions=ref,
        perturbations={"split_ammonium": validate.NAMED_PERTURBATIONS_PSBMA["split_ammonium"]},
        restarts=1, max_iters=3, plateau_k=2)
    r = rows[0]
    assert r.good == 0.0                 # good mapping matches itself
    assert r.degraded > 0.0             # the split moved atoms off-role
    assert r.recovered == 0.0          # scripted inverse fully recovers
    assert r.recovery_fraction == pytest.approx(1.0)
    assert r.grouping_match == pytest.approx(1.0)


def test_run_rank_shape(state):
    # fake objective: total atoms in role-1 beads (varies as scramble moves atoms)
    def fake(st):
        obj = sum(len(st.bead(6 * m + 1)["atom_indices"]) for m in range(20))
        return SimpleNamespace(objective=float(obj), breakdown=SimpleNamespace(terms=[]))

    res = validate.run_rank(state, fake, severities=(1, 2), seeds=(0, 1))
    assert res.baseline > 0
    n_named = len(validate.NAMED_PERTURBATIONS_PSBMA)
    assert len(res.rows) == n_named + 2 * 2          # named + severities×seeds
    assert all(r.delta == pytest.approx(r.objective - res.baseline) for r in res.rows)


# ---------- rule-valid swap scrambles ----------

def _heavy_counts(st):
    return [b["heavy_atom_count"] for b in st.beads]


@pytest.mark.parametrize("n", [1, 2, 4, 8])
def test_swap_scramble_keeps_sizes_and_rules(state, ref, n):
    s = validate.swap_scramble(state, n, seed=n, ref_positions=ref)
    assert _heavy_counts(s) == _heavy_counts(state)          # every bead keeps its size
    assert loop.default_rule_check(s) == []                  # sizes, charge, functional groups
    assert validate._partition(s) != validate._partition(state)
    assert _atoms(s) == _atoms(state)


def test_swap_scramble_is_deterministic(state, ref):
    a = validate.swap_scramble(state, 4, seed=5, ref_positions=ref)
    b = validate.swap_scramble(state, 4, seed=5, ref_positions=ref)
    assert validate._partition(a) == validate._partition(b)


def test_swap_scramble_works_on_two_atom_beads(ref):
    # PS: every bead has 2 heavy atoms, so any single-atom move breaks the floor
    d = REPO / "reference/ps"
    ps = repair.load_state(d / "PS20_mapping.json", d / "PS20.itp")
    s = validate.swap_scramble(ps, 3, seed=0, ref_positions=repair.load_ref_positions(d / "ps_no_water.gro"))
    assert _heavy_counts(s) == _heavy_counts(ps)
    assert loop.default_rule_check(s) == []
    assert validate._partition(s) != validate._partition(ps)


def test_run_rank_records_validity(state):
    def fake(st):
        obj = sum(len(st.bead(6 * m + 1)["atom_indices"]) for m in range(20))
        return SimpleNamespace(objective=float(obj), breakdown=SimpleNamespace(terms=[]))

    res = validate.run_rank(state, fake, severities=(1, 2), seeds=(0,), scramble_mode="swap")
    named = {r.label: r.valid for r in res.rows if r.severity is None}
    assert named["split_sulfonate"] is False and named["split_ammonium"] is False
    swaps = [r for r in res.rows if r.severity is not None]
    assert [r.label for r in swaps] == ["swap×1", "swap×2"] and all(r.valid for r in swaps)
    with pytest.raises(ValueError):
        validate.run_rank(state, fake, severities=(1,), seeds=(0,), scramble_mode="shuffle")
