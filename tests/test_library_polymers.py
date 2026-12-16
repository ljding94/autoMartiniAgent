"""PMMA-20 and PS-20 mappings built from Polyply's Martini 3 library, and the
scorer's per-role term grouping (``group_by="role"``). Trajectory-free."""

from __future__ import annotations

from pathlib import Path

import pytest

from agent import loop, repair, rules, score, validate

REPO = Path(__file__).resolve().parents[1]
POLY = {
    "pmma": ("PMMA20", 302, 2, {"VNL": 3, "EST": 4}),
    "ps": ("PS20", 322, 4, {"R1": 2, "R2": 2, "R3": 2, "B": 2}),
}


def _paths(key):
    name = POLY[key][0]
    d = REPO / "reference" / key
    return d / f"{name}_mapping.json", d / f"{name}.itp", d / f"{key}_no_water.gro"


@pytest.fixture(scope="module", params=list(POLY))
def poly(request):
    key = request.param
    mapping, itp, gro = _paths(key)
    return key, repair.load_state(mapping, itp), repair.load_ref_positions(gro)


def test_every_atom_in_exactly_one_bead(poly):
    key, state, _ = poly
    _, n_atoms, bpm, heavy = POLY[key]
    atoms = sorted(a for b in state.beads for a in b["atom_indices"])
    assert atoms == list(range(1, n_atoms + 1))
    assert state.n_beads == 20 * bpm
    for b in state.beads:
        assert b["heavy_atom_count"] == heavy[b["bead_name"]]


def test_library_mappings_are_rule_valid(poly):
    key, state, _ = poly
    assert loop.default_rule_check(state) == []


def test_pmma_ester_is_a_functional_group():
    mapping, itp, gro = _paths("pmma")
    state = repair.load_state(mapping, itp)
    assert rules.functional_groups_for(state) is rules.FUNCTIONAL_GROUPS_PMMA
    split = loop.apply_ops(state, validate.NAMED_PERTURBATIONS_PMMA["carbonyl_to_backbone"],
                           ref_positions=repair.load_ref_positions(gro))
    assert any("ester" in e for e in loop.default_rule_check(split))


def test_named_perturbations_apply(poly):
    key, state, ref = poly
    named = validate.named_perturbations_for(state)
    assert named is {"pmma": validate.NAMED_PERTURBATIONS_PMMA,
                     "ps": validate.NAMED_PERTURBATIONS_PS}[key]
    for ops in named.values():
        damaged = loop.apply_ops(state, ops, ref_positions=ref)
        assert damaged.n_beads == state.n_beads
        assert [b["atom_indices"] for b in damaged.beads] != [b["atom_indices"] for b in state.beads]


def test_psbma_keeps_its_perturbations():
    state = repair.load_state(REPO / "reference/PSBMA_20mer/PSBMA20_mapping.json",
                              REPO / "reference/PSBMA_20mer/PSBMA20.itp")
    assert validate.named_perturbations_for(state) is validate.NAMED_PERTURBATIONS_PSBMA


# ---------- per-role grouping ----------

def test_role_grouping_splits_ps_backbone_ring_bonds():
    # Polyply gives PS's intra-monomer R1–B bond and the inter-monomer B–R1 link
    # the same (b0, kb), so the default grouping pools them into one term.
    topo = score.load_topology(_paths("ps")[1])
    pooled = [g for g in score._group_bonds(topo) if g[0] == (0.27, 8000.0)]
    assert len(pooled) == 1 and len(pooled[0][1]) == 20 + 19
    by_role = [g for g in score._apply_grouping(score._group_bonds(topo), topo, "role")
               if g[3] == pooled[0][3]]
    assert sorted(len(g[1]) for g in by_role) == [19, 20]
    assert {g[2].split("[")[1].rstrip("]") for g in by_role} == {"r1-r4", "r1-r4(+1)"}


def test_role_grouping_is_a_no_op_for_a_one_bead_monomer():
    topo = score.load_topology(REPO / "reference/polyply_PEO20/PEO20.itp")
    groups = score._group_bonds(topo)
    assert score._apply_grouping(groups, topo, "role") == groups
    assert score._apply_grouping(groups, topo, "params") is groups


def test_role_signature_is_direction_invariant():
    roles = {1: (1, 1), 2: (1, 2), 3: (2, 1)}
    assert score._role_signature((1, 3), roles) == score._role_signature((3, 1), roles)
    assert score._role_signature((2, 1, 3), roles) == score._role_signature((3, 1, 2), roles)
    assert score._signature_label(score._role_signature((2, 1, 3), roles)) == "r1(+1)-r1-r2"


def test_unknown_group_by_is_rejected():
    topo = score.load_topology(_paths("pmma")[1])
    with pytest.raises(ValueError):
        score._apply_grouping(score._group_bonds(topo), topo, "bead")


def test_role_grouping_changes_the_cache_key():
    from agent import evaluate
    state = repair.load_state(*_paths("pmma")[:2])
    a = evaluate._state_hash(state, 2, ["x.xtc"])
    assert a == evaluate._state_hash(state, 2, ["x.xtc"], "params")
    assert a != evaluate._state_hash(state, 2, ["x.xtc"], "role")


def test_peo_mapping_stores_chain_bonds_and_passes_rules():
    state = repair.load_state(REPO / "reference/polyply_PEO20/PEO20_mapping.json",
                              REPO / "reference/polyply_PEO20/PEO20.itp")
    assert loop._beads_per_monomer(state) == (20, 1)
    bonds = state.mapping[rules.HEAVY_BONDS_KEY]
    assert len(bonds) == 59                      # 60 heavy atoms in one unbranched chain
    assert not rules.hard_violations(state)      # sizes, and every bead one connected O-C-C fragment
