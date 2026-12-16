"""SWE-agent-style repair loop controller (#4).

The improvement loop is deliberately minimal: the intelligence lives in the
*action space* and the *feedback observation*, not the loop (the SWE-agent
Agent-Computer-Interface lesson). Both hard parts already exist —

  - **action space (ACI)** = the mapping-edit verbs in ``agent.repair``
    (``reassign_atoms`` / ``merge_beads`` / ``split_bead``), here exposed as
    monomer-tiled *ops* so one call edits every identical monomer at once;
  - **feedback observation** = the per-term Gaussianity report from
    ``agent.evaluate`` (per-term R² + the scalar objective).

so ``run_loop`` is a short ``while``:

    obs = evaluate(mapping)
    while budget left and not converged:
        action = policy.propose(obs)          # one edit (>=1 tiled ops), or submit
        cand   = apply_ops(mapping, action)    # atomic; reject on invalid / rule break
        obs    = evaluate(cand); keep_best_valid(cand)
        log(trajectory)

The **policy is swappable**: ``LLMPolicy`` is the agentic driver (chemistry
reasoning), ``ScriptedPolicy`` replays a fixed edit list (tests + a trivial
deterministic baseline). Same controller, swap the policy → the
agentic-vs-deterministic ablation falls out for free.

Design choices (see PROGRESS.md §4):
  - **hill-climb from best**: an edit that lowers the objective is adopted; a
    rule-valid edit that does not is evaluated (shown to the policy as feedback)
    then discarded, so the next proposal always starts from the best mapping — no
    steps wasted on manual reverts. Coupled multi-move plans stay reachable because
    a single action can carry several ops applied atomically. The best valid
    mapping is returned.
  - **Martini rules as hard constraints**: an edit that breaks a rule (or the
    atom partition) is rejected and the *reason* is fed back as the next
    observation — SWE-agent's lint-error trick — so the agent self-corrects.
  - **termination**: budget (max_iters) ∨ plateau (no best improvement over K) ∨
    the policy calling ``submit``. The full trajectory is the provenance +
    reproducibility artifact.
"""

from __future__ import annotations

import argparse
import json
import os
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable, Protocol

from agent import repair as _repair


# ---------- action space (monomer-tiled ops over the repair verbs) ----------


@dataclass
class Action:
    """One policy step: apply ``ops`` atomically, or ``submit`` to stop."""
    thought: str = ""
    ops: list[dict] = field(default_factory=list)
    submit: bool = False


def _check_role(role: int, bpm: int) -> None:
    if not 1 <= role <= bpm:
        raise ValueError(f"role {role} out of range 1..{bpm} for the current monomer")


def _beads_per_monomer(state: _repair.MappingState) -> tuple[int, int]:
    n_mon = int(state.mapping.get("n_monomers", 1) or 1)
    if state.n_beads % n_mon != 0:
        raise ValueError(
            f"bead count {state.n_beads} not divisible by n_monomers {n_mon}; "
            f"cannot tile a role-based op"
        )
    return n_mon, state.n_beads // n_mon


def _d2(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2


def _atoms_for_names(state, bead, names, ref_positions) -> list[int]:
    """Resolve heavy-atom ``names`` in ``bead`` to indices, **auto-carrying each
    heavy atom's hydrogens** — a hydrogen follows if its nearest in-bead heavy atom
    (by the reference frame) is one of the named atoms. So the policy names only
    heavy atoms and moves whole CHₙ groups. Falls back to exactly the named atoms
    when no reference positions are supplied; explicitly-named atoms always move.
    """
    idx_name = dict(zip(bead["atom_indices"], bead["atom_names"]))
    named = [i for i in bead["atom_indices"] if idx_name[i] in names]
    return _carry_hydrogens(state, bead, named, ref_positions)


def _carry_hydrogens(state, bead, named, ref_positions) -> list[int]:
    """``named`` atoms of ``bead`` plus every hydrogen whose nearest in-bead heavy
    atom (by the reference frame) is one of them."""
    result = set(named)
    heavy_named = [i for i in named if i in state.heavy_atoms]
    if ref_positions and heavy_named:
        heavy_in_bead = [i for i in bead["atom_indices"] if i in state.heavy_atoms]
        for i in bead["atom_indices"]:
            if i in state.heavy_atoms or i in result:
                continue
            pi = ref_positions.get(i)
            if pi is None:
                continue
            nearest = min(heavy_in_bead, key=lambda h: _d2(pi, ref_positions.get(h, pi)))
            if nearest in heavy_named:
                result.add(i)
    return sorted(result)


def _boundary_atoms(state, bead, target, names, ref_positions) -> list[int]:
    """Like ``_atoms_for_names``, for a move into a neighbouring monomer's bead. A
    shifted mapping can hold two atoms of the same name in one bead (a chain-end bead
    that absorbed its neighbour's atom); when a name matches more than one heavy atom,
    only those bonded to ``target`` move (needs the mapping's stored heavy-atom bonds).
    """
    from agent.rules import HEAVY_BONDS_KEY
    idx_name = dict(zip(bead["atom_indices"], bead["atom_names"]))
    named = [i for i in bead["atom_indices"] if idx_name[i] in names]
    pairs = state.mapping.get(HEAVY_BONDS_KEY)
    heavy = [i for i in named if i in state.heavy_atoms]
    if pairs and len({idx_name[i] for i in heavy}) < len(heavy):
        tgt = {i for i in target["atom_indices"] if i in state.heavy_atoms}
        nbr: dict[int, set[int]] = {}
        for a, b in pairs:
            nbr.setdefault(a, set()).add(b)
            nbr.setdefault(b, set()).add(a)
        keep = set()
        for nm in {idx_name[i] for i in heavy}:
            group = [i for i in heavy if idx_name[i] == nm]
            touching = [i for i in group if nbr.get(i, set()) & tgt]
            keep.update(touching if (len(group) > 1 and touching) else group)
        named = [i for i in named if i not in state.heavy_atoms or i in keep]
    return _carry_hydrogens(state, bead, named, ref_positions)


def apply_ops(
    state: _repair.MappingState,
    ops: list[dict],
    ref_positions: dict[int, tuple[float, float, float]] | None = None,
) -> _repair.MappingState:
    """Apply a list of role-based ops, each **tiled across every monomer**.

    Ops (roles are 1-based *within a monomer*; the same edit is applied to all
    ``n_monomers`` identical repeat units):
      - ``{"op": "reassign", "atom_names": [...], "from_role": r, "to_role": r}``,
        optionally with ``"monomer_offset": ±1``: send the atoms to ``to_role`` of the
        next (+1) or previous (-1) monomer instead, which shifts a bead boundary along
        the chain (the only kind of move a one-bead-per-monomer mapping has). Monomers
        whose neighbour does not exist (chain ends) are skipped.
      - ``{"op": "merge", "roles": [r, ...]}``
      - ``{"op": "split", "role": r, "group_a_atom_names": [...]}``
      - ``{"op": "retype", "role": r, "bead_type": "P5a"}``: set the Martini 3 type of
        that role in every monomer (a known type from ``agent.bead_types.DG_OW``; Q/D
        types only on charged beads). Atoms do not move, so the objective is unchanged.

    Returns a new state (input untouched). Raises ``ValueError`` on any invalid op
    — the controller turns that into a rejected step + feedback. Merges/splits are
    processed high-monomer-first so lower monomers' bead indices stay valid across
    the reindexing.
    """
    cur = state
    for op in ops:
        n_mon, bpm = _beads_per_monomer(cur)
        kind = op.get("op")
        if kind == "reassign":
            names = set(op["atom_names"])
            fr, to = int(op["from_role"]), int(op["to_role"])
            off = int(op.get("monomer_offset") or 0)
            _check_role(fr, bpm)
            _check_role(to, bpm)
            if off not in (-1, 0, 1):
                raise ValueError(f"monomer_offset must be -1, 0 or +1 (got {off})")
            if off == 0 and fr == to:
                raise ValueError(f"reassign from role {fr} to the same role {to} changes nothing; "
                                 "pick a different to_role, or monomer_offset ±1 to cross monomers")
            if off == 0:
                for m in range(n_mon):
                    bead = cur.bead(m * bpm + fr)
                    atoms = _atoms_for_names(cur, bead, names, ref_positions)
                    if atoms:
                        cur = _repair.reassign_atoms(cur, atoms, m * bpm + to)
            else:
                # Resolve every monomer's atoms on the unedited state first: applied one
                # monomer at a time, an atom moved into the next monomer's bead would be
                # picked up again there and carried all the way down the chain.
                moves = []
                for m in range(n_mon):
                    if 0 <= m + off < n_mon:
                        atoms = _boundary_atoms(cur, cur.bead(m * bpm + fr), cur.bead((m + off) * bpm + to),
                                                names, ref_positions)
                        if atoms:
                            moves.append((atoms, (m + off) * bpm + to))
                for atoms, target in moves:
                    cur = _repair.reassign_atoms(cur, atoms, target)
        elif kind == "merge":
            roles = sorted(int(r) for r in op["roles"])
            if len(roles) < 2:
                raise ValueError("merge needs >= 2 roles")
            for r in roles:
                _check_role(r, bpm)
            for m in range(n_mon - 1, -1, -1):
                cur = _repair.merge_beads(cur, [m * bpm + r for r in roles])
        elif kind == "split":
            role = int(op["role"])
            names = set(op["group_a_atom_names"])
            _check_role(role, bpm)
            for m in range(n_mon - 1, -1, -1):
                bead = cur.bead(m * bpm + role)
                ga = _atoms_for_names(cur, bead, names, ref_positions)
                cur = _repair.split_bead(cur, m * bpm + role, ga, ref_positions=ref_positions)
        elif kind == "retype":
            from .bead_types import is_known_type
            role, new = int(op["role"]), str(op["bead_type"])
            _check_role(role, bpm)
            if not is_known_type(new):
                raise ValueError(f"unknown Martini 3 bead type {new!r}")
            cur = _repair._clone(cur)
            for m in range(n_mon):
                bead = cur.bead(m * bpm + role)
                if new.lstrip("ST")[:1] in ("Q", "D") and not bead.get("charge"):
                    raise ValueError(f"{new} is a charged type but role {role} carries no charge")
                bead["bead_type"] = new
        else:
            raise ValueError(f"unknown op {kind!r} (expected reassign/merge/split/retype)")
    return cur


# ---------- rule check (hard constraints) ----------


def default_rule_check(state: _repair.MappingState) -> list[str]:
    """The loop's hard constraint = the error-severity subset of the full Martini
    rule checker (``agent.rules``): a bead over 4 or under 2 heavy atoms, an empty
    bead, a charged non-Q-type bead, or a split functional group (for molecules with
    a functional-group table — PSBMA's sulfonate and ammonium), or a bead whose heavy
    atoms are not bonded into one fragment (when the mapping stores its heavy-atom
    bonds, ``agent.rules.HEAVY_BONDS_KEY``). Relabel-fixable
    *sizing* warnings (heavy count vs size-class prefix) are intentionally NOT hard
    constraints — they must not block a size-changing repair like PSBMA's W2 (which
    leaves a 3-heavy T-bead that a relabel, not an atom move, fixes).

    Functional-group integrity became a hard constraint on 2026-12-14: until then the
    prompt only asked the LLM not to split groups, and Gemma 4 31B split PSBMA's
    sulfonate to reach an invalid 0.0217 (RESULTS.md, R5)."""
    from agent.rules import functional_groups_for, hard_violations
    return hard_violations(state, functional_groups_for(state))


def structural_rule_check(state: _repair.MappingState) -> list[str]:
    """``default_rule_check`` without functional-group integrity or bead
    connectivity: bead size and charge only. For the ablation arms that test whether
    a search stays chemically valid *without* being told those rules (RESULTS.md,
    R4); it also keeps R4's greedy baselines as they were run."""
    from agent.rules import hard_violations
    return hard_violations(state, connectivity=False)


# ---------- atom connectivity (optional extra observation) ----------

_LONG_BOND_ELEMENTS = {"S", "P", "CL", "BR"}


def _bond_cutoff_nm(name_a: str, name_b: str) -> float:
    """Heavy-atom bond cutoff: 0.17 nm (C/N/O bonds are <= ~0.155 nm, 1-3 contacts
    >= ~0.24 nm), widened to 0.19 nm when S/P/Cl is involved (C-S ~0.18 nm) and
    0.21 nm for Br (PSBMA's C-Br terminator is 0.198 nm, next contact 0.28 nm)."""
    els = {_repair._element_of(name_a), _repair._element_of(name_b)}
    if "BR" in els:
        return 0.21
    return 0.19 if els & _LONG_BOND_ELEMENTS else 0.17


def infer_heavy_atom_bonds(
    aa_top: str | Path,
    aa_traj: str | Path | list,
    *,
    n_frames: int = 200,
) -> list[tuple[int, int]]:
    """Every heavy-atom bond of the AA system, as sorted 1-based index pairs.

    Same rule as ``infer_atom_bonds`` (median distance over ~``n_frames`` evenly
    spaced frames, element-aware cutoff), over the whole chain. Stored in a mapping
    JSON under ``agent.rules.HEAVY_BONDS_KEY`` it lets the rule checker require
    connected beads without the trajectory (``scripts/add_heavy_atom_bonds.py``).
    """
    import MDAnalysis as mda
    import numpy as np
    from MDAnalysis.lib.distances import distance_array

    traj = [str(p) for p in aa_traj] if isinstance(aa_traj, (list, tuple)) else str(aa_traj)
    u = mda.Universe(str(aa_top), traj)
    heavy = u.atoms[[_repair._element_of(a.name) != "H" for a in u.atoms]]
    step = max(1, len(u.trajectory) // max(1, n_frames))
    med = np.median(np.asarray([distance_array(heavy.positions, heavy.positions, box=ts.dimensions)
                                for ts in u.trajectory[::step]]), axis=0) / 10.0   # Å -> nm
    names = [a.name for a in heavy]
    idx = [int(a.index) + 1 for a in heavy]
    return [(idx[i], idx[j]) for i in range(len(heavy)) for j in range(i + 1, len(heavy))
            if med[i, j] < _bond_cutoff_nm(names[i], names[j])]


def format_atom_bonds(
    cur: dict[int, str],
    prev: dict[int, str],
    nxt: dict[int, str],
    dist: Callable[[int, int], float],
) -> str:
    """One observation line listing heavy-atom covalent bonds of a monomer.

    ``cur`` / ``prev`` / ``nxt`` map AA atom index -> name for the heavy atoms of a
    monomer and its neighbours (empty dicts if none); ``dist(i, j)`` returns a typical
    (e.g. median) distance in nm. Bonds = pairs closer than ``_bond_cutoff_nm``.
    """
    names = {**prev, **nxt, **cur}

    def bonded(i: int, j: int) -> bool:
        return dist(i, j) < _bond_cutoff_nm(names[i], names[j])

    key = lambda s: (len(s), s)  # noqa: E731
    ids = sorted(cur)
    intra = sorted({tuple(sorted((cur[i], cur[j]), key=key))
                    for a, i in enumerate(ids) for j in ids[a + 1:] if bonded(i, j)},
                   key=lambda p: (key(p[0]), key(p[1])))
    inter = [f"{cur[i]}-{other[j]}({tag})"
             for tag, other in (("previous monomer", prev), ("next monomer", nxt))
             for i in ids for j in sorted(other) if bonded(i, j)]
    text = ("covalent bonds between heavy atoms (same atom names in every monomer): "
            + ", ".join(f"{x}-{y}" for x, y in intra))
    if inter:
        text += "; backbone links: " + ", ".join(inter)
    return text


def infer_atom_bonds(
    state: _repair.MappingState,
    aa_top: str | Path,
    aa_traj: str | Path | list,
    *,
    n_frames: int = 200,
) -> str | None:
    """Infer a mid-chain monomer's heavy-atom bonds from the AA trajectory and render
    them with ``format_atom_bonds`` (None if the mapping is not monomer-regular).

    Uses the MEDIAN distance over ~``n_frames`` evenly spaced frames, because a
    single frame can carry strained 1-3 contacts short enough to look bonded. The
    AA topology need not carry bonds (a ``.gro`` works). Showing these bonds to the
    policy (``--show-atom-bonds``) saves it from inferring the molecule's structure
    from atom names, which is what made a local reasoning model either think until
    ``max_tokens`` or guess; with them it found the PSBMA repair (RESULTS.md R5).
    """
    import MDAnalysis as mda
    import numpy as np
    from MDAnalysis.lib.distances import distance_array

    try:
        n_mon, bpm = _beads_per_monomer(state)
    except ValueError:
        return None

    def heavy_of(m: int) -> dict[int, str]:
        if not 0 <= m < n_mon:
            return {}
        out: dict[int, str] = {}
        for r in range(1, bpm + 1):
            b = state.bead(m * bpm + r)
            out.update({i: nm for i, nm in zip(b["atom_indices"], b["atom_names"])
                        if i in state.heavy_atoms})
        return out

    mid = n_mon // 2
    cur, prev, nxt = heavy_of(mid), heavy_of(mid - 1), heavy_of(mid + 1)
    idx = sorted(set(cur) | set(prev) | set(nxt))
    traj = [str(p) for p in aa_traj] if isinstance(aa_traj, (list, tuple)) else str(aa_traj)
    u = mda.Universe(str(aa_top), traj)
    ag = u.atoms[[i - 1 for i in idx]]
    step = max(1, len(u.trajectory) // max(1, n_frames))
    stack = [distance_array(ag.positions, ag.positions, box=ts.dimensions) / 10.0  # Å -> nm
             for ts in u.trajectory[::step]]
    med = np.median(np.asarray(stack), axis=0)
    pos = {i: k for k, i in enumerate(idx)}
    return format_atom_bonds(cur, prev, nxt, lambda i, j: float(med[pos[i], pos[j]]))


# ---------- observation ----------


def format_observation(
    state: _repair.MappingState,
    ev,
    *,
    best_obj: float,
    it: int,
    max_iters: int,
    last_result: str | None,
    atom_bonds: str | None = None,
) -> str:
    """Render the feedback the policy sees each step: objective, worst terms,
    the monomer SMILES when the mapping stores one, and one monomer's bead layout
    (roles + atom names) so it can pick an edit. ``atom_bonds`` (from ``infer_atom_bonds``) is appended when given."""
    lines = [
        f"iteration {it}/{max_iters} | current objective {ev.objective:.4f} "
        f"(lower is better) | best so far {best_obj:.4f}"
    ]
    if last_result:
        lines.append(f"result of last action: {last_result}")
    terms = sorted(getattr(ev.breakdown, "terms", []), key=lambda t: t.error, reverse=True)
    if terms:
        lines.append("per-term Gaussianity, worst first (err = 1 - R², 0 = perfect Gaussian):")
        for t in terms[:8]:
            lines.append(f"    {t.kind:<5} {t.label:<18} R²={t.r2:.3f}  err={t.error:.3f}")
    try:
        from agent.validate import cross_monomer_links, use_cross_monomer
        n_mon, bpm = _beads_per_monomer(state)
        links = cross_monomer_links(state, bpm) if use_cross_monomer(state, None) else []
        # with cross-monomer moves the first bead is a chain end once a boundary has
        # shifted, so show a mid-chain monomer instead
        first = (n_mon // 2) * bpm if links else 0
        smiles = state.mapping.get("monomer_smiles")
        if smiles:
            lines.append(f"monomer (capped repeat unit, SMILES): {smiles}  — the atom names below "
                         "are the AA force field's, not in SMILES order")
        lines.append(f"bead layout (one of {n_mon} identical monomers; roles 1..{bpm}; "
                     f"heavy atoms only — their H's move with them):")
        for r in range(1, bpm + 1):
            b = state.bead(first + r)
            heavy = [nm for i, nm in zip(b["atom_indices"], b["atom_names"])
                     if i in state.heavy_atoms]
            lines.append(f"    role {r}: {b['bead_type']:<5} heavy_atoms={heavy}")
        try:
            from .bead_types import type_report
            report = type_report(state)
        except Exception:
            report = None
        if report:
            lines.append("  bead-type hints (ΔG water→octanol, kJ/mol, + = apolar; from the "
                         "fragment's measured log P, else an RDKit Crippen estimate):")
            for x in report:
                cur = "?" if x["dg_current"] is None else f"{x['dg_current']:+.1f}"
                near = ", ".join(f"{t} {v:+.1f}" for t, v in x["candidates"])
                lines.append(f"    role {x['role']}: fragment {x['fragment']} ({x['source']}) "
                             f"{x['dg_pred']:+.1f}; current {x['current']} {cur}; closest {near}")
        intra = sorted({(min(bd.i, bd.j), max(bd.i, bd.j)) for bd in state.bonds
                        if bd.i <= bpm and bd.j <= bpm})
        if intra:
            lines.append("  bonded role pairs (reassign/merge only work between bonded "
                         "roles): " + ", ".join(f"{i}-{j}" for i, j in intra))
        if links:
            lines.append("  bonded role pairs across monomers (reassign with monomer_offset): "
                         + ", ".join(f"{fr}→{to} ({off:+d})" for fr, to, off in links))
    except ValueError:
        lines.append(f"(irregular monomer structure: {state.n_beads} beads)")
    if atom_bonds:
        lines.append("  " + atom_bonds)
    return "\n".join(lines)


# ---------- policies ----------


class _EvalResult(Protocol):
    """Structural type for whatever ``evaluate_fn`` returns (real EvalResult or a
    test fake): a scalar ``objective`` plus a ``breakdown`` with per-term stats."""
    objective: float
    breakdown: object


class Policy(Protocol):
    def propose(self, observation: str) -> Action: ...


class ScriptedPolicy:
    """Replay a fixed list of ``Action``s (then ``submit``). Deterministic — used
    for tests and as a trivial baseline in the agentic-vs-deterministic ablation."""

    def __init__(self, actions: list[Action]):
        self._actions = list(actions)
        self._i = 0

    def propose(self, observation: str) -> Action:
        if self._i >= len(self._actions):
            return Action(thought="scripted: done", submit=True)
        a = self._actions[self._i]
        self._i += 1
        return a


_SYSTEM_PROMPT = """\
You refine a Martini 3 coarse-grained MAPPING of a polymer by regrouping which \
all-atom atoms belong to which CG bead. Objective: make every bead bond-length \
and bead angle distribution — measured by projecting the AA trajectory through \
the mapping — as close to a single Gaussian as possible, i.e. MAXIMIZE each \
term's R² (minimize err = 1 - R²), lowering the mean objective.

Physical intuition:
- A broad or bimodal bond/angle means a rotatable/floppy degree of freedom is \
buried inside a bead or split awkwardly across a bead boundary. Fix it by moving \
the boundary atom(s) to a neighbouring bead, or by merging/splitting so the \
rotatable bond becomes a clean inter-bead bond.
- Re-centring a charged bead on its charged atom often needs a COUPLED SWAP in one \
atomic edit: push one substituent OUT to a neighbour and pull an atom from the OTHER \
neighbour IN, so the bead stays <= 4 heavy but its centroid shifts onto the charge. \
Consider every bonded boundary, including the aliphatic linker/tail beads, not just \
the polar groups.

Hard constraints (Martini): every bead holds 2 to 4 heavy atoms (a 1-heavy-atom \
bead is not a Martini bead, even if it scores well); every bead's heavy atoms must \
be bonded to each other as one connected fragment; do not split a \
chemical functional group (ester, sulfonate, ammonium) across beads. Rule-breaking \
edits are rejected and returned to you — fix and retry.

Name ONLY heavy atoms (C, N, O, S); each heavy atom's hydrogens move with it \
automatically. The bead layout lists heavy atoms only.

Every op is TILED automatically across all identical monomers: give roles within \
ONE monomer (1-based) and heavy-atom names. A reassign may also set monomer_offset \
+1 or -1 to send the atoms to to_role of the NEXT or PREVIOUS monomer: this shifts \
a bead boundary along the backbone, and is the only kind of move when each monomer \
is a single bead (chain-end beads then absorb or give up the leftover atoms). You may pass several ops in one \
edit_mapping call; they apply atomically, so a two-move swap that keeps every bead \
<= 4 heavy is allowed even if either move alone would break the rule — this is often \
how to re-centre a charged bead (move one heavy atom in and another out together).

Bead TYPES: a retype op sets one role's Martini 3 type in every monomer. Types do not change the objective (it measures geometry only) but decide how the CG model partitions between water and apolar surroundings, so set them before you submit. The observation lists, per role, the bead fragment's water→octanol transfer free energy (from its measured log P where known, else an estimate that under-rates amide and ester polarity) and the closest Martini 3 types; use them together with chemistry. Keep the size prefix matched to the bead (2 heavy atoms T, 3 S, 4 regular) and a/d labels for H-bond acceptors/donors.

You ALWAYS work from the best mapping found so far. An edit that lowers the \
objective is kept; an edit that does NOT is automatically discarded (you still see \
its score as feedback, then you are back at the best mapping). So never revert by \
hand, and never repeat an edit that just failed — each turn propose a genuinely \
different idea (a different bead boundary, a coupled two-move swap, a merge or \
split), or submit when you have run out of chemically-motivated moves.

Each turn: reason briefly, then call edit_mapping with one or more ops, or submit \
when no further chemically-motivated improvement is available. Prefer small, \
justified edits."""

_EDIT_TOOL = {
    "name": "edit_mapping",
    "description": "Apply one or more atom-regrouping or retype ops (tiled across all "
                   "monomers), atomically; the mapping is then re-scored and returned to you.",
    "input_schema": {
        "type": "object",
        "properties": {
            "thought": {"type": "string", "description": "brief chemical rationale"},
            "ops": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "op": {"type": "string", "enum": ["reassign", "merge", "split", "retype"]},
                        "atom_names": {"type": "array", "items": {"type": "string"}},
                        "from_role": {"type": "integer"},
                        "to_role": {"type": "integer"},
                        "monomer_offset": {"type": "integer", "enum": [-1, 0, 1],
                                           "description": "reassign only: 0 (default) = to_role in the "
                                                          "same monomer; +1 / -1 = to_role of the next / "
                                                          "previous monomer"},
                        "roles": {"type": "array", "items": {"type": "integer"}},
                        "role": {"type": "integer"},
                        "group_a_atom_names": {"type": "array", "items": {"type": "string"}},
                        "bead_type": {"type": "string",
                                      "description": "retype only: Martini 3 type, e.g. TC4, SP2a, P5a"},
                    },
                    "required": ["op"],
                },
            },
        },
        "required": ["thought", "ops"],
    },
}

_SUBMIT_TOOL = {
    "name": "submit",
    "description": "Stop refining; the best valid mapping seen is returned.",
    "input_schema": {
        "type": "object",
        "properties": {"thought": {"type": "string"}},
    },
}


def _openai_tools() -> list[dict]:
    """The two tools in OpenAI function-calling format (from the schemas above)."""
    return [
        {"type": "function", "function": {"name": t["name"], "description": t["description"],
                                          "parameters": t["input_schema"]}}
        for t in (_EDIT_TOOL, _SUBMIT_TOOL)
    ]


class LLMPolicy:
    """Agentic driver: an LLM proposes edits via tool-use over the observation.

    Speaks the **OpenAI-compatible** chat/tool protocol (via ``requests``), so it
    works with OpenRouter (the default), a native OpenAI endpoint, a local vLLM /
    LiteLLM server, or any compatible gateway — no vendor SDK needed. The
    conversation is stateful: each fresh observation is delivered as the ``tool``
    result for the model's previous tool call, so it sees the consequence
    (accepted Δ / rejection reason) of its last edit.

    Endpoint knobs (all optional; see ``add_llm_args`` / ``--llm-config``):

    - ``base_url``: defaults to ``$OPENAI_BASE_URL``, else OpenRouter.
    - ``api_key_env``: env var holding the key (falls back to ``$OPENAI_API_KEY``).
      Only OpenRouter requires a key; a self-hosted endpoint may run keyless, in
      which case no ``Authorization`` header is sent.
    - ``tool_choice``: ``"auto"`` (default) or ``"required"``. ``required`` forces
      every reply to be a tool call — safe here because ``submit`` is itself a
      tool, and it stops reasoning models from replying with prose instead.
    - ``extra_body``: extra JSON merged into every request, for server-specific
      options such as ``{"chat_template_kwargs": {"enable_thinking": false}}``.
    - ``max_retries``: if a reply is not a usable action — no tool call (e.g. a
      reasoning model hit ``max_tokens`` mid-thought), or an ``edit_mapping`` call
      with no ops / unparseable arguments — re-ask this many times with a reminder
      before giving up. Retries are stateless: failed attempts and reminders are
      never kept in the conversation, so the model cannot copy a bad reply on later
      turns. Giving up is logged as a ``submit`` with the reason.
    - ``timeout``: seconds per HTTP request (a busy shared cluster can queue a
      request for minutes).
    """

    DEFAULT_BASE_URL = "https://openrouter.ai/api/v1"

    def __init__(
        self,
        model: str = "anthropic/claude-sonnet-4.6",
        *,
        base_url: str | None = None,
        api_key_env: str = "OPENROUTER_API_KEY",
        max_tokens: int = 1500,
        temperature: float = 0.0,
        timeout: float = 600,
        tool_choice: str = "auto",
        extra_body: dict | None = None,
        max_retries: int = 2,
    ):
        try:
            import requests
        except ImportError as e:
            raise ImportError("LLMPolicy needs `requests` (pip install requests)") from e
        if tool_choice not in ("auto", "required"):
            raise ValueError(f"tool_choice must be 'auto' or 'required', got {tool_choice!r}")
        self._requests = requests
        self._model = model
        self._base_url = (base_url or os.environ.get("OPENAI_BASE_URL")
                          or self.DEFAULT_BASE_URL).rstrip("/")
        self._api_key = os.environ.get(api_key_env) or os.environ.get("OPENAI_API_KEY") or None
        if not self._api_key and self._base_url == self.DEFAULT_BASE_URL:
            raise RuntimeError(f"no API key found for OpenRouter: set ${api_key_env} "
                               f"(or pass --base-url for a self-hosted endpoint)")
        self._max_tokens = int(max_tokens)
        self._temperature = float(temperature)
        self._timeout = float(timeout)
        self._tool_choice = tool_choice
        self._extra_body = dict(extra_body or {})
        self._max_retries = max(0, int(max_retries))
        self._tools = _openai_tools()
        self._messages: list[dict] = [{"role": "system", "content": _SYSTEM_PROMPT}]
        self._pending_tool_call_id: str | None = None

    def describe(self) -> dict:
        """Provenance for the trajectory log (never includes the API key)."""
        return {"policy": "llm", "model": self._model, "base_url": self._base_url,
                "temperature": self._temperature, "max_tokens": self._max_tokens,
                "tool_choice": self._tool_choice, "extra_body": self._extra_body,
                "max_retries": self._max_retries}

    def _post(self, messages: list[dict]) -> dict:
        headers = {"Content-Type": "application/json",
                   "X-Title": "autoMartiniAgent repair loop"}
        if self._api_key:
            headers["Authorization"] = f"Bearer {self._api_key}"
        body = dict(self._extra_body)
        body.update({"model": self._model, "max_tokens": self._max_tokens,
                     "temperature": self._temperature, "messages": messages,
                     "tools": self._tools, "tool_choice": self._tool_choice})
        resp = self._requests.post(self._base_url + "/chat/completions", headers=headers,
                                   json=body, timeout=self._timeout)
        resp.raise_for_status()
        data = resp.json()
        if not data.get("choices"):
            raise RuntimeError(f"unexpected API response: {json.dumps(data)[:400]}")
        return data["choices"][0]

    @staticmethod
    def _parse_arguments(raw) -> dict | None:
        """Tool arguments arrive as a JSON string (spec) or, from some servers, a dict."""
        if isinstance(raw, dict):
            return raw
        try:
            parsed = json.loads(raw or "{}")
        except (TypeError, json.JSONDecodeError):
            return None
        return parsed if isinstance(parsed, dict) else None

    @classmethod
    def _usable(cls, msg: dict) -> tuple[dict | None, dict | None, str]:
        """Return ``(tool_call, args, "")`` for a usable action, else ``(None, None, why)``.

        Usable = a ``submit`` call, or an ``edit_mapping`` call whose arguments parse
        to an object with a non-empty ``ops`` list.
        """
        tool_calls = msg.get("tool_calls") or []
        if not tool_calls:
            return None, None, "did not call a tool"
        tc = tool_calls[0]
        fn = tc.get("function") or {}
        name = fn.get("name")
        args = cls._parse_arguments(fn.get("arguments"))
        if name == "submit":
            return tc, args or {}, ""
        if name != "edit_mapping":
            return None, None, f"called an unknown tool {name!r}"
        if args is None:
            return None, None, "called edit_mapping with arguments that are not valid JSON"
        ops = args.get("ops")
        if not isinstance(ops, list) or not ops:
            return None, None, "called edit_mapping with no ops"
        return tc, args, ""

    def propose(self, observation: str) -> Action:
        if self._pending_tool_call_id is None:
            self._messages.append({"role": "user", "content": observation})
        else:
            self._messages.append({"role": "tool", "tool_call_id": self._pending_tool_call_id,
                                   "content": observation})
        self._pending_tool_call_id = None

        why, finish = "", None
        for attempt in range(self._max_retries + 1):
            messages = self._messages
            if attempt:  # stateless retry: the failed reply + reminder never enter history
                cut = " and was cut off at the token limit" if finish == "length" else ""
                messages = self._messages + [{"role": "user", "content": (
                    f"Your last reply {why}{cut}. Keep your reasoning brief and respond now "
                    f"by calling edit_mapping with at least one op, or submit.")}]
            choice = self._post(messages)
            msg = choice.get("message") or {}
            finish = choice.get("finish_reason")
            tc, args, why = self._usable(msg)
            if tc is not None:
                break
        else:
            return Action(thought=f"(no usable action after {self._max_retries + 1} attempt(s): "
                                  f"last reply {why}; finish_reason={finish})", submit=True)

        fn = tc.get("function") or {}
        raw_args = fn.get("arguments")
        # keep exactly one tool_call in history so we owe exactly one tool response
        self._messages.append({
            "role": "assistant", "content": msg.get("content"),
            "tool_calls": [{"id": tc["id"], "type": "function",
                            "function": {"name": fn.get("name"),
                                         "arguments": raw_args if isinstance(raw_args, str)
                                         else json.dumps(raw_args or {})}}],
        })
        self._pending_tool_call_id = tc["id"]
        if fn.get("name") == "submit":
            return Action(thought=args.get("thought", ""), submit=True)
        return Action(thought=args.get("thought", ""), ops=args["ops"])


# ---------- LLM endpoint configuration (shared by loop / validate / ablation CLIs) ----------

LLM_CONFIG_ENV = "AUTOMARTINI_LLM_CONFIG"

_LLM_KEYS = ("model", "base_url", "api_key_env", "temperature", "max_tokens", "timeout",
             "tool_choice", "extra_body", "max_retries")

_LLM_BUILTIN_DEFAULTS = {
    "model": "anthropic/claude-sonnet-4.6", "base_url": None,
    "api_key_env": "OPENROUTER_API_KEY", "temperature": 0.0, "max_tokens": 1500,
    "timeout": 600, "tool_choice": "auto", "extra_body": {}, "max_retries": 2,
}


def load_llm_config(path: str | Path) -> dict:
    """Read an LLM endpoint config (JSON object with keys from ``_LLM_KEYS``)."""
    cfg = json.loads(Path(path).read_text())
    if not isinstance(cfg, dict):
        raise ValueError(f"{path}: LLM config must be a JSON object")
    unknown = sorted(set(cfg) - set(_LLM_KEYS))
    if unknown:
        raise ValueError(f"{path}: unknown LLM config key(s) {unknown}; allowed: {list(_LLM_KEYS)}")
    if not isinstance(cfg.get("extra_body", {}), dict):
        raise ValueError(f"{path}: extra_body must be a JSON object")
    return cfg


def add_llm_args(p: argparse.ArgumentParser, *, model: str | None = None,
                 temperature: float | None = None) -> None:
    """Register the LLM endpoint flags. ``model`` / ``temperature`` set this command's
    defaults. Precedence: built-in < command default < config file < CLI flag."""
    g = p.add_argument_group("LLM endpoint (any OpenAI-compatible server)")
    g.add_argument("--llm-config", default=None,
                   help=f"JSON file with endpoint settings (keys: {', '.join(_LLM_KEYS)}); "
                        f"default ${LLM_CONFIG_ENV} if set")
    g.add_argument("--model", default=None, help="model id/slug")
    g.add_argument("--base-url", default=None,
                   help="OpenAI-compatible base URL (default $OPENAI_BASE_URL, else OpenRouter)")
    g.add_argument("--api-key-env", default=None,
                   help="env var holding the API key (default OPENROUTER_API_KEY; "
                        "falls back to OPENAI_API_KEY; keyless OK for self-hosted endpoints)")
    g.add_argument("--temperature", type=float, default=None,
                   help="sampling temperature; raise (e.g. 0.6) with --restarts for diversity")
    g.add_argument("--max-tokens", type=int, default=None)
    g.add_argument("--timeout", type=float, default=None, help="seconds per LLM request")
    g.add_argument("--tool-choice", choices=["auto", "required"], default=None,
                   help="'required' forces a tool call every turn (recommended for "
                        "reasoning models that otherwise answer in prose)")
    g.add_argument("--extra-body", default=None,
                   help="JSON object merged into every request body")
    g.add_argument("--no-thinking", action="store_true",
                   help="shortcut for extra_body chat_template_kwargs.enable_thinking=false "
                        "(vLLM/SGLang reasoning models)")
    g.add_argument("--llm-retries", type=int, default=None, dest="max_retries",
                   help="re-asks when a reply has no tool call (default 2)")
    cmd = {}
    if model is not None:
        cmd["model"] = model
    if temperature is not None:
        cmd["temperature"] = temperature
    p.set_defaults(_llm_command_defaults=cmd)


def llm_settings(args: argparse.Namespace) -> dict:
    """Resolve ``LLMPolicy`` kwargs from defaults, config file and CLI flags."""
    s = dict(_LLM_BUILTIN_DEFAULTS)
    s["extra_body"] = {}
    s.update(getattr(args, "_llm_command_defaults", {}) or {})
    cfg_path = getattr(args, "llm_config", None) or os.environ.get(LLM_CONFIG_ENV)
    if cfg_path:
        s.update(load_llm_config(cfg_path))
    for k in ("model", "base_url", "api_key_env", "temperature", "max_tokens", "timeout",
              "tool_choice", "max_retries"):
        v = getattr(args, k, None)
        if v is not None:
            s[k] = v
    extra = dict(s.get("extra_body") or {})
    if getattr(args, "extra_body", None):
        cli_extra = json.loads(args.extra_body)
        if not isinstance(cli_extra, dict):
            raise ValueError("--extra-body must be a JSON object")
        extra.update(cli_extra)
    if getattr(args, "no_thinking", False):
        ctk = dict(extra.get("chat_template_kwargs") or {})
        ctk["enable_thinking"] = False
        extra["chat_template_kwargs"] = ctk
    s["extra_body"] = extra
    return s


def llm_policy_from_args(args: argparse.Namespace) -> LLMPolicy:
    s = llm_settings(args)
    model = s.pop("model")
    return LLMPolicy(model, **s)


# ---------- controller ----------


@dataclass
class TrajectoryStep:
    iteration: int
    thought: str
    ops: list[dict]
    accepted: bool          # rule-valid and applied (working state advanced)
    improved: bool          # produced a new best
    objective: float | None  # objective after the edit (None if rejected)
    best_objective: float
    note: str               # human-readable result / rejection reason


@dataclass
class LoopResult:
    initial_objective: float
    best_objective: float
    n_iterations: int
    stop_reason: str        # "submit" | "plateau" | "budget"
    trajectory: list[TrajectoryStep] = field(default_factory=list)
    policy: dict = field(default_factory=dict)  # provenance: which policy/model/endpoint


def run_loop(
    state: _repair.MappingState,
    policy: Policy,
    evaluate_fn: Callable[[_repair.MappingState], _EvalResult],
    *,
    ref_positions: dict[int, tuple[float, float, float]] | None = None,
    rule_check: Callable[[_repair.MappingState], list[str]] = default_rule_check,
    max_iters: int = 12,
    plateau_k: int = 4,
    atom_bonds: str | None = None,
) -> tuple[_repair.MappingState, LoopResult]:
    """Drive ``policy`` over ``state``, returning the best valid mapping + a log.

    ``evaluate_fn(state)`` must return an object with ``.objective`` (float, lower =
    better) and ``.breakdown.terms`` (per-term R² for the observation). For real
    runs wrap ``agent.evaluate.evaluate_state``; tests inject a fast fake.
    """
    working = state
    working_ev = evaluate_fn(working)
    best_state, best_obj, best_ev = working, working_ev.objective, working_ev
    initial_obj = working_ev.objective
    traj: list[TrajectoryStep] = []
    last_result: str | None = None
    iters_since_improve = 0
    stop_reason = "budget"

    for it in range(1, max_iters + 1):
        obs = format_observation(
            working, working_ev, best_obj=best_obj, it=it, max_iters=max_iters,
            last_result=last_result, atom_bonds=atom_bonds,
        )
        action = policy.propose(obs)

        if action.submit:
            stop_reason = "submit"
            traj.append(TrajectoryStep(it, action.thought, [], False, False, None,
                                       best_obj, "submit"))
            break

        if not action.ops:
            last_result = "REJECTED (invalid edit): edit_mapping was called with no ops"
            traj.append(TrajectoryStep(it, action.thought, [], False, False,
                                       None, best_obj, last_result))
            continue

        # apply (atomic) → rule-check → evaluate
        try:
            cand = apply_ops(working, action.ops, ref_positions=ref_positions)
        except Exception as e:  # invalid op / partition break
            last_result = f"REJECTED (invalid edit): {e}"
            traj.append(TrajectoryStep(it, action.thought, action.ops, False, False,
                                       None, best_obj, last_result))
            continue

        violations = rule_check(cand)
        if violations:
            last_result = "REJECTED (Martini rule): " + "; ".join(violations[:3])
            traj.append(TrajectoryStep(it, action.thought, action.ops, False, False,
                                       None, best_obj, last_result))
            continue

        if all(op.get("op") == "retype" for op in action.ops):
            # bead types do not enter the AA projection, so the objective is unchanged:
            # keep the new types without re-scoring (and without counting a plateau step)
            best_state = working = cand
            last_result = (f"ACCEPTED (retype): types now "
                           f"{[b['bead_type'] for b in cand.beads[:_beads_per_monomer(cand)[1]]]}; "
                           f"objective unchanged at {best_obj:.4f}")
            traj.append(TrajectoryStep(it, action.thought, action.ops, True, False,
                                       best_obj, best_obj, last_result))
            continue

        cand_ev = evaluate_fn(cand)
        improved = cand_ev.objective < best_obj - 1e-12
        if improved:
            best_state, best_obj, best_ev = cand, cand_ev.objective, cand_ev
            working, working_ev = cand, cand_ev
            iters_since_improve = 0
            last_result = (f"ACCEPTED, new best objective {cand_ev.objective:.4f} "
                           f"(Δ {cand_ev.objective - initial_obj:+.4f} vs start)")
        else:
            # hill-climb: discard the non-improving edit; keep proposing from best
            working, working_ev = best_state, best_ev
            iters_since_improve += 1
            last_result = (f"DISCARDED: objective {cand_ev.objective:.4f} did not beat best "
                           f"{best_obj:.4f}; reverted to best — try a different edit")
        traj.append(TrajectoryStep(it, action.thought, action.ops, improved, improved,
                                   cand_ev.objective, best_obj, last_result))

        if iters_since_improve >= plateau_k:
            stop_reason = "plateau"
            break

    result = LoopResult(
        initial_objective=initial_obj, best_objective=best_obj,
        n_iterations=len(traj), stop_reason=stop_reason, trajectory=traj,
        policy=(policy.describe() if hasattr(policy, "describe")
                else {"policy": type(policy).__name__}),
    )
    return best_state, result


def run_loop_restarts(
    state: _repair.MappingState,
    make_policy: Callable[[], Policy],
    evaluate_fn: Callable[[_repair.MappingState], _EvalResult],
    *,
    restarts: int = 1,
    on_restart: Callable[[int, LoopResult], None] | None = None,
    **kw,
) -> tuple[_repair.MappingState, LoopResult]:
    """Run the loop ``restarts`` times (a fresh policy each) and keep the best.

    Best-of-N over a stochastic policy: a single LLM pass may miss a good edit, so
    N independent runs sharply raise the hit rate (use `temperature > 0` for
    diversity). ``evaluate_fn`` is content-hash cached, so candidates repeated
    across restarts are not re-projected.
    """
    best_state, best_result = state, None
    for k in range(1, max(1, restarts) + 1):
        s, r = run_loop(state, make_policy(), evaluate_fn, **kw)
        if on_restart:
            on_restart(k, r)
        if best_result is None or r.best_objective < best_result.best_objective:
            best_state, best_result = s, r
    return best_state, best_result  # type: ignore[return-value]


def write_trajectory(result: LoopResult, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(asdict(result), indent=2))
    return path


# ---------- CLI ----------


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run the agentic CG-mapping repair loop")
    p.add_argument("--mapping", required=True)
    p.add_argument("--itp", required=True)
    p.add_argument("--aa-top", required=True)
    p.add_argument("--aa-traj", required=True, nargs="+")
    p.add_argument("--cg-struct", default=None, help="AA .gro for split ref positions (optional)")
    p.add_argument("--policy", choices=["llm", "scripted"], default="llm")
    p.add_argument("--scripted-ops", default=None,
                   help="JSON file: list of actions [{thought, ops:[...]}] for --policy scripted")
    p.add_argument("--frame-stride", type=int, default=25)
    from agent.evaluate import add_group_by_arg
    add_group_by_arg(p)
    p.add_argument("--max-iters", type=int, default=12)
    p.add_argument("--plateau-k", type=int, default=4)
    p.add_argument("--show-atom-bonds", action="store_true",
                   help="add the monomer's heavy-atom bonds (inferred from the AA "
                        "trajectory) to every observation; recommended for local models")
    p.add_argument("--restarts", type=int, default=1,
                   help="run the loop N times (fresh policy each) and keep the best "
                        "— best-of-N to beat LLM sampling variance")
    p.add_argument("--work-root", default=None)
    p.add_argument("--out", default=None, help="trajectory JSON output path")
    # --temperature: raise (e.g. 0.6) with --restarts for best-of-N diversity
    add_llm_args(p, model="anthropic/claude-sonnet-4.6", temperature=0.0)
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    from agent.evaluate import evaluate_state

    args = _parse_args(argv)
    state = _repair.load_state(args.mapping, args.itp)
    mol = state.mapping.get("molecule", "MOL")
    work_root = Path(args.work_root or f"derived/{mol}/loop")
    ref = _repair.load_ref_positions(args.cg_struct) if args.cg_struct else None

    def evaluate_fn(st):
        return evaluate_state(
            st, aa_top=args.aa_top, aa_traj=args.aa_traj, work_root=work_root,
            molecule=mol, frame_stride=args.frame_stride, group_by=args.group_by,
        )

    def make_policy() -> Policy:
        if args.policy == "scripted":
            raw = json.loads(Path(args.scripted_ops).read_text())
            return ScriptedPolicy([Action(**a) for a in raw])
        return llm_policy_from_args(args)

    def on_restart(k: int, r: LoopResult) -> None:
        print(f"  restart {k}/{args.restarts}: {r.initial_objective:.4f} -> "
              f"{r.best_objective:.4f} ({r.stop_reason}, {r.n_iterations} steps)")

    atom_bonds = (infer_atom_bonds(state, args.aa_top, args.aa_traj)
                  if args.show_atom_bonds else None)
    if atom_bonds:
        print("  " + atom_bonds)
    best_state, result = run_loop_restarts(
        state, make_policy, evaluate_fn, restarts=args.restarts,
        on_restart=on_restart if args.restarts > 1 else None,
        ref_positions=ref, max_iters=args.max_iters, plateau_k=args.plateau_k,
        atom_bonds=atom_bonds,
    )

    print(f"loop finished ({result.stop_reason}) after {result.n_iterations} step(s)")
    print(f"  objective {result.initial_objective:.4f} -> {result.best_objective:.4f} "
          f"(Δ {result.best_objective - result.initial_objective:+.4f})")
    out_dir = work_root
    _repair.write_mapping(best_state, out_dir / f"{mol}_loop_best_mapping.json")
    _repair.write_itp(best_state, out_dir / f"{mol}_loop_best.itp", mol_name=mol)
    traj_path = Path(args.out) if args.out else out_dir / "trajectory.json"
    write_trajectory(result, traj_path)
    print(f"  best mapping: {out_dir / f'{mol}_loop_best_mapping.json'}")
    print(f"  trajectory  : {traj_path}")


if __name__ == "__main__":
    main()
