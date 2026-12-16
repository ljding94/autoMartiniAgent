"""Martini 3 rule checker (#3).

Audits a mapping against Martini's hard rules and returns structured violations.
Two severities:

  - **error** — a mapping that cannot be a valid Martini model: a bead with > 4
    heavy atoms (bigger than a regular bead), a bead with 1 heavy atom (smaller
    than a tiny bead, Martini 3's smallest at 2:1), an empty bead, a charged
    bead that is not a Q-type, a functional group split across beads (when the
    molecule has a functional-group table, see ``functional_groups_for``), or a
    bead whose heavy atoms are not bonded into one fragment (when the mapping
    stores its heavy-atom bonds under ``HEAVY_BONDS_KEY``). These
    are the loop's *hard constraints* (``agent.loop.default_rule_check``).
  - **warn** — fixable by re-labelling, not by moving atoms: a bead whose heavy
    count does not match its size-class prefix (T=2 / S=3 / regular=4), a Q-type
    bead with no charge, an implausible total bead count, or a non-standard
    (agent-merged) composite type. ``relabel_to_fit`` re-types beads to match
    their heavy count — objective-neutral, since the bead type is only a label.

Bead type → size class from the Martini 3 prefix: a leading ``T`` = Tiny (2 heavy),
``S`` = Small (3), otherwise Regular (4). No regular Martini class starts with S or
T, so the prefix is unambiguous.

Functional-group integrity is enforced from a per-molecule table of AA atom names
(``FUNCTIONAL_GROUPS_PSBMA``, ``FUNCTIONAL_GROUPS_PMMA``; ``functional_groups_for``
picks one by the mapping's ``molecule``). Molecules without a table get no functional-group check: generic
detection (RDKit SMARTS on the AA structure) is still a TODO. The sizing, charge
and count checks are structural and need only the mapping.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

from agent import repair as _repair

_EXPECTED_HEAVY = {"T": 2, "S": 3, "R": 4}
MIN_HEAVY_PER_BEAD = 2   # Martini 3's smallest (tiny) bead maps 2 heavy atoms

# Mapping-JSON key holding the AA heavy-atom bonds as 1-based index pairs, written
# by scripts/add_heavy_atom_bonds.py (inferred from the trajectory). Present → every
# bead must be one connected fragment; absent → connectivity is not checked.
HEAVY_BONDS_KEY = "heavy_atom_bonds"

# Functional groups that must NOT be split across beads, by AA atom NAME (checked
# per monomer). For PSBMA the unambiguous cases are the two charged groups — the
# sulfonate (S + its three O) and the ammonium core (N⁺ + its two methyls). The
# ester is deliberately *excluded*: the accepted auto-martini mapping already
# splits the carbonyl (role 2) from the ester O (role 3), so it is not a
# must-not-split group here. (Generic detection would use RDKit SMARTS.)
FUNCTIONAL_GROUPS_PSBMA: dict[str, set[str]] = {
    "sulfonate": {"S", "O3", "O4", "O5"},
    "ammonium": {"N", "C7", "C8"},
}

# PMMA (CHARMM-GUI names): the ester C(=O)O — carbonyl C3, carbonyl O1, ester O2 —
# sits whole in Polyply's EST bead. PS has none: its ring is split into three
# beads by design.
FUNCTIONAL_GROUPS_PMMA: dict[str, set[str]] = {
    "ester": {"C3", "O1", "O2"},
}

# PVP (CHARMM-GUI names): the lactam amide N1-C3(=O1) stays in one bead; the ring
# CH2s may go either way.
FUNCTIONAL_GROUPS_PVP: dict[str, set[str]] = {
    "amide": {"N1", "C3", "O1"},
}


def size_class(bead_type: str) -> str:
    """'T' (tiny), 'S' (small) or 'R' (regular) from the Martini bead-type prefix."""
    if bead_type and bead_type[0] == "T":
        return "T"
    if bead_type and bead_type[0] == "S":
        return "S"
    return "R"


def expected_heavy(bead_type: str) -> int:
    return _EXPECTED_HEAVY[size_class(bead_type)]


@dataclass(frozen=True)
class Violation:
    kind: str          # sizing | oversize | undersize | empty | charge_type | bead_count | composite_type
    severity: str      # "error" | "warn"
    message: str
    bead_id: int | None = None


def functional_groups_for(state: _repair.MappingState) -> dict[str, set[str]] | None:
    """The must-not-split functional groups for this mapping's molecule, or None.

    Picked by the mapping's ``molecule`` name: PSBMA, PMMA and PVP have curated tables;
    any other molecule gets None (no functional-group check) until generic SMARTS
    detection exists.
    """
    molecule = str(state.mapping.get("molecule", "")).upper()
    if molecule.startswith("PSBMA"):
        return FUNCTIONAL_GROUPS_PSBMA
    if molecule.startswith("PMMA"):
        return FUNCTIONAL_GROUPS_PMMA
    if molecule.startswith("PVP"):
        return FUNCTIONAL_GROUPS_PVP
    return None


def fg_violations(
    state: _repair.MappingState,
    functional_groups: dict[str, set[str]] | None,
) -> list[Violation]:
    """One error per functional group whose atoms land in >1 bead (per monomer).

    A split functional group (e.g. a sulfonate whose S and O's end up in different
    beads) is chemically invalid even if it lowers the Gaussianity objective — this
    is what stops a blind optimizer from gaming the objective.
    """
    if not functional_groups:
        return []
    atom_bead = {a: b["bead_id"] for b in state.beads for a in b["atom_indices"]}
    atom_monomer = {a: b.get("aa_residue") for b in state.beads for a in b["atom_indices"]}
    by_mono: dict[object, list[int]] = defaultdict(list)
    for a, m in atom_monomer.items():
        by_mono[m].append(a)
    out: list[Violation] = []
    for m, atoms in by_mono.items():
        for fgname, fgnames in functional_groups.items():
            beads = {atom_bead[a] for a in atoms if state.atom_name[a] in fgnames}
            if len(beads) > 1:
                out.append(Violation("fg_split", "error",
                                     f"{fgname} of monomer {m} split across beads {sorted(beads)}"))
    return out


def connectivity_violations(state: _repair.MappingState) -> list[Violation]:
    """One error per bead whose heavy atoms do not form one bonded fragment, using
    the AA heavy-atom bonds stored in the mapping (``HEAVY_BONDS_KEY``); none if the
    mapping stores no bonds.

    A Martini bead stands for a chemically connected group. Without this rule the
    objective rewards beads of unbonded atoms: in rank, swaps that put PSBMA's C1,
    C3 and ester O2 in one bead scored below the W2 repair (RESULTS.md, R2 update).
    """
    pairs = state.mapping.get(HEAVY_BONDS_KEY)
    if not pairs:
        return []
    adj: dict[int, set[int]] = defaultdict(set)
    for a, b in pairs:
        adj[a].add(b)
        adj[b].add(a)
    out: list[Violation] = []
    for b in state.beads:
        heavy = {a for a in b["atom_indices"] if a in state.heavy_atoms}
        if len(heavy) < 2:
            continue
        start = next(iter(heavy))
        seen, stack = {start}, [start]
        while stack:
            for y in adj[stack.pop()]:
                if y in heavy and y not in seen:
                    seen.add(y)
                    stack.append(y)
        if seen != heavy:
            names = sorted(state.atom_name[a] for a in heavy)
            out.append(Violation("disconnected", "error",
                                 f"bead {b['bead_id']} ({b['bead_type']}) atoms {', '.join(names)} "
                                 f"are not bonded into one fragment", b["bead_id"]))
    return out


def check_rules(
    state: _repair.MappingState,
    functional_groups: dict[str, set[str]] | None = None,
    *,
    connectivity: bool = True,
) -> list[Violation]:
    """All Martini-rule violations in ``state`` (errors first, then warnings).

    Pass ``functional_groups`` (name → AA atom-name set, per monomer) to also
    enforce functional-group integrity. Bead connectivity is checked when the
    mapping stores its heavy-atom bonds, unless ``connectivity=False``.
    """
    v: list[Violation] = list(fg_violations(state, functional_groups))
    if connectivity:
        v += connectivity_violations(state)
    total_heavy = 0
    for b in state.beads:
        bid, btype, n = b["bead_id"], b["bead_type"], b["heavy_atom_count"]
        charge = float(b.get("charge", 0) or 0)
        total_heavy += n

        if n == 0:
            v.append(Violation("empty", "error", f"bead {bid} has no heavy atoms", bid))
        elif n > 4:
            v.append(Violation("oversize", "error",
                               f"bead {bid} ({btype}) has {n} heavy atoms (> 4, larger than a regular bead)", bid))
        elif n < MIN_HEAVY_PER_BEAD:
            # Without this floor the Gaussianity objective rewards over-splitting:
            # shorter, stiffer bonds between 1-atom beads look more Gaussian. In the
            # 2026-12-14 model comparison, OpenAI and Gemini policies drove PSBMA from
            # 0.0370 to 0.0210 by splitting off single-carbon beads (RESULTS.md R5).
            v.append(Violation("undersize", "error",
                               f"bead {bid} ({btype}) has {n} heavy atom (< {MIN_HEAVY_PER_BEAD}, "
                               f"smaller than a Martini tiny bead)", bid))

        if "/" in btype:
            v.append(Violation("composite_type", "warn",
                               f"bead {bid} has a non-standard merged type {btype!r}; relabel to a Martini type", bid))
        elif MIN_HEAVY_PER_BEAD <= n <= 4:
            exp = expected_heavy(btype)
            if n != exp:
                v.append(Violation("sizing", "warn",
                                   f"bead {bid} ({btype}, {size_class(btype)}-class) has {n} heavy atoms, "
                                   f"expected {exp}; relabel size class", bid))

        is_q = "Q" in btype.upper()
        if charge != 0 and not is_q:
            v.append(Violation("charge_type", "error",
                               f"bead {bid} ({btype}) carries charge {charge:g} but is not a Q-type", bid))
        elif charge == 0 and is_q:
            v.append(Violation("charge_type", "warn",
                               f"bead {bid} ({btype}) is a Q-type but has no charge", bid))

    n_beads = state.n_beads
    plausible = total_heavy / 4.0
    if plausible > 0 and not (0.75 * plausible <= n_beads <= 1.25 * plausible):
        v.append(Violation("bead_count", "warn",
                           f"{n_beads} beads for {total_heavy} heavy atoms "
                           f"(~{plausible:.0f} expected at 4/bead; outside ±25%)"))

    v.sort(key=lambda x: 0 if x.severity == "error" else 1)
    return v


def hard_violations(
    state: _repair.MappingState,
    functional_groups: dict[str, set[str]] | None = None,
    *,
    connectivity: bool = True,
) -> list[str]:
    """Error-severity messages only — the loop's hard constraint (rejects edits that
    make an unphysical mapping, while leaving relabel-fixable sizing to the agent).
    Pass ``functional_groups`` to also forbid splitting them."""
    return [x.message for x in check_rules(state, functional_groups, connectivity=connectivity)
            if x.severity == "error"]


def relabel_to_fit(state: _repair.MappingState) -> _repair.MappingState:
    """Re-type each bead's size-class prefix to match its heavy-atom count (T=2 /
    S=3 / regular=4). Objective-neutral: the bead type is only a label, so this
    fixes size-class + composite-type warnings without touching any distribution.
    """
    new = _repair._clone(state)
    for b in new.beads:
        n = b["heavy_atom_count"]
        if n < MIN_HEAVY_PER_BEAD or n > 4:
            continue                       # can't be a valid size; leave for an error
        btype = b["bead_type"]
        base = btype.split("/")[0]         # collapse composite types onto their first class
        base = base[1:] if base[:1] in ("T", "S") else base
        prefix = {2: "T", 3: "S", 4: ""}[n]
        b["bead_type"] = prefix + base
    return new


def format_report(state: _repair.MappingState) -> str:
    vs = check_rules(state)
    errs = [x for x in vs if x.severity == "error"]
    warns = [x for x in vs if x.severity == "warn"]
    lines = [f"Martini rule check: {len(errs)} error(s), {len(warns)} warning(s)"]
    for x in vs:
        lines.append(f"  [{x.severity}] {x.kind}: {x.message}")
    if not vs:
        lines.append("  (clean)")
    return "\n".join(lines)
