"""Validation harness — does the Gaussianity objective track mapping quality?

Two sim-free experiments against a good reference mapping (the paper's core
validation, using Martini library / accepted mappings as a relative ground truth):

  - **rank**: perturb the good mapping in chemically-wrong ways of increasing
    severity and show the objective monotonically worsens → the objective ORDERS
    mappings the way a chemist would (a valid quality signal, no simulation).
  - **recover** (see ``recover`` below): degrade the good mapping, run the agent
    loop, and show it climbs back toward the good objective.

Everything reuses what we already built — ``repair.py`` verbs (via
``agent.loop.apply_ops``) to perturb, and ``agent.evaluate`` to score — so this is
an experiment harness, not new core machinery. Perturbations keep the **bead count
fixed** (reassignments only) so the mean-``(1-R^2)`` objective stays directly
comparable across the ladder.

CLI::

  python -m agent.validate rank \\
    --mapping reference/PSBMA_20mer/PSBMA20_mapping.json \\
    --itp     reference/PSBMA_20mer/PSBMA20.itp \\
    --aa-top  reference/PSBMA_20mer/PSBMA_20mer_no_water.gro \\
    --aa-traj reference/PSBMA_20mer/PSBMA_20mer_no_water_skip10.xtc \\
    --cg-struct reference/PSBMA_20mer/PSBMA_20mer_no_water.gro \\
    --frame-stride 25
"""

from __future__ import annotations

import argparse
import json
import random
from dataclasses import dataclass, field
from pathlib import Path

from agent import loop as _loop
from agent import repair as _repair


# ---------- perturbations (chemically-wrong, fixed bead count) ----------

# Named PSBMA perturbations: each splits a functional group across a bonded bead
# boundary or mis-assigns a backbone atom — all things a good objective should
# penalise. Roles are within one monomer (tiled across all 20).
NAMED_PERTURBATIONS_PSBMA: dict[str, list[dict]] = {
    "split_sulfonate":  [{"op": "reassign", "atom_names": ["O3"], "from_role": 6, "to_role": 5}],
    "split_ammonium":   [{"op": "reassign", "atom_names": ["C7"], "from_role": 4, "to_role": 5}],
    "split_ester_OCH2": [{"op": "reassign", "atom_names": ["C5"], "from_role": 3, "to_role": 2}],
    "mislabel_backbone":[{"op": "reassign", "atom_names": ["C2"], "from_role": 1, "to_role": 2}],
}


# PMMA (2 beads: 1 VNL backbone C1,C2,C5 · 2 EST ester C3,O1,O2,C4) and PS (4 beads:
# 1-3 ring pairs C3,C4 · C5,C6 · C7,C8, 4 backbone C1,C2). With 2-heavy-atom beads a
# single move leaves a 1-atom bead, so the PS damages are two-atom swaps that keep
# every bead at 2 but break which atoms belong together.
NAMED_PERTURBATIONS_PMMA: dict[str, list[dict]] = {
    "carbonyl_to_backbone": [{"op": "reassign", "atom_names": ["C3"], "from_role": 2, "to_role": 1}],
    "ester_O_to_backbone":  [{"op": "reassign", "atom_names": ["O2"], "from_role": 2, "to_role": 1}],
    "methyl_to_ester":      [{"op": "reassign", "atom_names": ["C5"], "from_role": 1, "to_role": 2}],
}
NAMED_PERTURBATIONS_PS: dict[str, list[dict]] = {
    "swap_ipso_backbone":   [{"op": "reassign", "atom_names": ["C3"], "from_role": 1, "to_role": 4},
                             {"op": "reassign", "atom_names": ["C2"], "from_role": 4, "to_role": 1}],
    "swap_ortho_meta":      [{"op": "reassign", "atom_names": ["C4"], "from_role": 1, "to_role": 2},
                             {"op": "reassign", "atom_names": ["C5"], "from_role": 2, "to_role": 1}],
    "swap_para_ortho2":     [{"op": "reassign", "atom_names": ["C6"], "from_role": 2, "to_role": 3},
                             {"op": "reassign", "atom_names": ["C8"], "from_role": 3, "to_role": 2}],
}

# PEO (1 SN3r bead per -O-CH2-CH2- repeat): the only rule-valid alternatives shift the
# bead boundaries along the chain, so its damages are the two shifted registers
# (scripts/peo_register_check.py), reached with cross-monomer moves.
NAMED_PERTURBATIONS_PEO: dict[str, list[dict]] = {
    "shift_COC": [{"op": "reassign", "atom_names": ["C2"], "from_role": 1, "to_role": 1, "monomer_offset": 1}],
    "shift_CCO": [{"op": "reassign", "atom_names": ["O1"], "from_role": 1, "to_role": 1, "monomer_offset": -1}],
}


def named_perturbations_for(state: _repair.MappingState) -> dict[str, list[dict]] | None:
    """The named damages for this mapping's molecule (by its ``molecule`` name), or
    None (random scrambles only) for a molecule without a set."""
    molecule = str(state.mapping.get("molecule", "")).upper()
    for prefix, named in (("PSBMA", NAMED_PERTURBATIONS_PSBMA),
                          ("PMMA", NAMED_PERTURBATIONS_PMMA),
                          ("PEO", NAMED_PERTURBATIONS_PEO),
                          ("PS", NAMED_PERTURBATIONS_PS)):
        if molecule.startswith(prefix):
            return named
    return None


def _bonded_role_adjacency(state: _repair.MappingState, bpm: int) -> dict[int, set[int]]:
    adj: dict[int, set[int]] = {}
    for b in state.bonds:
        if b.i <= bpm and b.j <= bpm:
            adj.setdefault(b.i, set()).add(b.j)
            adj.setdefault(b.j, set()).add(b.i)
    return adj


def cross_monomer_links(state: _repair.MappingState, bpm: int) -> list[tuple[int, int, int]]:
    """Bonded role pairs between consecutive monomers, as ``(from_role, to_role,
    monomer_offset)`` in both directions (e.g. PEO's ``(1, 1, +1)`` and ``(1, 1, -1)``).
    Read off the bonds between monomer 1 and monomer 2."""
    out = set()
    for b in state.bonds:
        lo, hi = sorted((b.i, b.j))
        if lo <= bpm < hi <= 2 * bpm:
            out.add((lo, hi - bpm, 1))
            out.add((hi - bpm, lo, -1))
    return sorted(out)


def use_cross_monomer(state: _repair.MappingState, cross_monomer: bool | None) -> bool:
    """Default for the move enumerators: cross-monomer moves only when a monomer has
    a single bead (otherwise there would be no moves at all). Pass True/False to force."""
    if cross_monomer is not None:
        return cross_monomer
    return _loop._beads_per_monomer(state)[1] == 1


def move_label(op: dict) -> str:
    off = int(op.get("monomer_offset") or 0)
    return f"{op['atom_names'][0]} {op['from_role']}→{op['to_role']}" + (f"({off:+d})" if off else "")


def scramble(state: _repair.MappingState, n_moves: int, seed: int,
             ref_positions=None) -> _repair.MappingState:
    """Apply ``n_moves`` random valid role-based reassignments (tiled across all
    monomers). Each move picks a random heavy atom in a random role and sends it
    (with its hydrogens) to a random bonded-neighbour role; moves that would empty
    a bead of heavy atoms or break adjacency are retried. Deterministic per seed."""
    rng = random.Random(seed)
    _, bpm = _loop._beads_per_monomer(state)
    adj = _bonded_role_adjacency(state, bpm)
    cur = state
    moves = attempts = 0
    while moves < n_moves and attempts < 60 * max(1, n_moves):
        attempts += 1
        fr = rng.randint(1, bpm)
        nbrs = list(adj.get(fr, ()))
        if not nbrs:
            continue
        bead = cur.bead(fr)
        heavy = [nm for i, nm in zip(bead["atom_indices"], bead["atom_names"])
                 if i in cur.heavy_atoms]
        if len(heavy) <= 1:                       # don't strip a bead's last heavy atom
            continue
        op = {"op": "reassign", "atom_names": [rng.choice(heavy)],
              "from_role": fr, "to_role": rng.choice(nbrs)}
        try:
            cur = _loop.apply_ops(cur, [op], ref_positions=ref_positions)
            moves += 1
        except Exception:
            continue
    return cur


def _partition(state: _repair.MappingState) -> tuple:
    return tuple(tuple(sorted(b["atom_indices"])) for b in state.beads)


def swap_scramble(state: _repair.MappingState, n_swaps: int, seed: int,
                  ref_positions=None, rule_check=None) -> _repair.MappingState:
    """Apply ``n_swaps`` random role-based atom *swaps* that keep the mapping
    rule-valid (tiled across all monomers). Each swap exchanges one heavy atom of
    a role with one heavy atom of a bonded-neighbour role, so every bead keeps its
    heavy-atom count; a candidate is retried if the result fails ``rule_check``
    (default ``agent.loop.default_rule_check``: bead size, charge, functional
    groups) or equals the starting mapping. Deterministic per seed; may stop short
    of ``n_swaps`` when no valid swap is found within the attempt budget.

    Unlike ``scramble``, which moves single atoms and mostly yields one-atom or
    oversized beads that the objective rewards or penalises for the wrong reason,
    every damage here is a valid Martini mapping (RESULTS.md, R2 update).
    """
    check = rule_check or _loop.default_rule_check
    rng = random.Random(seed)
    _, bpm = _loop._beads_per_monomer(state)
    adj = _bonded_role_adjacency(state, bpm)
    pairs = sorted({tuple(sorted((a, b))) for a, nb in adj.items() for b in nb})
    start = _partition(state)
    cur = state
    done = attempts = 0
    while done < n_swaps and attempts < 200 * max(1, n_swaps) and pairs:
        attempts += 1
        a, b = rng.choice(pairs)

        def heavy(role):
            bead = cur.bead(role)
            return [nm for i, nm in zip(bead["atom_indices"], bead["atom_names"])
                    if i in cur.heavy_atoms]
        x, y = rng.choice(heavy(a)), rng.choice(heavy(b))
        ops = [{"op": "reassign", "atom_names": [x], "from_role": a, "to_role": b},
               {"op": "reassign", "atom_names": [y], "from_role": b, "to_role": a}]
        try:
            cand = _loop.apply_ops(cur, ops, ref_positions=ref_positions)
        except Exception:
            continue
        if check(cand) or _partition(cand) == start:
            continue
        cur, done = cand, done + 1
    return cur


def valid_neighbours(state: _repair.MappingState, max_moves: int = 2, *,
                     ref_positions=None, rule_check=None,
                     cross_monomer: bool | None = None) -> list[tuple[str, int, list[dict], _repair.MappingState]]:
    """Every distinct mapping reachable from ``state`` by 1..``max_moves`` tiled
    single-heavy-atom moves between bonded roles that passes ``rule_check`` (default:
    the loop's hard rules — size, charge, functional groups, connected beads).

    Intermediate mappings may break the rules (PSBMA's W2 passes through a 5-heavy
    bead); only the end point is checked. Returns ``(label, n_moves, ops, state)``
    with labels like ``"C6 4→3 + C9 5→4"``, in discovery order. This replaces random
    damage for rank: around a good mapping the valid, connected alternatives are few,
    and random swaps almost never produce one (RESULTS.md, R2 update).

    ``cross_monomer`` adds moves into the next/previous monomer's bead (labels like
    ``"C2 1→1(+1)"``); by default only for one-bead-per-monomer mappings
    (``use_cross_monomer``).
    """
    check = rule_check or _loop.default_rule_check
    n_mon, bpm = _loop._beads_per_monomer(state)
    adj = _bonded_role_adjacency(state, bpm)
    links = cross_monomer_links(state, bpm) if use_cross_monomer(state, cross_monomer) else []
    mid = (n_mon // 2) * bpm            # read atom names from a mid-chain monomer (no end caps)

    def moves(st):
        for r in range(1, bpm + 1):
            bead = st.bead(mid + r)
            for i, nm in zip(bead["atom_indices"], bead["atom_names"]):
                if i not in st.heavy_atoms:
                    continue
                for t in sorted(adj.get(r, ())):
                    yield {"op": "reassign", "atom_names": [nm], "from_role": r, "to_role": t}
                for fr, t, off in links:
                    if fr == r:
                        yield {"op": "reassign", "atom_names": [nm], "from_role": r, "to_role": t,
                               "monomer_offset": off}

    seen = {_partition(state)}
    frontier: list[tuple[_repair.MappingState, list[dict]]] = [(state, [])]
    out = []
    for _depth in range(max_moves):
        nxt = []
        for st, done_ops in frontier:
            for op in moves(st):
                try:
                    cand = _loop.apply_ops(st, [op], ref_positions=ref_positions)
                except Exception:
                    continue
                key = _partition(cand)
                if key in seen:
                    continue
                seen.add(key)
                ops = done_ops + [op]
                nxt.append((cand, ops))
                if not check(cand):
                    label = " + ".join(move_label(o) for o in ops)
                    out.append((label, len(ops), ops, cand))
        frontier = nxt
    return out


# ---------- rank experiment ----------

SCRAMBLE_MODES = ("enumerate", "swap", "reassign")


@dataclass
class RankRow:
    label: str
    severity: int | None      # None for named perturbations; move-count for scrambles
    objective: float
    delta: float              # objective - baseline
    valid: bool | None = None  # passes the loop's hard rules (None: not checked)


@dataclass
class RankResult:
    baseline: float
    rows: list[RankRow] = field(default_factory=list)


def run_rank(
    state: _repair.MappingState,
    evaluate_fn,
    *,
    ref_positions=None,
    severities: tuple[int, ...] = (1, 2, 4, 8),
    seeds: tuple[int, ...] = tuple(range(8)),
    named: dict[str, list[dict]] | None = NAMED_PERTURBATIONS_PSBMA,
    scramble_mode: str = "reassign",
    rule_check=None,
    max_moves: int = 2,
) -> RankResult:
    """Score the baseline, each named perturbation, and a random-scramble ladder.

    ``scramble_mode="enumerate"`` scores every rule-valid neighbour within
    ``max_moves`` atom moves (``valid_neighbours``; ``severity`` = number of moves,
    ``severities``/``seeds`` unused); ``"swap"`` builds the ladder from rule-valid
    atom swaps (``swap_scramble``); ``"reassign"`` (the original, used for R2) from
    single-atom moves (``scramble``). Every row records whether it passes ``rule_check``
    (default: the loop's hard rules), so invalid damages can be set apart.
    """
    if scramble_mode not in SCRAMBLE_MODES:
        raise ValueError(f"scramble_mode must be one of {SCRAMBLE_MODES}, got {scramble_mode!r}")
    check = rule_check or _loop.default_rule_check
    base = float(evaluate_fn(state).objective)
    rows: list[RankRow] = []
    for label, ops in (named or {}).items():
        s = _loop.apply_ops(state, ops, ref_positions=ref_positions)
        obj = float(evaluate_fn(s).objective)
        rows.append(RankRow(label, None, obj, obj - base, not check(s)))
    if scramble_mode == "enumerate":
        for label, n, _ops, s in valid_neighbours(state, max_moves, ref_positions=ref_positions,
                                                  rule_check=check):
            obj = float(evaluate_fn(s).objective)
            rows.append(RankRow(label, n, obj, obj - base, True))
        return RankResult(baseline=base, rows=rows)
    word = "swap" if scramble_mode == "swap" else "scramble"
    for sev in severities:
        for seed in seeds:
            s = (swap_scramble(state, sev, seed, ref_positions=ref_positions, rule_check=check)
                 if scramble_mode == "swap" else scramble(state, sev, seed, ref_positions=ref_positions))
            obj = float(evaluate_fn(s).objective)
            rows.append(RankRow(f"{word}×{sev}", sev, obj, obj - base, not check(s)))
    return RankResult(baseline=base, rows=rows)


def plot_rank(result: RankResult, out_path: str | Path,
              severities: tuple[int, ...] = (1, 2, 4, 8)) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.6))

    # left: scramble ladder (objective vs # random moves), mean +/- range, valid rows only
    swaps = any(r.label.startswith("swap") for r in result.rows)
    enum = any(r.severity is not None and not r.label.startswith(("swap", "scramble"))
               for r in result.rows)
    xs, means, los, his = [], [], [], []
    for sev in severities:
        objs = [r.objective for r in result.rows if r.severity == sev and r.valid is not False]
        if not objs:
            continue
        xs.append(sev)
        means.append(sum(objs) / len(objs)); los.append(min(objs)); his.append(max(objs))
    ax1.axhline(result.baseline, color="tab:green", ls="--", lw=1.4,
                label=f"good mapping = {result.baseline:.4f}")
    if xs:
        ax1.fill_between(xs, los, his, color="tab:red", alpha=0.15)
        what = ("all rule-valid neighbours" if enum else
                f"random {'swaps' if swaps else 'scramble'}, rule-valid")
        ax1.plot(xs, means, "o-", color="tab:red", label=f"{what} (mean, range)")
    ax1.set_xlabel("atom moves from the good mapping" if enum else
                   f"perturbation severity (# random atom {'swaps' if swaps else 'moves'})")
    ax1.set_ylabel("Gaussianity error  (mean 1 − R²)")
    ax1.set_title("Objective degrades with scrambling")
    ax1.legend(fontsize=8, frameon=False)

    # right: named chemically-wrong perturbations vs baseline
    named = [r for r in result.rows if r.severity is None]
    labels = ["good\nmapping"] + [r.label + ("\n(breaks rules)" if r.valid is False else "")
                                   for r in named]
    vals = [result.baseline] + [r.objective for r in named]
    colors = ["tab:green"] + ["0.65" if r.valid is False else "tab:red" for r in named]
    ax2.bar(range(len(vals)), vals, color=colors, alpha=0.8)
    ax2.axhline(result.baseline, color="tab:green", ls="--", lw=1.0)
    ax2.set_xticks(range(len(vals)))
    ax2.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
    ax2.set_ylabel("Gaussianity error  (mean 1 − R²)")
    ax2.set_title("Chemically-wrong edits score worse")

    fig.suptitle("Rank validation — the objective orders mappings by quality", fontsize=12)
    plt.tight_layout(rect=(0, 0, 1, 0.96))
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    return out_path


# ---------- recover experiment ----------


def _atom_roles(state: _repair.MappingState) -> dict[int, int]:
    """Map each AA atom index to its bead's role (1-based position within a monomer)."""
    _, bpm = _loop._beads_per_monomer(state)
    roles: dict[int, int] = {}
    for b in state.beads:
        role = ((b["bead_id"] - 1) % bpm) + 1
        for a in b["atom_indices"]:
            roles[a] = role
    return roles


def _grouping_match(good_roles: dict[int, int], other_roles: dict[int, int]) -> float:
    """Fraction of atoms assigned to the same role as in the good mapping (1 = identical grouping)."""
    if not good_roles:
        return float("nan")
    same = sum(1 for a, r in good_roles.items() if other_roles.get(a) == r)
    return same / len(good_roles)


@dataclass
class RecoverRow:
    label: str
    good: float
    degraded: float
    recovered: float
    recovery_fraction: float   # (degraded - recovered) / (degraded - good); 1 = back to good
    grouping_match: float      # fraction of atoms back in their good-mapping role
    exact: bool | None = None  # recovered partition identical to the good one (role match
                               # is blind to boundary shifts: with one bead per monomer
                               # every atom is always in role 1)


def run_recover(
    state: _repair.MappingState,
    make_policy,
    evaluate_fn,
    *,
    ref_positions=None,
    perturbations: dict[str, list[dict]] | None = NAMED_PERTURBATIONS_PSBMA,
    restarts: int = 2,
    max_iters: int = 8,
    plateau_k: int = 4,
    on_step=None,
    atom_bonds: str | None = None,
) -> list[RecoverRow]:
    """For each perturbation: degrade the good mapping, run the loop, and measure how
    far it climbs back (objective recovery + how much of the original grouping it
    reconstructs)."""
    good = float(evaluate_fn(state).objective)
    good_roles = _atom_roles(state)
    rows: list[RecoverRow] = []
    for name, ops in (perturbations or {}).items():
        degraded = _loop.apply_ops(state, ops, ref_positions=ref_positions)
        deg = float(evaluate_fn(degraded).objective)
        best, result = _loop.run_loop_restarts(
            degraded, make_policy, evaluate_fn, restarts=restarts,
            ref_positions=ref_positions, max_iters=max_iters, plateau_k=plateau_k,
            atom_bonds=atom_bonds,
        )
        rec = float(result.best_objective)
        frac = (deg - rec) / (deg - good) if deg > good else float("nan")
        row = RecoverRow(name, good, deg, rec, frac, _grouping_match(good_roles, _atom_roles(best)),
                         _partition(best) == _partition(state))
        rows.append(row)
        if on_step:
            on_step(row)
    return rows


def plot_recover(rows: list[RecoverRow], good: float, out_path: str | Path) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(1.6 * len(rows) + 3, 4.8))
    x = range(len(rows))
    ax.axhline(good, color="tab:green", ls="--", lw=1.4, label=f"good mapping = {good:.4f}")
    ax.bar([i - 0.2 for i in x], [r.degraded for r in rows], width=0.38,
           color="tab:red", alpha=0.8, label="degraded")
    ax.bar([i + 0.2 for i in x], [r.recovered for r in rows], width=0.38,
           color="tab:blue", alpha=0.8, label="recovered by loop")
    for i, r in enumerate(rows):
        ax.annotate(f"{100*r.recovery_fraction:.0f}%\nrecovered\n(grp {100*r.grouping_match:.0f}%)",
                    (i, r.recovered), textcoords="offset points", xytext=(0, 6),
                    ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(list(x))
    ax.set_xticklabels([r.label for r in rows], rotation=25, ha="right", fontsize=8)
    ax.set_ylabel("Gaussianity error  (mean 1 − R²)")
    ax.set_title("Recover validation — the agent climbs damaged mappings back toward good")
    ax.legend(fontsize=8, frameon=False)
    plt.tight_layout()
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    return out_path


# ---------- CLI ----------


def _add_common(p: argparse.ArgumentParser) -> None:
    p.add_argument("--mapping", required=True)
    p.add_argument("--itp", required=True)
    p.add_argument("--aa-top", required=True)
    p.add_argument("--aa-traj", required=True, nargs="+")
    p.add_argument("--cg-struct", default=None, help="AA .gro for hydrogen auto-carry")
    p.add_argument("--frame-stride", type=int, default=25)
    from agent.evaluate import add_group_by_arg
    add_group_by_arg(p)
    p.add_argument("--work-root", default=None)
    p.add_argument("--out-dir", default=None)


def _evaluate_fn(args, state):
    from agent.evaluate import evaluate_state
    mol = state.mapping.get("molecule", "MOL")
    work_root = Path(args.work_root or f"derived/{mol}/validate")
    def fn(s):
        return evaluate_state(s, aa_top=args.aa_top, aa_traj=args.aa_traj,
                              work_root=work_root, molecule=mol,
                              frame_stride=args.frame_stride, group_by=args.group_by)
    return fn, mol


def _cmd_rank(args) -> None:
    state = _repair.load_state(args.mapping, args.itp)
    ref = _repair.load_ref_positions(args.cg_struct) if args.cg_struct else None
    evaluate_fn, mol = _evaluate_fn(args, state)
    result = run_rank(state, evaluate_fn, ref_positions=ref, named=named_perturbations_for(state),
                      scramble_mode=args.scramble, max_moves=args.max_moves)

    out_dir = Path(args.out_dir or f"derived/{mol}")
    print(f"rank validation for {mol}  (baseline objective = {result.baseline:.4f}, "
          f"scramble={args.scramble})\n")
    print(f"  {'perturbation':<20} {'objective':>10} {'Δ vs good':>10}  rules")
    for r in sorted(result.rows, key=lambda r: r.objective):
        print(f"  {r.label:<20} {r.objective:>10.4f} {r.delta:>+10.4f}  "
              f"{'ok' if r.valid else 'BROKEN'}")
    valid = [r for r in result.rows if r.valid]
    worse = sum(1 for r in valid if r.delta > 0)
    print(f"\n  {worse}/{len(valid)} rule-valid perturbations scored WORSE than the good mapping"
          f" ({len(result.rows) - len(valid)} more break the Martini rules)")

    from dataclasses import asdict
    (out_dir).mkdir(parents=True, exist_ok=True)
    (out_dir / "rank_report.json").write_text(json.dumps(asdict(result), indent=2))
    plot = plot_rank(result, out_dir / "rank_validation.pdf")
    print(f"  report: {out_dir / 'rank_report.json'}")
    print(f"  plot  : {plot}")


def _add_llm_args(p: argparse.ArgumentParser) -> None:
    from agent.loop import add_llm_args
    add_llm_args(p, model="anthropic/claude-opus-4.8", temperature=0.6)
    p.add_argument("--restarts", type=int, default=2)
    p.add_argument("--max-iters", type=int, default=8)
    p.add_argument("--plateau-k", type=int, default=4)
    p.add_argument("--show-atom-bonds", action="store_true",
                   help="add the monomer's heavy-atom bonds to every observation")


def _cmd_recover(args) -> None:
    from agent.loop import llm_policy_from_args, llm_settings
    state = _repair.load_state(args.mapping, args.itp)
    ref = _repair.load_ref_positions(args.cg_struct) if args.cg_struct else None
    evaluate_fn, mol = _evaluate_fn(args, state)

    def make_policy():
        return llm_policy_from_args(args)

    print(f"recover validation for {mol}  (model={llm_settings(args)['model']}, "
          f"restarts={args.restarts})\n")

    def on_step(r: RecoverRow) -> None:
        print(f"  {r.label:<20} degraded {r.degraded:.4f} -> recovered {r.recovered:.4f}  "
              f"({100*r.recovery_fraction:.0f}% of the gap closed, grouping {100*r.grouping_match:.0f}%, "
              f"{'identical to' if r.exact else 'differs from'} the good mapping)")

    atom_bonds = (_loop.infer_atom_bonds(state, args.aa_top, args.aa_traj)
                  if args.show_atom_bonds else None)
    rows = run_recover(state, make_policy, evaluate_fn, ref_positions=ref,
                       perturbations=named_perturbations_for(state), restarts=args.restarts, max_iters=args.max_iters,
                       plateau_k=args.plateau_k, on_step=on_step, atom_bonds=atom_bonds)
    good = rows[0].good if rows else float("nan")
    from dataclasses import asdict
    out_dir = Path(args.out_dir or f"derived/{mol}")
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "recover_report.json").write_text(
        json.dumps({"good": good, "rows": [asdict(r) for r in rows]}, indent=2))
    plot = plot_recover(rows, good, out_dir / "recover_validation.pdf")
    mean_frac = sum(r.recovery_fraction for r in rows) / len(rows) if rows else float("nan")
    print(f"\n  mean recovery: {100*mean_frac:.0f}% of the degradation gap closed")
    print(f"  report: {out_dir / 'recover_report.json'}")
    print(f"  plot  : {plot}")


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description="Validation harness for the mapping objective")
    sub = p.add_subparsers(dest="cmd", required=True)

    rank = sub.add_parser("rank", help="perturb a good mapping, show the objective degrades")
    _add_common(rank)
    rank.add_argument("--scramble", choices=list(SCRAMBLE_MODES), default="enumerate",
                      help="damages: enumerate (default; every rule-valid mapping within "
                           "--max-moves atom moves), swap (random rule-valid atom swaps) or "
                           "reassign (random single-atom moves, as in RESULTS R2)")
    rank.add_argument("--max-moves", type=int, default=2,
                      help="with --scramble enumerate: how many atom moves away to look")
    rank.set_defaults(func=_cmd_rank)

    recover = sub.add_parser("recover", help="degrade a good mapping, run the loop, show it climbs back")
    _add_common(recover)
    _add_llm_args(recover)
    recover.set_defaults(func=_cmd_recover)

    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
