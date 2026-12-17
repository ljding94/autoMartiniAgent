# autoMartiniAgent — Project Outline

> 📊 **Human-friendly view**: open [`PROGRESS.html`](PROGRESS.html) in a browser. It is generated from this file — after editing here, run `python scripts/build_progress_html.py` to refresh it.

**Goal**: an agent-runnable workflow that takes AA simulation data + chemical structure (SMILES / mol / pdb) and produces a validated Martini 3 mapping — atom-index → bead, bead type, bead size — plus a score report and provenance log. The mapping is the deliverable. We do not run CG simulations. Validation is in-the-loop: project the AA trajectory through the proposed mapping and score bead-bead distance and angle distributions.

Collaborators (ORNL): Lijie Ding (driver, dingl1@ornl.gov), Seonghan Kim (kimsn@ornl.gov), Chris Walker (walkercc@ornl.gov), Jan Michael Carrillo (carrillojy@ornl.gov).

---

## Scope & framing (locked 2026-07-21)

**One-line pitch**: an automated, **simulation-free** agent that reads *existing* AA polymer trajectories and produces + repairs Martini 3 mappings, using AA-projected bonded-distribution **Gaussianity** (R²) as the objective and Martini rules as constraints.

- **Simulation-free — hard boundary + selling point.** The method consumes AA trajectories that already exist; it never runs AA *or* CG simulations. (This supersedes the earlier `scripts/aa_prep/` self-generation idea — extra AA data comes from collaborators.)
- **Polymer-focused.** The headline is polymers; more AA polymer data is incoming. The small-molecule route (#2 backends) is deprioritized, not deleted.
- **Charged polymers are in scope as repair targets.** Cold-start tools mis-handle them (a #2 limitation), but the #3/#4 projection→Gaussianity→repair loop is charge-agnostic (it works on AA-projected distributions), so charged polymers become the tool-failure story the loop fixes.
- **Objective validation — also sim-free.** Validate "high Gaussianity = good mapping" against Martini-3 **library mappings** as ground truth: (a) **recover** the accepted mapping from a degraded/tool guess, (b) **rank** (accepted scores high R², perturbed groupings lower), (c) **repair** the charged failures. Martini rule constraints close the "Gaussian-but-degenerately-over-coarsened" sufficiency gap.
- **Benchmark for the paper**: the 8-polymer test set (`docs/TEST_SET.md`, Seonghan) on a graded 2×2×2 stress ladder — validation cases PEO/PMMA/PS have Martini-3 references (PS's is *provisional* → catch-the-error), novel cases PP/PLA/PVP + the two zwitterions PSBMA/PNOMA test de-novo mapping. N=20, single chain, 8 nm water, 200 ns.

## The four ingredients

The project closes a loop: **stage → propose → evaluate → repair → re-evaluate**. Each ingredient must exist for the loop to close.

### 1. Stage — atomistic reference data

The substrate the agent reasons over.

**Need**: AA trajectory + topology + chemical structure for each test molecule. Trajectory must be long enough that bead-bead distance and angle distributions are converged.

**Have**:
- **AA PEO-20 (delivered by Seonghan 2026-05-15, inspected 2026-05-19)** at `reference/gromacs/`:
  - 20 ETHOX residues, 142 atoms total; **asymmetric end groups** — residue 1 is hydroxyl terminus (`OG311+HGP1`, 8 atoms), residue 20 is ethyl-ether terminus (`CG331+3×HGA3`, 8 atoms). Net chain is **HO-CH₂-CH₂-O-(CH₂-CH₂-O)₁₈-CH₂-CH₃** (i.e. HO-(CH₂CH₂O)₁₉-CH₂-CH₃; *not* `-CH₂-CH₂-CH₃` — only one methylene between the last ether O and the methyl C).
  - **CHARMM36 General** force field (via CHARMM-GUI converter), **TIP3P** water (4022 molecules), no ions.
  - Production: `step5_200.xtc` / `step5_200_center.xtc` — 200 ns, 2 fs timestep, PME, Force-switch vdW (1.0/1.2 nm), NPT 300 K / 1 bar, h-bond LINCS.
  - Reference structure: `step4.0_minimization.gro` or `equil.tpr`.
- **AA 20-mer charged-polymer archive on Kronos (Chris, available not yet pulled)**: PMETAC, PMPC, PSBMA, PNOMA, P2VPPS — all 300+ ns, 8 atactic sequences averaged. *All out of current v1 scope (charged)* — could broaden scope to include them.
- Seonghan's pipeline (`reference/email_chain.md`) is **CG-only** — never to be confused with AA.
- CG references: `tests/fixtures/octanol/OCOL.itp` (golden), `tests/fixtures/psbma/PSBA.itp` (out-of-scope zwitterion baseline), `reference/polyply_PEO20/` (Polyply CG reference for PEO-20 — pair with AA above; now also holds the AA→CG mapping artifact, see #2 status entry 2026-06-09).

**Open gap**: PDMAEMA monomer AA **is not** in Chris's archive (he has PMETAC, the charged-methylated version, not the neutral PDMAEMA). v1 small-molecule headline test currently has no AA data. Three options on the table — see "Scope decision (open)" below.

**Chris's process notes (worth honoring)**:
- Convergence check: bonded distributions in 50 ns chunks; discard unequilibrated head.
- One atactic sequence is sufficient for bonds/angles. Torsions need averaging across multiple sequences → defer torsions in v1.

**Sampling-sufficiency check** is part of this ingredient: trajectory must show converged second moments before the scorer (#3) is allowed to call rule violations. Under-sampled AA looks spuriously non-Gaussian.

**AA data comes from collaborators, not from us** (per the sim-free scope locked 2026-07-21): we do *not* run AA (or CG) simulations, so the earlier `scripts/aa_prep/` self-generation idea is **dropped**. Additional polymer AA trajectories (neutral library polymers for ground truth + the charged 20-mers) are requested from collaborators as the benchmark grows.

### 2. Process — initial AA→CG mapping generation

The cold start: chemical structure → first-cut mapping, before any AA-driven scoring.

**v1 scope** (per Seonghan 2026-05-10): **neutral small molecules + polymers in the Polyply built-in library** only. Charged / zwitterionic molecules drop from v1 *for the cold-start generator* — both small-molecule backends fail on them (AutoMARTINI3 rejects via ALOGPS; Martini Mapper silently mis-types because it has no Q-bead dictionary, which is dangerous in an automated pipeline).

**Update (2026-07-21, headline scope):** the paper focuses on **polymers**, and charged polymers are back **in scope as #3/#4 repair targets** — the loop is charge-agnostic (it scores AA-projected distributions, not the charge). The cold-start-generator limitation above is a #2 concern only; for the repair story we can start from a hand-built or degraded mapping. The small-molecule route (#2 backends) is deprioritized for the headline.

**Small-molecule backends — two, run in parallel for v1**:
- **AutoMARTINI3** (M3 fork, `vendor/Automartini_M3` @ `1fff05a`). logP-based strategy. ≤25 heavy atoms. Fully CLI. **Always invoke with `--fpred`**.
- **Martini Mapper**. SMARTS rule-based strategy. No heavy-atom cap. Currently interactive — needs a `pexpect`-style wrapper.

When both produce identical bead types → high confidence cold start. When they disagree (e.g., PDMAEMA gives same 3-bead grouping but conflicting types) → the disagreement is a **research signal** the refiner agent adjudicates using AA distributions.

**Polymer backend**: **Polyply**, restricted in v1 to its built-in Martini 3 library: PEO, PS, PMMA, PE, PVA, PDMS, PSS. Out-of-library polymers defer to v2 (would need monomer parameterization first). Input contract from Seonghan's email:
```
polyply gen_params -lib martini3 -seq <NAME>:<N> -o <NAME><N>.itp -name <NAME><N>
polyply gen_coords -p topol.top -o <NAME><N>.gro -name <NAME><N> -box X Y Z
# random-walk coords need: gmx grompp/mdrun (EM) → gmx trjconv -pbc mol -center
```

**Cold-start fallback chain** (inside #2, so the loop always sees iter 0 with *some* mapping):
1. AutoMARTINI3 (small) or Polyply (polymer).
2. On crash / cap-exceeded: BRICS-fragment-and-assemble (fragment with RDKit BRICS → AutoMARTINI3 per fragment → reconnect using bond inference).
3. On all-backends-fail: naive 1-bead-per-heavy-atom.

**Dispatcher** (our code, not yet written):
- `agent/classify.py` — RDKit heuristics: heavy-atom count, peptide-bond detection, charge (refuses if charged in v1), aromaticity → category ∈ {small, polymer}. Out-of-scope categories return a clear error.
- `agent/dispatch.py` — route to backend; emit uniform mapping schema regardless of which backend ran; tag provenance (which backend, which fallback step).

**Naming traps**: never use `MOL=OCT` (collides with octane in `martini_v3.0.0_solvents_v1.itp`); always check the solvents `.itp` before naming.

**Known backend behavior** (from Phase 0 + Seonghan's update):
- **Octanol**: both backends succeed; golden reference.
- **PDMAEMA** (`CC(C(=O)OCCN(C)C)C`, neutral monomer): both backends produce 3-bead mappings with identical atom groupings but **conflicting bead types**. v1 headline test case.
- **PEO-20**: Polyply built-in `gen_params` produces a 20-bead `SN3r` chain. Polymer-route reference.
- **PMETAC + PSBMA** (charged): out of v1 scope. Kept under `tests/fixtures/known_failures/` as smoke tests for "tool refuses / silently mis-types charged groups."

### 3. Evaluation — distribution-based mapping scorer

The signal the agent optimizes against. Replaces the CG-simulation validation step from Seonghan's original three-stage workflow.

**Projector** (not yet written): `agent/project.py` — read AA trajectory + topology + proposed mapping; compute mass-weighted COM per bead per frame; emit a CG trajectory. Backed by MDAnalysis.

**Scorer** (not yet written): `agent/score.py` — over the CG trajectory:
- **Terms scored** (per Lijie 2026-05-10):
  - Bonded distance distributions (1-2 bead pairs along the chain).
  - 1-3 bead distance distributions (next-nearest along the chain — captures angle stiffness as an independent check).
  - Bonded angle distributions (1-2-3 triples).
- **Per-term metric**: fit a Gaussian to the histogram (unit-area normalized), report **RMSE between histogram and fit**. Lower = closer to the harmonic Martini ideal.
- Martini-rule checker (binary): R/S/T sizing (R = 4, S = 3, T = 2 heavy atoms), functional-group integrity, symmetry, bead-count plausibility, no Q-beads with neutral types in places that should be charged (defensive).
- Output: `{bond_distributions, angle_distributions, gaussian_fit_rmse_per_term, rule_violations, scalar_score, backend_disagreement}`. The last is a flag from #2 noting whether AutoMARTINI3 and Martini Mapper agreed on bead types.

**Acceptance criterion** (per Lijie 2026-05-10):
- Inner loop **minimizes scalar score within budget**, not against a fixed RMSE threshold (an outer autoresearch loop can re-engage with more budget if needed).
- Stop conditions: (a) zero rule violations AND no improvement in scalar score over last *K* iterations (plateau), or (b) iteration budget hit (default 10), or (c) wall-clock budget hit (default 10 min). Returns the best mapping seen.

**Bootstrap without AA data**: the scorer can be developed and unit-tested against a synthetic harmonic CG system (project a known-good model, assert score ≈ Gaussian and rules-clean). #3 does not block on #1.

### 4. Agent loop — iterative repair

Closure of the loop: score report → mapping revision → re-score, until acceptance criteria met or budget exhausted.

**Orchestration — settled 2026-07-24.** The loop ships as a **minimal Python script with the LLM in the loop, SWE-agent style** — *not* a heavy framework (LangGraph) and *not* a coding-agent runtime (OpenCode / Pi) as the product backbone. Framed after the SWE-agent *Agent-Computer Interface* lesson: the intelligence is in the curated action space + feedback observations, not the loop. Both hard parts already exist — the **action space (ACI)** is the verbs in `agent/repair.py`, the **feedback observation** is the score report from `agent/evaluate.py` (per-term R² + the Gaussianity objective) — so the controller (`agent/loop.py`, to build) is a ~100-line `while`:

```
obs = evaluate(mapping)
while budget left and not converged:
    thought, action = policy(obs, history)   # propose ONE edit
    mapping' = apply(action)                  # repair.py; reject invalid → feed reason back
    obs = evaluate(mapping'); keep_best_valid(mapping')
    log(trajectory)                           # thought/action/obs/objective
```

- **Policy is swappable** (this replaces the old tight/loose *modes*): the **LLM policy** is the agentic driver; a **deterministic policy** (greedy / random over the same verbs) is the baseline. Same controller, swap the policy → the **agentic-vs-deterministic ablation** (the figure that shows the chemical reasoning adds value) falls out for free.
- **Keep-best-valid, not hard-greedy.** The winning PSBMA edit was two *coupled* moves, so the controller lets the LLM plan multi-step and keeps the best *valid* mapping seen (temporary regressions allowed).
- **Martini rules as hard constraints.** Invalid edits (a bead outside 2–4 heavy atoms, split functional group) are rejected and the *reason* returned as an observation — SWE-agent's lint-error trick — so the agent self-corrects (plugs into the #3 rule checker).
- **Termination**: budget (max iters) ∨ plateau (no improvement over K) ∨ the LLM calling `submit`. The full trajectory log is both the provenance trail and the reproducibility artifact.

**Action vocabulary** (the curated ACI):
- `reassign_atoms(atoms[], to_bead)` — move atoms between bonded beads (built).
- `merge_beads(bead_ids[])` — combine beads (built).
- `split_bead(bead_id, group_a[])` — split a bead into two (built).
- `relabel_size_class` / `change_bead_type` — label-only verbs for Martini-rule fixes (don't change the projected distribution; added with the rule checker).

**Dev + dissemination (secondary, not the product).** For *development/testing*, drive the same tools from an interactive coding-agent IDE — **Pi** (minimal) or OpenCode / Claude Code. For *dissemination*, the MCP server + skill (`SKILL.md` / `AGENTS.md`) + `program.md` are the **portability layer** so the same tool set runs in any agent — a supporting "agent-agnostic" claim, *not* a second result.

**Headline demonstration**: drop a new monomer + AA trajectory + `program.md` into any MCP-aware agent with the skill loaded → agent autonomously produces a validated Martini 3 mapping, no human in the loop.

---

## Path to publication

Ordered steps, all **sim-free** (existing AA data only):

1. **Engine — done.** Projector (`project.py`) + Gaussianity scorer (`score.py`) + repair verbs & objective (`repair.py`, `evaluate.py`). PSBMA repair demonstrated (0.0400 → 0.0352, −12 %).
2. **Validation harness — done** (`agent/validate.py`). `rank`: perturb a good mapping and show the objective degrades monotonically (random-scramble ladder + functional-group splits). `recover`: degrade → run the loop → climb back. Core validation figures at `derived/PSBMA20/{rank,recover}_validation.pdf`. Reruns on PS/PMMA library polymers for the gold-standard version — mappings built 2026-12-15; rank holds for PMMA, is mixed for PS, and needs damages that stay rule-valid (RESULTS R2 update).
3. **Autonomous loop — done** (`agent/loop.py`, 2026-07-24; any OpenAI-compatible LLM since 2026-12-14). The SWE-agent-style controller: curated verb action space + `evaluate` feedback + keep-best-valid + Martini rules as hard constraints (rejections fed back) + budget/plateau/`submit` termination + full trajectory logging; policy swappable (LLM now). Plus the Martini **rule checker** (#3) so "rule-valid" is *enforced*, not just observed.
4. **Benchmark + ablation.** The **agentic-vs-deterministic ablation is done** (`agent/ablation.py`): pure objective optimization *games* the metric (an invalid sulfonate split), while the LLM stays chemically valid without any FG rule and is far more evaluation-efficient — the "reasoning matters" figure, and it motivated the FG-integrity rule. **Model comparison done** (RESULTS R5, 2026-12-14): 10 LLMs on PSBMA; every commercial model finds W2, local models need the atom-bond observation, and some frontier models gamed the objective with one-atom beads until the 2–4 heavy-atom rule was added — so "the LLM stays valid" holds for Claude, not for every model. The **benchmark** (per-molecule recover/rank/repair vs. baselines) is next: PP/PLA/PS/PVP/PMMA trajectories are in the repo; each needs a mapping + `.itp` first.
5. **Write-up.** Method + benchmark; headline = simulation-free agentic QA/repair of Martini 3 polymer mappings.

**Deferred / out of headline scope**: small-molecule route (#2 backends, classifier/dispatcher), MCP + skill packaging (portability/dissemination, not results), and any CG-sim forward check (violates the sim-free boundary — collaborators supply extra AA examples for validation instead). The **orchestrator choice is a Methods detail, not a result**: the Python loop generates the reported results; Pi/OpenCode is a dev IDE + optional portability footnote; framework-vs-framework is never a figure — the second results axis is agentic-vs-deterministic.

## Architecture

**Primary product = the minimal Python loop** (`agent/`), reproducible and paper-facing. The MCP + skill layers below are the **portability/dissemination layer** (secondary) that lets the same tools run inside any agent.

```
autoMartiniAgent/
├── agent/              # PRIMARY: sim-free science + loop (Python, autom3 env)
│   ├── project.py      #   AA→CG projector
│   ├── score.py        #   Gaussianity scorer
│   ├── repair.py       #   mapping-edit verbs = the action space / ACI
│   ├── evaluate.py     #   project→score→objective = the feedback observation
│   └── loop.py         #   SWE-agent-style controller + swappable policy (to build)
├── mcp_server/         # PORTABILITY: MCP server (stdio) exposing the tools to any agent
│   └── src/auto_martini_mcp/
├── skill/              # PORTABILITY: SKILL.md (Claude Code) + AGENTS.md (Pi/OpenCode/…)
├── program.md          # PORTABILITY: agent-agnostic protocol (MCP tool names only)
├── scripts/            # helpers (mapping/itp builders, build_progress_html.py)
├── derived/  tests/  reference/
└── PROGRESS.md  (→ PROGRESS.html)
```

Portability invariant (dissemination layer only): nothing in `skill/` or `program.md` may reference Claude-Code-specific syntax, agent built-ins, or non-MCP tool names.

---

## Alignment with Seonghan's three-stage workflow

We adopt his Stage 1 as-is, reinterpret Stage 2, and absorb Stage 3 into the inner loop:

| | Seonghan's framing | Ours (v1) |
|---|---|---|
| **Stage 1 — initial CG generation** | AutoMARTINI3 / Polyply / Martinize2 → first-cut `.itp` | Same. v1 small route runs **AutoMARTINI3 + Martini Mapper in parallel** so the agent has a backend-disagreement signal to adjudicate. |
| **Stage 2 — refinement** | AA reference → bonded distribution targets → **BI or Swarm-CG** → refined `.itp` (parameter fitting) | AA reference → **AA→CG projection + Gaussian-fit RMSE scoring** → **agent-driven mapping repair** (atom-bead grouping + bead types). *Not* parameter fitting. |
| **Stage 3 — validation** | Separate CG simulation → compare with AA-mapped distributions → report | Folded into Stage 2's inner loop. Optional v2: add Seonghan's CG-sim as a forward check on the final mapping. |

**Critical clarification (2026-05-10)**: Seonghan's reproduction script (`run.sh` for octanol) is a **Stage 1 + CG simulation** pipeline — its `.mdp` and force-field includes are Martini, and the trajectory it produces is CG, not AA. We **cannot** use it to generate the AA reference trajectories Stage 2 requires. AA data must come from a separate atomistic pipeline (LigParGen / OPLS-AA + TIP3P + GROMACS production), either provided by collaborators or built under `scripts/aa_prep/`.

---

## Status log

Section labels below map to the four ingredients above.

| date       | milestone                                                  | status |
|------------|------------------------------------------------------------|--------|
| 2026-04-30 | repo created, plan synthesized from email chain            | done   |
| 2026-04-30 | scope revised (drop CG sim; AA-projection scoring instead) | done   |
| 2026-04-30 | first-cut `program.md` drafted                             | done   |
| 2026-05-01 | `autom3` env + AutoMARTINI3 M3 fork installed              | done   |
| 2026-05-01 | octanol golden fixture captured                            | done   |
| 2026-05-01 | PMETAC + PSBMA fixtures captured (behavior diverges from email) | done |
| 2026-05-10 | outline restructured around the four ingredients           | done   |
| 2026-05-10 | scope tightened (neutral-only) per Seonghan's testing update | done |
| 2026-05-10 | acceptance criterion + modes (tight/loose) + action vocabulary locked | done |
| 2026-05-10 | confirmed Seonghan's pipeline is CG-only; AA data must come separately | done |
| 2026-05-10 | AA trajectories requested from Chris + Seonghan (octanol, PDMAEMA, PEO-20) | sent |
| 2026-05-10 | Seonghan offered AA PEO-20 (single chain, water, no ions); ETA ~2026-05-15 | replied |
| 2026-05-10 | Master TODO checklist added to Obsidian note               | done   |
| 2026-05-15 | **AA PEO-20 delivered** to `reference/gromacs/` (CHARMM36, TIP3P, 200 ns) | done |
| 2026-05-19 | AA PEO-20 inspected; end-group asymmetry (HO / CH₃) noted   | done |
| 2026-05-19 | Chris back from vacation — archive lists charged 20-mers (PMETAC, PMPC, PSBMA, PNOMA, P2VPPS); no PDMAEMA monomer | known |
| 2026-06-09 | **PEO-20 AA→CG mapping derived** — 20 ETHOX residues → 20 SN3r beads (1:1, mass-weighted, end-groups fold into bead 1 / bead 20). Artifacts: `reference/polyply_PEO20/PEO20_mapping.json` (canonical, atom-index keyed) + `PEO20.map` (Martini-style mirror). Hand-derived from CHARMM36 ETHOX + Polyply's `PEO20.itp` — *not* extracted from Polyply's built-in `.mapping` library (which targets OPLS atom names, not CHARMM). | done |
| 2026-06-09 | Helper scripts added: `scripts/build_peo20_mapping.py` (regenerate mapping deterministically from the two `.itp` files) + `scripts/check_peo20_mapping.py` (project `equil.gro` through mapping; assert per-bead mass sums; print 1-2 bond + 1-2-3 angle stats) | done |
| 2026-06-09 | Single-frame sanity check on `equil.gro`: mean 1-2 bond 0.310 nm (Polyply r₀ = 0.36), mean 1-2-3 angle 118° (Polyply θ₀ = 123°). All 20 bead-mass sums match expected AA sums to 0.01 g/mol → atom-index grouping verified. Whether the 0.05 nm bond offset is mapping-driven or parameter-driven is the scorer's call once the full xtc is projected. | done |
| 2026-06-09 | PROGRESS.md end-group description corrected — terminus is `-O-CH₂-CH₃` (ethyl-ether), not `-O-CH₂-CH₂-CH₃`. Off-by-one CH₂ in original note. | done |
| 2026-06-09 | **#3 Evaluation — AA→CG projector landed** at `agent/project.py`. Generic across any mapping JSON in our schema; CLI + library API. Reads AA top (`.tpr`/`.gro`) + AA traj (`.xtc`/...), writes CG `.xtc` + single-frame CG `.gro`. Mass-weighted COM via MDAnalysis AtomGroup; mass-sum validation guards against atom-index off-by-ones. Smoke tests at `tests/test_project.py` (5 pass) check shape + bit-exact agreement with from-scratch Python COM. | done |
| 2026-06-09 | Projector exercised on `step5_200_center.xtc` → `derived/PEO20/PEO20_cg.{xtc,gro}`. 1-2 bond mean **0.326 nm** (Polyply r₀=0.36, Δ=-0.034) ; 1-2-3 angle mean **131.3°** (Polyply θ₀=123°, Δ=+8°). These are real signals the scorer will need to act on — *not* projector bugs (positions verified bit-exact vs Python COM). | done |
| 2026-06-09 | **Sampling gap**: `step5_200_center.xtc` contains only **10 frames** (20 ns spacing for a 200 ns run). 190 bond + 180 angle observations is far below convergence for Gaussian-fit RMSE. Need a denser xtc — either re-`trjconv -dt` from Seonghan's original or ask him for a higher-frequency dump. Pre-requisite to the scorer (#3 evaluation half). | ~~open~~ → resolved 2026-06-30 via NAMD production data |
| 2026-06-09 | autom3 env additions: `MDAnalysis 2.9.0`, `pytest 9.0.3` (+ transitive scipy/matplotlib). | done |
| 2026-06-30 | **AA PEO-20 production data delivered** — `reference/peo20_solu/namd/`: CHARMM-GUI Polymer Builder solvated box (12 208 atoms; same 142-atom S1P1/ETHOX polymer at indices 1-142 → `PEO20_mapping.json` works as-is), 200 NAMD production segments (`step5_{1..200}.dcd`, 10 frames @ 100 ps each), **2000 frames over 200 ns = 200× the previous GROMACS dump**. Closes the sampling gap from 2026-06-09. | done |
| 2026-06-30 | Projector CLI extended: `--aa-traj` is now `nargs='+'` and natural-sorts a single quoted glob (`step5_2.dcd` before `step5_10.dcd`). Library signature widened to `Sequence[str|Path]`. Projected the full 200-segment NAMD trajectory → `derived/PEO20_solu/PEO20_cg.{xtc,gro}` (2000 frames × 20 beads). | done |
| 2026-06-30 | Chris's `peo_validation` branch (PR #1, `8f21c0a`) lifted into production at **`agent/score.py`** — Polyply `.itp` parser (bonds + angles + targets), Gaussian fitter, JSON report, PDFs. Reads canonical Martini target μ from `.itp`, emits Δ vs target per term. Bonds + angles only (per scope decision — torsions deferred as non-Gaussian). 6 new tests at `tests/test_score.py` (all green); 11/11 total. | done |
| 2026-06-30 | **PEO-20 numbers on the full trajectory** (`agent.score` against Polyply `.itp`, end-exclude 2): bond μ_fit = **0.3301 nm** (target 0.36, **Δ = −0.033**), σ_fit = 0.0114, RMSE = 0.79; angle μ_fit = **129.86°** (target 123, **Δ = +7.8°**), σ_fit = 13.07, RMSE = 0.0012. 30 000 bond obs, 28 000 angle obs. The 10-frame baseline (μ_bond=0.326, μ_angle=131.3) and 2000-frame production agree on the means within ~0.4%, so the original Δ signals are reproducible and the underlying chemistry — not the projector or the sampling — drives them. | done |
| 2026-06-30 | autom3 env additions: `mdtraj 1.10.3` (+ netCDF4 / cftime). | done |
| 2026-07-07 | **Second molecule: PSBMA-20mer** — AA data delivered at `reference/PSBMA_20mer/` (99 MB xtc gitignored; the ~50 KB solute-only gro stays tracked). **25 001 frames over 500 ns @ 20 ps spacing** — 250× denser than the PEO-20 baseline. Zwitterionic methacrylate polymer with **6 beads per monomer** (SC1 backbone + TN5a/TP2a esters + Q1± ammonium/sulfonate + SC1 propyl linker), 782 AA atoms, ATRP terminator (`BR1` on residue 20). | done |
| 2026-07-07 | **Scorer refactor — multi-type support** at `agent/score.py`. Bonds now grouped by `(b0, kb)`, angles by `(θ0, kₐ)`, each group fit + scored independently. `.itp` parser also reads `[atoms]` so bead-type labels appear in each group's title. PDFs go multi-panel (one panel per group). ScoreReport schema: `bond` → `bond_terms: list[TermStats]`, same for angles. PEO regression unchanged (μ_bond=0.3301, μ_angle=129.86). 12/12 tests pass. | done |
| 2026-07-07 | **Mapping + topology builders for PSBMA-20mer**: `scripts/build_psbma20_mapping.py` derives the 120-bead AA→CG mapping (static heavy-atom table from PSBA.itp SMILES annotations + spatial-nearest H assignment on frame 0; end groups H6/BR1 fold into their monomer's bead 1). `scripts/build_psbma20_itp.py` tiles the single-monomer PSBA.itp × 20 + adds 19 inter-monomer SC1-SC1 backbone bonds (b0=0.27 nm, kb=7500 — Martini-3 methacrylate default). 782/782 AA atoms assigned; per-bead masses identical across mid-chain monomers. | done |
| 2026-07-07 | **PSBMA-20mer first numbers** (end_exclude=1, ~475k obs per bond group / ~450k per angle group). Bonds: all six groups fit clean Gaussians; Δ vs auto-martini target ranges from −0.036 nm (`TN5a-TP2a`) to +0.019 nm (`SC1-TN5a`). Backbone SC1-SC1 (our chosen default b0=0.27) came out at 0.255 nm, Δ=−0.001 — the default was well-picked. **Angles: systematically off**, Δ ranges from −32° (`SC1-Q1-SC1`) to +30° (`Q1-TP2a-SC1`), and several σ's are 25-45° (i.e. bimodal / non-Gaussian). This is exactly the signal the tests/fixtures/psbma README flagged as "surprise success (needs chemistry review)" — auto-martiniM3's angle parameterization for PSBMA doesn't survive AA validation. | done |
| 2026-07-07 | **Goodness-of-fit metric: RMSE → cross-entropy.** Amplitude-domain RMSE scales with peak density, so it's not comparable across terms (bond RMSE ~0.8 vs angle RMSE ~0.001 for the same PEO chemistry). Cross-entropy H(measured, fitted-Gaussian) in nats compares normalized probability distributions directly and puts a large penalty when measured has mass where the fitted Gaussian has near-zero density (bimodal / non-Gaussian). PEO baselines: H_bond=4.37, H_angle=4.24 (both near the minimum for our bin resolution). PSBMA bond H ranges 3.7–6.6; angle H ranges 4.8–6.1. Same numeric scale across all terms → per-group scoring is now cross-comparable. | superseded |
| 2026-07-07 | **Goodness-of-fit metric: cross-entropy → KL → R².** Cross-entropy carries the measured distribution's own entropy H(P), so it's neither comparable across groups nor binwidth-invariant; switched to forward KL (H − H(P)). But KL *inverted* vs visual fit quality on PSBMA: clean narrow peaks scored ~2 nats while broad bimodal blobs scored ~0.1. Root cause (verified): forward KL over the fixed [0,180°]/[0,0.8nm] window is dominated by eps-clipped tail bins — a narrow σ≈6° Gaussian leaves ~160 of 180 bins near-zero where the measured histogram still has trace mass, each contributing `p·log(p/eps)`. Every mass/overlap metric (KL, JS, Hellinger, Bhattacharyya) shares this flaw. **Settled on R² in density space** = "how well the fitted curve traces the histogram" — weights each bin's residual equally, ignores rare tails, matches eye/physics. PSBMA angle ranking under R²: clean SC1-TN5a-TP2a 0.990, bimodal SC1-Q1-TP2a 0.787, worst broad blob 0.464. `TermStats.fit_r2` replaces `fit_cross_entropy`; plots/CLI/JSON all say R². | done |
| 2026-07-08 | **`end_exclude` default 2 → 0 (was silently dropping one monomer).** Collaborator flagged PSBMA n_obs short by ~25000 (one instance/frame = one monomer). Cause: `_drop_end_excluded` trims by **bead index**, and `end_exclude=2` (calibrated for PEO where 1 bead = 1 monomer) excludes beads {0,1,118,119} — which for PSBMA's 6-bead monomers chops a *different single monomer* off each term (monomer 1 for early-bead bonds, monomer 20 for late-bead bonds, both for backbone), giving inconsistent 18/19/20-per-frame counts. Changed default to 0 (keep all monomers — a validation tool shouldn't silently drop ~5% of data); trimming stays opt-in via `--end-exclude`, with help noting it counts beads not monomers (use a multiple of beads-per-monomer to trim whole ends). Now intra-monomer terms = 20/frame (500020), backbone = 19/frame (475019, correct: 19 links between 20 monomers). PEO essentially unchanged by including its end monomers (bond μ 0.3301→0.3304, angle 129.86→129.72, R² flat), confirming the trim was costing data for no benefit. Test fixture pins `end_exclude=2` so PEO regression assertions are unaffected. 15/15 pass. | done |
| 2026-07-08 | **Projector PBC bug fixed — spurious ~10° angle peak.** All PSBMA angle distributions carried a small peak near 10° (three bonded beads can't fold that sharply). Root cause: `agent/project.py` computed each bead's `center_of_mass()` on **raw coordinates**, so a bead whose AA atoms straddle a periodic boundary collapsed to a garbage mid-box point — producing impossible ~2.5 nm "bonds" and fake small angles. It bit **52.5%** of frames (this 20-mer chain crosses the boundary constantly); the AA universe carries no bonds, so MDAnalysis `unwrap=True` was unavailable. Fix: `_bead_com()` shifts each atom to its minimum image relative to the bead's first atom (via `minimize_vectors`, triclinic-safe) before the mass-weighted average — no bond info needed, no-op for whole beads. Re-projected PSBMA (47 s): spurious <20° observations 1.9–4.6% → **0.000%**, every angle R² up (backbone 0.871→0.939, `Q1-SC1-Q1` 0.963→0.986), bonds cleaner too; the defined angle's Δ moved −27.3°→−24.6° once the garbage tail was gone. The `SC1-Q1-TP2a` bimodality **survived** → it's a real two-rotamer feature, not an artifact. PEO unaffected (its AA traj was pre-centred/whole). New `test_bead_com_unwraps_across_pbc`; 15/15 tests pass. | done |
| 2026-07-26 | **Benchmark test set delivered (Seonghan) — `docs/TEST_SET.md`.** 8 polymers on a graded 2×2×2 stress ladder (Easy/Medium/Hard/Extreme × Validation/Novel): PEO/PP (easy), PMMA/PLA (medium), PS/PVP (hard — rings), PSBMA/PNOMA (extreme — zwitterion). Validation cases (PEO, PMMA, PS) have Martini-3 references: **PMMA is the clean library ground truth we needed for rank/recover**, and **PS's published params are provisional (M2 bonded terms, under revision) → the flagship "does the QA loop flag a questionable target?" case**. All-atom systems built (CHARMM-GUI Polymer Builder for the 6 standard ones; PSBMA/PNOMA in-house by Seonghan); N=20, single chain in an 8 nm water box; **sims running, ~3–5 days to 200 ns**. Unblocks Path-to-publication step 4 (benchmark) once the trajectories land. | done |
| 2026-07-24 | **Rule checker + ablation — the objective is exploitable, chemistry keeps it honest.** `agent/rules.py`: Martini R/S/T sizing, charge/Q-type, bead-count, and **functional-group integrity** (sulfonate/ammonium atom sets must not split; generic SMARTS deferred); error-severity subset is now the loop's hard constraint. `agent/ablation.py`: agentic-vs-deterministic ablation with a **stronger result than hypothesised** — steepest-ascent single-move greedy games the objective down to **0.0217** (below the good mapping) by **splitting the sulfonate** (invalid); FG-constrained greedy is **stuck at 0.0417** (no valid single move improves); the **LLM agent, given no FG rule, finds the valid W2 repair (0.0370) in 8 evals**. So: blind optimization needs explicit chemical rules to stay valid, the LLM gets that free from reasoning, and is far more eval-efficient (greedy used 79). This *motivated* the FG-integrity rule. Figure `derived/PSBMA20/ablation.pdf`. 54 tests. | done |
| 2026-07-24 | **#4 loop shipped + #3 recover/rank validation complete (all on `main`).** `agent/loop.py` — SWE-agent controller + `LLMPolicy` (OpenAI-compatible via `requests`; **OpenRouter**, `OPENROUTER_API_KEY`; opus-4.8 / sonnet-4.6). Verbs tiled per-monomer; hydrogens auto-carry; hill-climb-from-best; Martini ≤4-heavy as a hard constraint (rejection fed back); best-of-N `--restarts` + `--temperature`. **Key unlock: showing bead connectivity in the observation** → opus **autonomously rediscovers the W2 PSBMA repair** (0.0417→0.0370, −11%, the C6/C9 coupled swap) best-of-3. Then `agent/validate.py` — the sim-free validation: **rank** (perturb a good mapping → objective degrades monotonically; scramble×{1,2,4,8} means 0.058/0.067/0.118/0.194; every functional-group split worse; 34/36 perturbations worse) and **recover** (degrade → run loop → mean **107 % of the degradation gap closed**, every split recovered, 3/4 over-recover to the W2 optimum, grouping 77–85 %). Figures: `derived/PSBMA20/{rank,recover}_validation.pdf`. 43 tests. Branches consolidated onto `main` (PRs #2–#4 merged); `.gitignore` drops loop/repair/validate run artifacts. | done |
| 2026-07-24 | **Orchestration decided — minimal Python loop, LLM-in-the-loop (SWE-agent style).** The improvement loop ships as a ~100-line Python controller (`agent/loop.py`) with the LLM in the loop — *not* LangGraph, and *not* a coding-agent runtime (OpenCode / Pi) as the product backbone. Framed after the SWE-agent **Agent-Computer Interface** lesson: the two hard parts already exist — the **action space** is the `repair.py` verbs, the **feedback observation** is the `evaluate.py` score report — so the loop itself is trivial. **Policy is swappable** (supersedes the old tight/loose modes): LLM policy = agentic driver, deterministic policy = baseline → the **agentic-vs-deterministic ablation** (the figure proving the chemical reasoning adds value) comes for free. Controller = keep-best-*valid* (multi-step plans allowed — the PSBMA win was two coupled moves), Martini rules as hard constraints (rejections fed back like SWE-agent lint errors), terminate on budget ∨ plateau ∨ `submit`, log the full trajectory (= provenance + reproducibility). **Pi** (or OpenCode / Claude Code) is the interactive **dev/testing IDE** and an optional portability footnote; MCP + skill is the dissemination layer, not a result. **Paper framing**: one method, one results story (the Python loop generates them); framework-vs-framework is *not* a result. Updated `### 4. Agent loop`, `## Architecture`, `## Path to publication`. | done |
| 2026-07-21 | **Scope & plan locked — sim-free, polymer-focused, validate by library-recovery.** Reflection to sharpen the publication story. **(1) Simulation-free is now a hard boundary + selling point**: the method only consumes *existing* AA trajectories; it never runs AA or CG sims (drops the `scripts/aa_prep/` self-generation idea — extra AA examples come from collaborators). **(2) Headline = polymers**; the small-molecule route (#2 backends) is deprioritized. Charged polymers (PSBMA, PMETAC, …) are back **in scope as repair targets** — cold-start tools mis-handle them (a #2 limit) but the #3/#4 projection→Gaussianity→repair loop is charge-agnostic. **(3) Objective validation, also sim-free**: recover / rank / repair against Martini-3 **library mappings** as ground truth (accepted mappings score high R²; perturbations score lower; the loop climbs back). New **Scope & framing** and **Path to publication** sections added above. Next build: the recover+rank validation harness, then `qa.py` gate + Martini rule checker. | done |
| 2026-07-14 | **#4 Loop — first cut: agent-driven mapping repair.** Built the mapping-edit verbs (`agent/repair.py`: `reassign_atoms` / `merge_beads` / `split_bead` on a `MappingState`, each re-deriving masses + heavy-atom counts, maintaining the bead-bond graph, and emitting a parameter-free `.itp`) plus the loop evaluator (`agent/evaluate.py`: project → score → scalar **Gaussianity objective** = `mean(1−R²)` over all bonds + all bonded angles; content-hash cached; `frame_stride` for fast interactive eval — stride-25 ≈ 1000 frames in ~2 s vs ~47 s full). Driver = **LLM-in-the-loop** (agent reads the score report, proposes edits, re-evaluates, keeps improvements). Objective is deliberately **target-free** — pure distribution Gaussianity, matching "make the measured CG distributions as Gaussian as possible", not Δ-vs-force-field. **PSBMA-20 result** (full 25 001 frames): baseline **0.0400 → 0.0352 (−12 %)** via a rule-valid edit that shifts each sidechain's bead windows one carbon (ester → `-O-CH₂-CH₂-` = O2,C5,C6; ammonium → `N⁺(CH₃)₂-CH₂` = N,C7,C8,C9; propyl → C10,C11), re-centering the Q1 charge on N⁺: `Q1-TP2a` bond R² **0.892→0.996**, bimodal `SC1-Q1-TP2a` angle **0.840→0.894** (cost: `Q1-SC1 #2` bond 1.000→0.863, all beads stay ≤4 heavy). The *unconstrained* optimum (C9→ammonium only) hits 0.0337 (−19 %) but makes a 5-heavy Q1 bead → cleanly surfaces the **Gaussianity-vs-Martini-sizing tension** the rule checker (not yet built) will arbitrate. Deliverable at `derived/PSBMA20/repair/` (repaired mapping + itp, before/after PDFs, `repair_provenance.json`). New `tests/test_repair.py` (trajectory-free); **26/26 pass**. Still pending: `qa.py` plateau/budget + acceptance gate, force-field param regeneration for merged/split beads (downstream), MCP packaging. | done |
| 2026-07-07 | **Angle scoring restricted to bonded angles + coverage audit.** The auto-martiniM3 PSBMA `.itp` defines 10 angles/monomer but only `1-2-3` (SC1-TN5a-TP2a) is a classical bond-bond angle; the other 9 are non-adjacent "structural" restraints (vertex not bonded to both arms) that a single harmonic/Gaussian can't model. `_group_angles` now filters to vertex-bonded-both-arms only → PSBMA drops 10→1 scored angle group (PEO unaffected: its consecutive angles all survive). **Always-on `angle_coverage` audit** (topology-only) added to `ScoreReport`: enumerates every consecutive-bond angle bead-type type and flags which the `.itp` defines vs omits — PSBMA reports "6 types, itp defines 1, missing 5". New `--all-bonded-angles` mode measures the omitted ones from the AA-mapped reference (writes `*_all_angles.{json,pdf}`, canonical report untouched). Measured missing angles: most are good harmonic candidates (R² 0.87–0.96) except `SC1-Q1-TP2a`/3-4-5 (bimodal, 0.787); `Q1-TP2a-TN5a`/2-3-4 sits at 160.7° (near-linear, harmonic-risky). Even the one defined angle's θ₀ is 25° off the AA reference (97.5° vs itp 122.2°) → the itp angle block needs review; deferred as parameter-fitting (out of scope). 14/14 tests pass. | done |
| 2026-12-14 | **LLM endpoint configurable (PR #7).** `LLMPolicy` runs against any OpenAI-compatible endpoint — OpenRouter (default), OpenAI, or self-hosted vLLM / LiteLLM / SGLang — from a JSON config (`--llm-config` / `AUTOMARTINI_LLM_CONFIG`; `llm_config*.json` git-ignored so internal hosts stay private) or CLI flags (`--base-url`, `--tool-choice`, `--extra-body`, `--no-thinking`, …). Unusable replies (no tool call, empty edit) are re-asked without polluting history; every `trajectory.json` records the policy. Tested on ORNL's Ergo (vLLM, needs thinking off + `tool_choice: required`). | done |
| 2026-12-14 | **Multi-frame `.gro` fix + benchmark trajectories (PR #8).** MDAnalysis reads only the first frame of a multi-frame `.gro`, so the PP/PLA/PS/PVP/PMMA 200 ns trajectories were silently one frame; converted to `.xtc`, and the projector now refuses single-frame trajectories unless `--allow-single-frame`. | done |
| 2026-12-14 | **Atom-bond observation (`--show-atom-bonds`).** Adds a monomer's heavy-atom bonds (median distance over ~200 AA frames) to every observation. Local models otherwise infer connectivity from atom names and mostly fail: Ergo 1/5 → 3/5, gpt-oss-120b 0/5 → 2/5 restarts finding W2; commercial models don't need it. Off by default. | done |
| 2026-12-14 | **10-model comparison + 2–4 heavy-atom bead rule (RESULTS R5).** Claude (Opus 4.8, Opus 5.5, Sonnet 5.5), OpenAI (gpt-6.1-sol/-terra, gpt-5.6-sol), Google (Gemini 4 Neon/Hydrogen), local (Ergo, gpt-oss-120b). Every commercial model finds W2 in every restart. gpt-6.1-sol, gpt-5.6-sol and Neon then over-split to one-atom beads (objective 0.0210) — the rules had a cap of 4 but no minimum. Added a floor of 2 heavy atoms (Martini tiny bead) to `rules.py` and the system prompt; with it gpt-6.1-sol stops at W2 in 5/5 without trying a one-atom bead. Recover with the floor: Claude + Hydrogen 130 %, OpenAI 73–88 %, local 78–94 %. Greedy ablation (R4) unchanged under the floor. On CNMS ZGX, Gemma 4 31B found W2 in 3/3 restarts (best local) but 2/3 then split the sulfonate, which only the prompt forbade → functional-group integrity made a hard loop rule; Nemotron 3 Super 0/3. 88 tests. | done |
| 2026-12-15 | **PMMA-20 and PS-20 mappings from Polyply's Martini 3 library** (`scripts/build_library_polymer_mapping.py`). Polyply has bead-level models only; atom assignment derived from the chemistry (PMMA: backbone C1,C2,C5 · ester C3,O1,O2,C4; PS: ring pairs C3C4 · C5C6 · C7C8 + backbone C1C2), PS link direction inferred from the trajectory. Rank and recover pick damages per molecule; PMMA ester is a functional group. Rank, valid damages only: PMMA 5/5 worse, PS 2/3, PSBMA 4/4 — but only 3–5 of ~35 damages per molecule are rule-valid, so rank needs size-preserving damages; swap damages (now the default) fix sizes but almost all leave beads whose atoms are not bonded to each other (0–1 of ~35 connected), so a connected-bead rule (heavy-atom bonds stored in each mapping JSON) now joins the loop's hard rules, and rank enumerates every rule-valid neighbour instead (default): PSBMA 4 within three moves, W2 the only better one; PMMA none; PS two ring re-pairings that both score better, one of them chemically equivalent — rank is not meaningful for PS. Rescan: R5 repair counts and Claude/Hydrogen recover stand; some OpenAI and local recover results had disconnected beads. Scorer `--group-by role` (opt-in) splits pooled terms; it fixes PS's bimodal backbone–ring bond but weakens PSBMA's ranking (2/4), so the default is unchanged. 113 tests. | done |
| 2026-12-16 | **PEO-20 closed for mapping.** The mapping JSON now carries `n_monomers`/`beads_per_monomer` and its 59 heavy-atom bonds (`scripts/build_peo20_mapping.py` stores them), so the connected-bead rule covers PEO; it passes every hard rule. With one SN3r bead per –O–CH₂–CH₂– repeat the only rule-valid alternatives shift the bead boundaries along the chain, which `valid_neighbours` cannot reach (its moves stay inside a monomer); `scripts/peo_register_check.py` builds all three registers. Library O–C–C scores best (0.152) ahead of C–O–C (0.208) and C–C–O (0.225), and the order holds on each 10-frame segment separately — but only 20 AA frames are local (the 2000-frame NAMD run is on T9), so the absolute values are noisy; rerun the script on the full trajectory to confirm. **CG check** (Martini 3 water, 200 ns each, one-shot Boltzmann-inversion bonds/angles, no dihedrals; scripts outside the repo): no collapse; every model, Polyply's published one included, runs ~10 % larger than AA (Rg 1.03 vs 0.94 nm), so that offset is the force field, not the mapping. Library O–C–C reproduces AA best (Rg +9.5 %, Ree +12 %, bond/angle JSD 0.03/0.01); C–C–O next (+11 %, +15 %); C–O–C worst (+13 %, +19 %, bond JSD 0.05). Fits from the 20 local frames match the 2000-frame fit (Rg 1.027 vs 1.025), so the register comparison is not limited by the short reference. The library mapping is best by both the objective and CG; the two alternatives swap order. 114 tests. | done |
| 2026-12-16 | **Cross-monomer reassign + PEO recover.** A reassign op can carry `monomer_offset` ±1 to send atoms to a bead of the next/previous monomer (tiled; chain-end monomers without a neighbour are skipped; when a shifted end bead holds two atoms of the moved name, only the one bonded to the target bead moves, so the inverse move restores the original exactly). It is the only move a one-bead-per-monomer mapping has; `valid_neighbours` and the greedy baseline use it by default only there (PSBMA, PMMA, PS unchanged: turning it on would add backbone boundary shifts, PSBMA 3 → 7 neighbours within two moves, PMMA 0 → 2). The LLM sees it in the system prompt, the tool schema and, for one-bead monomers, a cross-monomer bonded-pair line and a mid-chain bead layout. `RecoverRow.exact` records whether the result equals the good mapping (role match cannot see boundary shifts). PEO recover from both shifted registers (C–O–C 0.2075, C–C–O 0.2255; 20 local AA frames, 2 restarts × 8 steps): greedy, Haiku 5.5 (19 calls), Sonnet 5.5 (12), Opus 4.8 (22, via `claude -p`) and Ergo all return to the library mapping exactly (0.1520, 100 %). PSBMA repair with Haiku 5.5 (same budget as R5, no bonds): W2 in 5/5 restarts; Ergo rerun under the current rules: 3/5 without bonds, 2/5 with (was 1/5 · 3/5) (RESULTS R5). 119 tests. | done |
| 2026-12-16 | **PVP-20 cold start, agent repair, CG check; SMILES in the observation.** No Polyply PVP model, so the mapping is built from chemistry (`scripts/build_library_polymer_mapping.py pvp`): per monomer B TC3 (C1, C2), AM SP3a (lactam N1, C3, O1), AL SC3 (ring C4, C5, C6); bead types by analogy, bond b0/kb are scorer group tags; the amide is a must-not-split group (`FUNCTIONAL_GROUPS_PVP`). Objective 0.1816; the only rule-valid neighbours within two moves are C6 3→2 (0.1696, C6 is bonded to N1) and C4 3→2 (0.1716); greedy takes C6 and stops. Repair, 3 restarts each, restarts reaching 0.1696 — no bonds: Ergo 2/3, Haiku 5.5 0/3, Sonnet 5.5 0/3, Opus 5.5 0/3 (stop at C4, or, Opus, misread the monomer as PNIPAM and made no valid edit); with bonds: 3/3, 2/3, 3/3, 3/3. The atom names hide that C6, not C4, is next to N1. The observation now shows the monomer SMILES, stored as the hydrogen-capped repeat unit (PMMA, PS, PVP strings changed to match; a test checks each has one monomer's heavy atoms); SMILES, no bonds: Ergo 1/3, Haiku 1/3, Sonnet 2/3, Opus 3/3. Earlier experiments ran without the SMILES line. CG check (Martini 3 W, one-shot BI, no dihedrals, 200 ns; AA Rg 0.96, Ree 2.32 nm): cold start Rg −24 %, Ree −49 %, JSD bonds/angles 0.163/0.194; agent C6 −22 %, −44 %, 0.186/0.223; C4 −15 %, −29 %, 0.091/0.129. All collapse (backbone angles too narrow and closed: B-B-B 141° AA vs 127–132° CG; bead types are guesses); with identical types, C4 beats the objective's pick C6, as on PS. 127 tests. | done |
| 2026-12-16 | **PVP bead-type test (CG, 100 ns, bonded terms unchanged).** Same two mappings, only bead types changed; Rg / Ree vs AA, C4 mapping then C6 (agent) mapping: original (B TC3, AM P3a, AL TC3) −15 % / −29 % and −22 % / −44 %; amide P5 −9 % / −20 % and −14 % / −31 %; B, AL TC5 −25 % / −50 % and −28 % / −52 % (worse: P3a–TC5 ε 1.85 vs P3a–TC3 1.18 kJ/mol strengthens amide–apolar contacts within the chain); P5 + TC5 −11 % / −22 % and −22 % / −44 %; deliberately over-polar bracket (P6, TN3) +1 % / +1 % and −4 % / −10 %. Bonded JSD unchanged within ±0.03. So the PVP collapse is mostly bead types, not the mapping or the missing dihedrals, and C4 stays ahead of C6 under every type set. Rg alone cannot pick types (the over-polar set matches it): a retype verb needs a type signal such as fragment octanol/water partitioning. Runs and scripts in the scratchpad, not the repo. | done |
| 2026-12-16 | **Bead-type hints + `retype` op (`agent/bead_types.py`).** Per role of a mid-chain monomer: map atom names onto the stored SMILES (isomorphism over the heavy-atom bonds), cut the bead's fragment and cap it with H, predict ΔG water→octanol = RT ln10 · Crippen logP (300 K), and list the closest Martini 3 types of the bead's size (values from the Martini 3 SI, as in Auto-MartiniM3; H-bond labels from the parent molecule, ignoring H's that only cap the link to the next monomer). Checks: PS rings TC5 (= Polyply), PEO SN3a (Polyply SN3r), PSBMA charged groups Q1. A `retype` op sets a role's type in every monomer; the loop keeps it without re-scoring (types do not enter the projection). Optional RDKit dependency. Also: a reassign to the same role is now rejected (Ergo repeated one such no-op 8 times). PVP with all four models, bonds on, 2 restarts: Haiku 2/2, Opus 2/2, Sonnet 1/2 reach 0.1696, Ergo 0/2 (one reply hit the token limit, one repeated the no-op); only Opus retyped, and only to fix size prefixes (SP3a→P3a, SC3→TC3) — the hints' own pick, since Crippen puts the amide fragment at −3.7 kJ/mol (P3a). That is the type set the CG test showed collapses (Rg −22 %); P5 did better. So the machinery works but the signal is too weak for amides: next is a better logP source (measured values for common fragments, or ALOGPS as Auto-MartiniM3 uses). 134 tests. | done |
| 2026-12-16 | **Measured log P for the type hints; agent-chosen PVP types in CG.** `MEASURED_LOGP` holds 28 fragments (all fragments our mappings and their neighbours produce, plus common ones for PP/PLA): Hansch, Leo & Hoekman 1995 via PubChem (acetaldehyde EPA TSCATS, ethyl formate Hansch & Leo Log P Database), each with its CID; used before Crippen, and each hint names its source. Aromatic ring beads get the ring's log P divided by the beads sharing it (PS rings TC5 = Polyply). Hints now: PVP amide P6a/P5a (C4 mapping, acetamide) or P4a (C6, N-methylformamide), was P3a; but alkyl beads read more apolar (ethane TC1, propane SC1) and H-capped polar groups more polar (PEO ether → ethanol, PMMA ester → methyl formate, P1a vs Polyply SN4a). PVP rerun (4 models, bonds, 2 restarts): reach 0.1696 Opus 2/2, Sonnet 2/2, Ergo 1/2, Haiku 0/2; Opus and Ergo retyped (Sonnet and Haiku never do): TC1/P4a/TC1 (Ergo), TC2/P4a/TC3 and TC2/P5a/TC2 (Opus), all on the C6 mapping. CG 100 ns, Rg / Ree vs AA: −27 % / −55 %, −20 % / −38 %, −22 % / −46 % — none beats the hand-set amide-P5 + TC3 (−14 % / −31 %): the more apolar backbone and ring beads undo the polar amide. Polyply's own M3 vinyl backbones (PMA, PS) are TC3, so H-capping inflates alkyl hydrophobicity (each cap adds an H the chain lacks); a cap correction, calibrated against the Polyply M3 library types, is the next step. 135 tests. | done |
| 2026-12-16 | **Cap correction for the type hints, fitted on Polyply's M3 library; PVP check.** Each H the capped fragment has but the chain lacks is counted (H on C: apolar surface the chain lacks, subtract; H on N/O: an O-H/N-H it lacks, add back), one size for both. Test set `POLYPLY_M3_LIBRARY`: the 11 beads of PE, PMA, PMMA, PS, PEO, PVA written on their capped repeat units. Mean |hint − library value| 2.0 kJ/mol uncorrected, minimum 1.4 at 1.2 kJ/mol per cap (1.0 without PE, whose C1 is a convention, −4.9); vinyl backbones now TC3 (PS, PMA, −0.2) and SC3 (PMMA, +0.5), PEO exact; still off: methyl ester −2.2 (SN4a), PVA +2.5, PS rings edge to TC6 (TC5 second). `CAP_CORRECTION = 1.2`. PVP hints: C6 mapping TC3/P5a/TC2, C4 mapping TC3/P4a/TC2. CG 100 ns, Rg / Ree vs AA: C6 −19 % / −40 % (original types −22 %, agent picks −20 to −27 %, hand amide P5 −14 %); C4 −15 % / −27 % (original −15 %, hand P5 −9 %). So types matched to partitioning do not cure PVP's collapse; only an amide more polar than its partitioning (P5, −9.1 kJ/mol vs acetamide −7.2) helps, which points at what types cannot fix (backbone angles, no dihedrals). 136 tests. | done |
| 2026-12-17 | **PVP collapse is not bonded either.** Backbone (B beads) in AA projection vs CG, C4 mapping with corrected-hint types: angle 141° ± 19 vs 132° ± 13 (the term's θ0 is 138°: other forces close it), trans dihedrals 0.20 vs 0.31, R(i,i+2) −2 %, R(i,i+4) −4 %, R(i,i+8) −13 %: locally right, folds back at longer range. AA dihedrals are skewed (peak +100°) by tacticity and slow sampling of one 20-mer, so the fitted dihedral was symmetrised (3 cosine terms, Boltzmann-inverted). CG 100 ns, Rg / Ree vs AA: baseline −15 % / −27 %; θ0 +9° (CG angle 136°) −13 % / −28 %; dihedral −16 % / −30 % (58 ns); both −14 % / −29 % (27 ns). The dihedral runs need restricted-bending angles (type 10) or they blow up at 2–4 ns, and still crash later (LINCS) at 20 fs. The dihedral matches the AA trans fraction (0.22) yet Rg does not move: the remaining collapse is long-range, so nonbonded balance or the AA reference (one chain, slow sampling), not bonded terms. No pipeline change. | done |
| 2026-12-17 | **PVP polarity scan: no standard type set reaches the AA size.** C4 mapping, from the corrected-hint types TC3/P4a/TC2 (Rg −15 %), CG 100 ns, Rg / Ree vs AA: TC4/P5a/TC3 −11 % / −23 %; TC5/P6a/TC4 −17 % / −33 %; TC6/P6a/TC5 −15 % / −29 %; TN1/P6a/TC6 −12 % / −24 %; amide only TC3/P6a/TC2 −11 % / −20 % (earlier hand-set P5/TC3 −9 % / −20 %). Not monotonic: in Martini 3 a more polar apolar bead also binds the amide harder (TC3–P6a 0.98 vs TC5–P6a 1.45 kJ/mol), and the amide binds itself almost as well as water (P6a self 4.48, with W 4.52), so polar amides stick to each other. Floor about −10 % in Rg; bonded fixes did not help either. What remains is the AA reference (one 20-mer, slow sampling) or Martini 3's water balance for amides; no pipeline change. | done |
| —          | **#1 Stage**: AA reference data delivered (PEO-20 200 ns + PSBMA-20 500 ns) | done (2026-07-07) |
| —          | **#1 Stage**: 8-polymer benchmark from Seonghan (`docs/TEST_SET.md`) — PEO/PP/PMMA/PLA/PS/PVP/PSBMA/PNOMA @ N=20, 200 ns | in progress — 7 of 8 in repo (PP/PLA/PS/PVP/PMMA added 2026-12-14); PNOMA not yet |
| —          | **#1 Stage**: sampling-sufficiency check                   | not started |
| —          | **#2 Process**: classifier + dispatcher (`classify.py`, `dispatch.py`) — small-molecule cold-start | deferred (out of headline scope) |
| —          | **#2 Process**: Martini Mapper interactive-CLI wrapper — small-molecule backend | deferred (out of headline scope) |
| —          | **#2 Process**: cold-start fallback chain (BRICS + naive) — small-molecule | deferred (out of headline scope) |
| —          | **#2 Process**: Martini 3 fragment→type lookup — small-molecule cold-start | deferred (out of headline scope) |
| —          | **#3 Evaluation**: AA→CG projector (`project.py`)          | done (2026-06-09, extended 2026-06-30) |
| —          | **#3 Evaluation**: scorer (`score.py`) — bonds + angles via Polyply `.itp` target | done (2026-06-30) |
| —          | **#3 Evaluation**: Martini-rule checks — 2–4 heavy atoms per bead, R/S/T sizing, charge/Q-type, bead-count, functional-group integrity (`agent/rules.py`) | done (2026-07-24; 2-heavy floor added 2026-12-14); FG-integrity via per-molecule atom sets (RDKit SMARTS generic version deferred) |
| —          | **#4 Loop**: agentic-vs-deterministic ablation (`agent/ablation.py`) | done (2026-07-24) |
| —          | **#3 Evaluation**: recover+rank validation harness (perturb known-good mapping → R² drops → loop recovers) | done (2026-07-24) |
| —          | **#4 Loop**: mapping-edit verbs (`repair.py`) + Gaussianity-objective evaluator (`evaluate.py`) | done (2026-07-14, LLM-in-the-loop) |
| —          | **#4 Loop**: SWE-agent-style controller (`agent/loop.py`) — verb action space + evaluate feedback + hill-climb-from-best + rules-as-constraints + budget/plateau/submit + best-of-N restarts + LLM policy for any OpenAI-compatible endpoint | done (2026-07-24; endpoints 2026-12-14) |
| —          | **#4 Loop**: model comparison — 10 LLMs across 3 vendors + local models; atom-bond observation (RESULTS R5) | done (2026-12-14) |
| —          | **#4 Loop**: MCP server + skill packaging (portability/dissemination layer) | not started |
| —          | **#4 Loop**: portability demo — same tools via Pi / OpenCode / Claude Code | not started |
| —          | **Benchmark**: run rank/recover/repair across the 8-polymer test set — PMMA (library ground truth), PS (catch the provisional model), + novel & charged cases | in progress — PMMA and PS mappings built (2026-12-15); rank needs valid damages; PP/PLA/PVP need a cold start |
| —          | **Write-up**: sim-free agentic QA/repair of Martini 3 polymer mappings | not started |

---

## What we can do without AA data

#1 is gating, but #2 and #3 can advance in parallel without it:

- **#2** is structure-only — classifier, dispatcher, two-backend wrapper for AutoMARTINI3 + Martini Mapper, BRICS fallback. PDMAEMA cold-start divergence (the two backends disagree on bead types) can be captured as a fixture without any AA trajectory.
- **#3 scorer** can be built against synthetic harmonic CG systems (project a known-good model, assert Gaussian-fit RMSE ≈ 0, rules clean). The projector half *does* need AA data for any non-trivial test.
- **#4** glues #2 and #3 together; once both have minimal versions running, the QA-repair loop can be wired and exercised on synthetic-AA + the PDMAEMA disagreement fixture.

Net: AA data unblocks the projector and the demonstration, but does not block the rest of the architecture.

---

## Background — email chain and key findings

The April 2026 email chain (Walker / Kim / Ding / Carrillo) seeded the plan. Two findings from Phase 0 reproduction altered the original premise:

1. **Chris's failure cases were on `auto_martini` (M2), not `auto_martiniM3`.** His PSBMA stall and PMETAC mis-sizing came from the older Bereau & Kremer tool. On the M3 fork: PSBMA converges in ~5 s with a rule-compliant mapping; PMETAC fails differently (disconnected-fragment intermediates). Implication: the PSBMA-stall fallback is deprioritized; the PMETAC disconnected-fragment crash is the new headline repair target.
2. **`--fpred` is mandatory** in our wrapper. ALOGPS fragment lookup fails on charged / exotic fragments otherwise.

Reference paper from Carrillo (not yet read): https://doi.org/10.1021/acs.jcim.5c02903 (J. Chem. Inf. Model., 2026).

Reproduction notes: `tests/fixtures/README.md`. Email source: `reference/email_chain.md`. Polyply worked example: `reference/polyply_PEO20/`.

---

## Open questions

- How to encode Martini 3 bead-selection rules so an LLM can reason over them — lookup table, rule prose, or example library?
- Charged groups (Qd / Qa, ammonium / sulfonate): single bead vs split? PSBMA is the canonical case; chemistry sign-off from Chris / Seonghan still pending.
- Polymers: monomer-only mapping sufficient, or is a dimer / trimer reference required for the dispatcher to do its job?
- Confidence scoring: how does the agent communicate "sketchy" vs "solid" mappings to a downstream user?
- Which model to recommend for users without a commercial subscription — the CNMS ZGX models are the practical options; Gemma 4 31B did best on repair (3/3), Nemotron 3 Super worst (0/3), gpt-oss-120b 2/5 (R5).
- Are other objective loopholes left? The 2-heavy floor closed one-atom gaming; functional-group splitting still needs the per-molecule FG rule (greedy still exploits it), which has no generic version yet.

## Risks

- **AA sampling adequacy** — under-converged trajectories look spuriously non-Gaussian. The sampling-sufficiency check in #1 is non-negotiable before #3 trusts its own output.
- **`--fpred` always-on** — default it in our wrapper; never expose as optional.
- **Polyply input contract drift** — monomer `.itp` shape differs from free-molecule `.itp`; verify on the PEO20 fixture before relying on pass-through.
- **Backend stalls / crashes** — hard subprocess timeout + fragment-and-assemble fallback non-negotiable in the dispatcher.
