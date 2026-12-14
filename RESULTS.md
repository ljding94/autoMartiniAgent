# Results notebook — evidence for the paper

A running log of paper-worthy findings as we build. This is the source of truth
for [`result_note.html`](result_note.html) (generated via
`python scripts/build_result_note.py`). Add an entry whenever a result lands.

Each entry: the **claim** (one line, paper-ready), the **figure(s)**, the key
**numbers**, the **finding**, and **for the paper** (where/how it's used).

**Scope so far**: PSBMA-20 (zwitterionic methacrylate; 6 beads/monomer; 25 001 AA
frames). Everything is **simulation-free** — we project the *existing* AA trajectory
through the mapping; no AA or CG simulation is run.

## R1 · The agent autonomously repairs a CG mapping
- **Claim**: Given only a simulation-free Gaussianity objective and a curated action space, an LLM agent autonomously discovers a chemically-motivated mapping repair.
- **Figure**: derived/PSBMA20/repair/bond_hists_compare.pdf
- **Figure**: derived/PSBMA20/repair/angle_hists_compare.pdf
- **Numbers**: objective `0.0400 → 0.0352` (−12 %, full 25 001 frames). `Q1-TP2a` bond R² 0.892→0.996; the bimodal `SC1-Q1-TP2a` angle 0.840→0.894. Every bead stays ≤4 heavy (rule-valid).
- **Finding**: opus-4.8 (via OpenRouter), reasoning explicitly about re-centering the ammonium charge on N⁺, proposes the coupled edit `C6→ester + C9→ammonium` — the same repair we had found by hand. Found reliably with best-of-3.
- **For the paper**: the headline "the method works" result. The model's reasoning trace (re-centring the charge) is worth quoting verbatim.

## R2 · The objective orders mappings by quality (rank)
- **Claim**: AA-projected bonded-distribution Gaussianity is a valid mapping-quality signal — it degrades monotonically as a good mapping is chemically degraded.
- **Figure**: derived/PSBMA20/rank_validation.pdf
- **Numbers**: good mapping `0.0417`; random-scramble severity ×{1,2,4,8} means `0.058 / 0.067 / 0.118 / 0.194` (monotonic); every functional-group split scores worse (split_ammonium +0.067, split_sulfonate +0.048); 34/36 perturbations worse than the good mapping.
- **Finding**: perturbing the good mapping (named functional-group splits + a random-scramble ladder, fixed bead count) monotonically raises the objective.
- **For the paper**: validation figure 1 — answers the reviewer's core objection, "is the objective a valid target?", using the good mapping as a relative ground truth (no simulation).

## R3 · The agent recovers damaged mappings (recover)
- **Claim**: The objective does not just *rank* mappings — it *guides* the agent back to good ones from deliberate damage.
- **Figure**: derived/PSBMA20/recover_validation.pdf
- **Numbers**: mean **107 %** of the degradation gap closed; every functional-group split recovered; 3/4 over-recover to the W2 optimum; grouping match 77–85 %.
- **Finding**: degrade the good mapping (functional-group split), run the loop, and it climbs back — often past the good baseline to the W2 optimum.
- **For the paper**: validation figure 2 — "the objective's landscape leads to good mappings." Pairs with R2 to complete the sim-free validation.

## R4 · Chemical reasoning keeps the search honest (ablation)
- **Claim**: The Gaussianity objective is *exploitable*; the LLM's chemical reasoning supplies validity that a blind optimizer needs explicit rules to match.
- **Figure**: derived/PSBMA20/ablation.pdf
- **Numbers**: greedy (objective-only) `0.0217` but **INVALID** (splits the sulfonate); greedy (chem-constrained) `0.0417`, **stuck**; LLM (no FG rule) `0.0370`, **valid**, **8 evals** (vs greedy's 79).
- **Finding**: steepest-ascent single-move greedy games the objective by splitting the sulfonate (S in one bead, its three O's in another) — chemically nonsensical. Constrained by functional-group integrity it can't improve at all. The LLM finds the valid W2 repair *without being given the FG rule*, and far more evaluation-efficiently.
- **For the paper**: the "why an LLM, not a hill-climber" figure — three wins at once (validity for free, capability, efficiency) plus a cautionary result that pure objective optimization is exploitable (this motivated the rule checker).

## R5 · Model choice: a local model finds the repair once it sees the atom bonds
- **Claim**: The repair does not need a frontier model. A locally hosted model (ORNL's Ergo, served by vLLM, with thinking off) finds the same coupled PSBMA repair as Claude, but only once the observation lists the monomer's heavy-atom bonds. Without them it proposes plausible single-atom edits and misses the repair.
- **Setup**: `agent.loop` on PSBMA-20, frame stride 25 (1001 frames), temperature 0.6, up to 12 steps, `--cg-struct` for hydrogen carry. Ergo via an OpenAI-compatible endpoint, `tool_choice: "required"`, `chat_template_kwargs.enable_thinking=false` (PR #7). The bond line is what `--show-atom-bonds` now adds: heavy-atom pairs whose median distance over 200 trajectory frames is under 0.17 nm (0.19 nm when S is involved), plus the backbone links to the neighbouring monomers. It reproduces PSBMA's chemistry (C5–C6, N–C6, N–C9, S–C11 …); a single frame does not, because strained 1-3 contacts can fall under the cutoff. Runs 2026-12-14, from a script outside the repo with the same logic.
- **Numbers**: Repair (Claude opus-4.8 in R1: `0.0417 → 0.0370`), restarts that reached `0.0370`: paper settings (stop after 4 non-improving edits) **0 / 3**, and 0 / 3 in an earlier run; longer budget (stop after 8) **1 / 5**, found at step 9; **+ atom bonds 3 / 5, found at step 3 every time**; + atom bonds + a written plan before each forced tool call 2 / 5, at step 2. Every hit is exactly Claude's edit, C6 → ester bead plus C9 → ammonium bead (`0.03698`). Under paper settings all 12 scored edits were worse (`0.0437`–`0.1300`); the closest were C6 → ester alone `0.0523` and C6 → ester + C5 → ammonium `0.0472`. Recover (R3's perturbations and budget), share of the degradation gap closed for split sulfonate / split ammonium / split ester O-CH₂ / mislabelled backbone: Ergo, paper settings 100 / 52 / 100 / 0 % (mean **63 %**); Ergo, atom bonds + plan 110 / 100 / 167 / 0 % (mean **94 %**); Claude (R3) 110 / 107 / 77 / 134 % (mean 107 %). With a longer budget (12 steps, stop after 8) the same Ergo setup reached 88 %, within noise of 94 % at 2 restarts.
- **Finding**: Without the bonds, the model has to infer the molecule's connectivity from atom names. With thinking on, Ergo spent all of 1 500–16 000 tokens doing that and never called a tool (`finish_reason: length`); with thinking off, it guessed. Given the bond list, its written plans give Claude's reasoning: C6 alone made things worse, so re-centre the Q1 bead on N with a coupled swap that keeps both beads at ≤ 4 heavy atoms. It then found the pair on the next step. With bonds and thinking on, it also finished and called the right first edit (C6 → ester), but took 7 minutes per step, too slow to use. The stopping rule matters too: in the budget-only hit, the repair came at step 9, two steps after the paper's rule would have stopped the run. Ergo never undid the mislabelled backbone (C2 moved into the carbonyl bead) under any setting; that is the remaining gap to Claude. A first run also exposed a policy failure (a restart spent all 12 steps on empty `edit_mapping` calls copied from its own history); PR #7 re-asks within the step and keeps failed replies out of the conversation.
- **For the paper**: The method transfers to a local model when the observation carries the connectivity, which the AA trajectory already provides. This strengthens R4: the chemical reasoning is the model's, but it needs the structure, not just atom names. Report `--show-atom-bonds`, the model, endpoint settings and date (each `trajectory.json` records the policy). Caveats: one molecule; best of 5 and best of 2, so hit rates are rough; Claude has not been rerun with the bonds, so whether they help it too is untested. The plan-then-act variant is not in the repo, since the bonds alone did as well.

## Methods notes (rigor — for the Methods section)
- **PBC projection fix**: computing each bead's COM on raw coordinates collapses beads whose atoms straddle the periodic boundary → spurious ~2.5 nm "bonds" and a fake ~10° angle peak (hit 52.5 % of PSBMA frames). Fixed with a minimum-image unwrap (`minimize_vectors`) before the mass-weighted average. Essential caveat for anyone projecting AA→CG.
- **Goodness-of-fit = R² in density space**: RMSE is not comparable across terms (scales with peak density); KL / JS / cross-entropy *invert* vs. visual fit quality (dominated by ε-clipped tail bins). R² weights every bin's residual equally, so it tracks the eye and the physics.
- **Simulation-free**: the method never runs AA or CG simulations — it only projects existing AA trajectories through the candidate mapping. This is both a scope boundary and a selling point.
