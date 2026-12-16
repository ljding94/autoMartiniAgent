# autoMartiniAgent

An agent-driven workflow that turns an **all-atom (AA) simulation** of a
molecule into a **Martini 3 coarse-grained (CG) mapping** — i.e. which
AA atoms get grouped into which CG bead, and what bead type each one is.

The deliverable is the mapping itself plus a score report — we do not
run CG simulations. Validation is in-the-loop: project the AA trajectory
through a proposed mapping, look at the resulting bead–bead distance
and angle distributions, and adjust the mapping until they look like
clean Martini ones.

## The pipeline (four ingredients)

```
  #1 Stage              #2 Process            #3 Evaluation         #4 Agent loop
  -----------           -----------           -----------           -----------
  AA trajectory   ───▶  initial CG     ───▶  project AA      ───▶  score report
  + structure          mapping guess         through mapping       drives mapping
                       (Polyply for           → CG trajectory       repair, until
                        polymers,             → bond/angle          a target score
                        AutoMARTINI3 +        distributions         or budget hit
                        Martini Mapper        → Gaussian-fit
                        for small mols)       R² + Martini
                                              rule check
```

See [`PROGRESS.md`](PROGRESS.md) for the full plan and status log.

## What works today

| ingredient | what's built | path |
|---|---|---|
| #1 Stage | AA PEO-20 reference data (CHARMM36, TIP3P, **NAMD 200 ns @ 100 ps → 2000 frames**) | `reference/peo20_solu/namd/` |
| #1 Stage | AA PSBMA-20mer reference data (**500 ns @ 20 ps → 25 001 frames**, zwitterionic methacrylate) | `reference/PSBMA_20mer/` |
| #1 Stage | AA PP, PLA, PS, PVP, PMMA 20-mers (benchmark set from `docs/TEST_SET.md`; 200 ns, 2000 frames each; mappings so far for PMMA, PS and a cold-start PVP) | `reference/{pp,pla,ps,pvp,pmma}/`, `reference/AA_REFERENCE_STRUCTURES.md` |
| #2 Process | Polyply CG topology for PEO-20 (20 × SN3r) + canonical AA→CG mapping | `reference/polyply_PEO20/` |
| #2 Process | Auto-martiniM3 CG topology + AA→CG mapping tiled to PSBMA-20mer (120 beads: SC1 / TN5a / TP2a / Q1± / SC1 / Q1± per monomer + inter-monomer backbone bonds) | `reference/PSBMA_20mer/PSBMA20.itp`, `PSBMA20_mapping.json` |
| #2 Process | PMMA-20 and PS-20 mappings + topologies from Polyply's Martini 3 library (bead-level models; atom-level assignment derived from the chemistry, see the script's docstring) | `scripts/build_library_polymer_mapping.py`, `reference/{pmma,ps}/` |
| #2 Process | mapping + topology regenerators | `scripts/build_peo20_mapping.py`, `scripts/build_psbma20_mapping.py`, `scripts/build_psbma20_itp.py` |
| **#3 Evaluation** | **AA→CG trajectory projector** (library API + CLI; accepts a list/glob of trajectory files) | `agent/project.py` |
| **#3 Evaluation** | **CG mapping scorer** — bonds grouped by `(b0, kb)`, angles by `(θ0, kₐ)`, per-group Gaussian fit scored by **R²** (density-space, tracks visual/physical fit quality) + Δ vs target, multi-panel PDFs + JSON. Only **bonded** angles (vertex bonded to both arms) are scored; an always-on **angle-coverage audit** flags bonded angles the itp omits, and `--all-bonded-angles` measures every one of them. `--group-by role` (on every CLI) also splits terms by each bead's position in its monomer, so distinct bonds or angles that share parameters or bead types are not pooled | `agent/score.py` |
| **#4 Loop** | **Mapping-edit verbs** — `reassign_atoms` / `merge_beads` / `split_bead` on a `MappingState` (re-derive masses + heavy counts, maintain the bead-bond graph, emit a parameter-free `.itp`) | `agent/repair.py` |
| **#4 Loop** | **Repair evaluator** — project → score → scalar **Gaussianity objective** `mean(1−R²)` over all bonds + all bonded angles (target-free); content-hash cached, `frame_stride` for fast interactive eval. Driver mode is **LLM-in-the-loop**: the agent reads the report, proposes an edit, re-evaluates | `agent/evaluate.py` |
| **#3 Evaluation** | **Martini rule checker** — 2 to 4 heavy atoms per bead, charge only on Q-type beads, R/S/T size-class labels, bead-count plausibility, functional-group integrity (PSBMA sulfonate/ammonium); its error subset is the loop's hard constraint | `agent/rules.py` |
| **#4 Loop** | **Autonomous loop** (SWE-agent style) — the LLM proposes edits as tool calls, the loop scores them, keeps the best valid mapping, feeds rule rejections back, and stops on budget, plateau or `submit`; best-of-N restarts; full trajectory log. Works with any OpenAI-compatible LLM endpoint | `agent/loop.py` |
| **#4 Loop** | **Validation** — `rank` (score every rule-valid mapping a few atom moves from a good one, and named damages, against it) and `recover` (damage it, let the loop climb back) | `agent/validate.py` |
| **#4 Loop** | **Ablation** — greedy (objective-only vs. chemistry-constrained) vs. the LLM agent on the same action space | `agent/ablation.py` |
| results | findings log for the paper (R1–R5) and its rendered notebook | `RESULTS.md`, `result_note.html` |
| tests | projector, scorer, repair verbs, rules, loop, LLM policy and endpoint config, validation, ablation, the PMMA/PS mappings, per-role grouping, connected beads, neighbour enumeration, the PEO mapping's bonds, cross-monomer moves, the PVP cold start, monomer SMILES, bead-type hints and retype (136 tests) | `tests/` |

What's **not** built yet: the molecule classifier and cold-start backend
dispatcher (#2), mappings for PP and PLA (no library model; they need a cold start, as PVP got), generic
functional-group detection (the FG rule names PSBMA's atoms; SMARTS/RDKit is a
TODO), and the MCP + skill packaging (portability layer). See
[`PROGRESS.md`](PROGRESS.md) for the plan and status log, and
[`RESULTS.md`](RESULTS.md) for the findings so far.

## Install

```sh
pip install -r requirements.txt   # MDAnalysis, mdtraj, numpy, scipy, matplotlib, requests, pytest
```

That covers the projector, scorer, loop and tests. The cold-start mappers
(AutoMARTINI3, Polyply, RDKit) are only needed to regenerate initial mappings; the
`autom3` conda environment below has them.

## Try it (PEO-20, end-to-end)

Set up:

```sh
conda activate autom3      # env where autoMartini3, MDAnalysis, polyply live
```

Regenerate the AA→CG mapping from the two `.itp` files:

```sh
python scripts/build_peo20_mapping.py
# → reference/polyply_PEO20/PEO20_mapping.json   (canonical, atom-index keyed)
# → reference/polyply_PEO20/PEO20.map            (Martini-style mirror)
```

Sanity-check it on a single frame:

```sh
python scripts/check_peo20_mapping.py
# prints per-bead masses + 1-2 bond and 1-2-3 angle stats
```

Project the full AA trajectory (200 NAMD segments → 2000 CG frames) through the mapping:

```sh
python -m agent.project \
  --aa-top   reference/peo20_solu/namd/step3_input.psf \
  --aa-traj  'reference/peo20_solu/namd/step5_*.dcd' \
  --mapping  reference/polyply_PEO20/PEO20_mapping.json \
  --out-dir  derived/PEO20_solu
# → derived/PEO20_solu/PEO20_cg.xtc   (2000-frame CG trajectory)
# → derived/PEO20_solu/PEO20_cg.gro   (single-frame CG reference structure)
```

Score the mapping (Gaussian fit + Δ vs Polyply target):

```sh
python -m agent.score \
  --itp        reference/polyply_PEO20/PEO20.itp \
  --cg-struct  derived/PEO20_solu/PEO20_cg.gro \
  --cg-traj    derived/PEO20_solu/PEO20_cg.xtc \
  --out-dir    derived/PEO20_solu
# → derived/PEO20_solu/score_report.json   (includes an `angle_coverage` audit)
# → derived/PEO20_solu/bond_hists.pdf
# → derived/PEO20_solu/angle_hists.pdf
```

Every run prints an **angle-coverage** line — which consecutive-bond angle
types the topology has vs. which the `.itp` actually defines as harmonic terms —
so bonded angles missing from the force field surface automatically. To measure
the distributions of *all* bonded angles (including the ones the `.itp` omits),
add `--all-bonded-angles`; it writes `score_report_all_angles.json` and
`*_all_angles.pdf` alongside (leaving the canonical report untouched), reporting
each angle's fitted μ/σ/R² and a Δ-vs-target only where the `.itp` supplies one.

## Repair the mapping (agent loop, #4)

The loop's objective is a single **target-free Gaussianity error** — how far the
AA-projected distributions are from single Gaussians, averaged over every bond and
every bonded angle:

```
error = mean over (all bonds + all bonded angles) of (1 − R²_fit)      # 0 = ideal
```

Evaluate any mapping's error directly (use `--frame-stride` for a fast, lower-res
pass while iterating):

```sh
python -m agent.evaluate \
  --mapping reference/PSBMA_20mer/PSBMA20_mapping.json \
  --itp     reference/PSBMA_20mer/PSBMA20.itp \
  --aa-top  reference/PSBMA_20mer/PSBMA_20mer_no_water.gro \
  --aa-traj reference/PSBMA_20mer/PSBMA_20mer_no_water_skip10.xtc \
  --frame-stride 25
# objective (mean 1-R^2) = 0.0417 ... worst: SC1-Q1-TP2a, Q1-TP2a, ...
```

The agent then edits the mapping with the `agent.repair` verbs (`reassign_atoms`,
`merge_beads`, `split_bead`) and re-evaluates, keeping edits that lower the error.
Every edit is tiled across all monomers. A reassign can also send atoms to a bead of the
next or previous monomer (`monomer_offset` ±1), which shifts bead boundaries along the
backbone; for a one-bead-per-monomer mapping such as PEO that is the only possible move,
so neighbour enumeration and the greedy baseline turn it on there by default.
The observation also shows the monomer's SMILES (the hydrogen-capped repeat unit stored in
the mapping JSON), since the AA atom names alone do not say how a ring is connected.
With RDKit installed it also shows bead-type hints (`agent/bead_types.py`): each bead's
fragment, its water→octanol transfer free energy (measured log P for 28 common fragments,
Hansch/Leo via PubChem, else a Crippen estimate; aromatic ring beads get their share of the
ring) and the closest Martini 3 types (Souza et al. 2021 SI values); a `retype` op sets a
role's type in every monomer without changing the objective. A per-cap correction (1.2 kJ/mol
per H added at a cut, fitted against Polyply's Martini 3 library types) removes most of the
bias from capping: mean error vs the library 2.0 → 1.4 kJ/mol, vinyl backbones TC3/SC3.
Worked example on **PSBMA-20** (full 25 001 frames): shifting each sidechain's bead
windows one carbon — ester → `-O-CH₂-CH₂-`, ammonium → `N⁺(CH₃)₂-CH₂`, propyl → `CC`
— re-centers the Q1 charge on N⁺ and drops the error **0.0400 → 0.0352 (−12 %)**
(the broad `Q1-TP2a` bond R² 0.892→0.996, the bimodal `SC1-Q1-TP2a` angle
0.840→0.894), while keeping every bead ≤ 4 heavy atoms. The repaired mapping, its
itp, before/after PDFs and a provenance log land in `derived/PSBMA20/repair/`.
(The *unconstrained* optimum reaches −19 % but needs a 5-heavy bead — the
Gaussianity-vs-Martini-sizing tension that the rule checker now arbitrates.)

The rule checker (`agent/rules.py`) keeps every bead at **2 to 4 heavy atoms**.
The floor matters as much as the cap: the objective also rewards splitting into
one-atom beads, which some LLMs did until the rule was stated (RESULTS.md, R5).
The loop also rejects any edit that splits a functional group across beads (for
PSBMA: the sulfonate and the ammonium core; for PMMA: the ester), which one local
model did when the rule was only stated in the prompt, and any bead whose heavy
atoms are not bonded into one fragment. That check uses the heavy-atom bonds stored
in the mapping JSON (`scripts/add_heavy_atom_bonds.py`). Other molecules have no
functional-group table yet.

Run the autonomous loop (the LLM proposes the edits; see the next section for
choosing a model):

```sh
python -m agent.loop \
  --mapping   reference/PSBMA_20mer/PSBMA20_mapping.json \
  --itp       reference/PSBMA_20mer/PSBMA20.itp \
  --aa-top    reference/PSBMA_20mer/PSBMA_20mer_no_water.gro \
  --aa-traj   reference/PSBMA_20mer/PSBMA_20mer_no_water_skip10.xtc \
  --cg-struct reference/PSBMA_20mer/PSBMA_20mer_no_water.gro \
  --frame-stride 25 --restarts 3 --show-atom-bonds
```

`--policy scripted --scripted-ops examples/psbma_w2_ops.json` replays a fixed
edit list instead of calling an LLM (see [`examples/`](examples/README.md)).
`python -m agent.validate rank|recover` and `python -m agent.ablation` take the
same inputs.

### Choosing the LLM (any OpenAI-compatible endpoint)

The LLM policy speaks the OpenAI chat/tool-calling protocol, so `agent.loop`,
`agent.validate recover` and `agent.ablation` run against OpenRouter (the default,
needs `$OPENROUTER_API_KEY`), OpenAI, or a self-hosted vLLM / LiteLLM / SGLang
server. The endpoint must support **tool calling**.

Keep your endpoint settings in a JSON file (copy
[`examples/llm_config.example.json`](examples/llm_config.example.json); files named
`llm_config*.json` are git-ignored so internal hostnames stay out of the repo) and
pass it with `--llm-config`, or set `AUTOMARTINI_LLM_CONFIG` once:

```sh
export AUTOMARTINI_LLM_CONFIG=~/llm_config.json
python -m agent.loop --mapping ... --itp ... --aa-top ... --aa-traj ...
```

| key / flag | meaning |
|---|---|
| `model` / `--model` | model id on that server |
| `base_url` / `--base-url` | e.g. `http://host:8000/v1` (default `$OPENAI_BASE_URL`, else OpenRouter) |
| `api_key_env` / `--api-key-env` | env var holding the key; falls back to `$OPENAI_API_KEY`; self-hosted endpoints may be keyless |
| `tool_choice` / `--tool-choice` | `auto` (default) or `required` — forces a tool call every turn (`submit` is a tool, so the agent can still stop) |
| `extra_body` / `--extra-body` | JSON merged into every request, for server-specific options |
| `--no-thinking` | shortcut for `extra_body.chat_template_kwargs.enable_thinking = false` |
| `max_tokens`, `timeout`, `temperature`, `max_retries` | per-reply token cap, seconds per request (default 600 — shared clusters can queue for minutes), sampling temperature, re-asks when a reply has no tool call |

Precedence: built-in default < the command's default < config file < CLI flag.

**Reasoning models on vLLM.** Some reasoning models think until they hit
`max_tokens` on this task and never call a tool (`finish_reason: length`); the
policy re-asks, then stops the run with that reason in the log. If you see this,
use `"tool_choice": "required"` plus `--no-thinking` — with thinking off, vLLM
constrains the reply to a valid tool call. The model's rationale still lands in
each edit's `thought` field.

**Show the atom bonds to smaller models.** `--show-atom-bonds` (on `agent.loop`,
`agent.validate recover` and `agent.ablation`) adds one line to every observation
listing a monomer's heavy-atom bonds, inferred from median distances over the AA
trajectory. Without it the model must work out the molecule's connectivity from
atom names. On PSBMA, the bonds took two local models from 1/5 to 3/5 (Ergo) and
from 0/5 to 2/5 (gpt-oss-120b) restarts that found the repair, while commercial
models found it either way (see RESULTS.md, R5). Also give local models room:
`--plateau-k 8 --restarts 5`. The option is off by default so the paper's Claude
results reproduce unchanged.

Every loop trajectory records the policy it ran with (`policy` in
`trajectory.json`: model, endpoint, tool_choice, extra_body — never the key), so
results from different models stay attributable.

Run the tests:

```sh
python -m pytest tests/ -v
```

## What the mapping artifact looks like

`PEO20_mapping.json` is the source of truth — atom-index keyed, easy for
the projector to consume:

```jsonc
{
  "molecule": "PEO20",
  "weighting": "mass",
  "beads": [
    {
      "bead_id": 1,
      "bead_name": "EC",
      "bead_type": "SN3r",
      "aa_residue": 1,
      "atom_indices": [1, 2, 3, 4, 5, 6, 7, 8],
      "atom_names": ["O1", "HO1", "C1", "H11", "H13", "C2", "H21", "H23"],
      "aa_mass_sum": 45.061,
      "comment": "HO terminus"
    },
    // ... 18 more mid-chain ether monomers ...
    { "bead_id": 20, "comment": "CH3 terminus", ... }
  ]
}
```

`PEO20.map` is the same mapping in Martini-style format (atom-name per
residue) for human inspection.

## First numbers

Goodness of fit is **R²** of a single-Gaussian fit to each term's histogram, in
density space (1 = a perfect Gaussian). It replaced RMSE and cross-entropy, which
were not comparable across terms or ran opposite to visual fit quality (see the
methods notes in [`RESULTS.md`](RESULTS.md)). Δ is the fitted mean minus the
`.itp` target. Numbers from `derived/*/score_report.json`.

**PEO-20** (single bead type SN3r; 2000 frames @ 100 ps):

| term | μ_fit | σ_fit | R² | target | **Δ vs target** |
|---|---:|---:|---:|---:|---:|
| bond `SN3r-SN3r` (nm) | 0.330 | 0.012 | 0.976 | 0.360 | **−0.032** |
| angle `SN3r-SN3r-SN3r` (°) | 129.7 | 13.0 | 0.981 | 123 | **+7.7** |

**PSBMA-20mer** (6 beads / monomer; 25 001 frames @ 20 ps; auto-martiniM3
targets from `PSBA.itp`, inter-monomer backbone tiled with Martini-3 methacrylate
defaults b0 = 0.27 nm, kb = 7500):

| term | μ_fit | σ_fit | R² | target | Δ | n_obs |
|---|---:|---:|---:|---:|---:|---:|
| bond `SC1-TN5a` (backbone→carbonyl, nm) | 0.254 | 0.008 | 0.998 | 0.24 | +0.014 | 500 020 |
| bond `TN5a-TP2a` (carbonyl→ester O) | 0.198 | 0.005 | 0.999 | 0.24 | **−0.042** | 500 020 |
| bond `Q1-SC1 #1` (propyl–sulfonate) | 0.270 | 0.007 | 0.993 | 0.26 | +0.013 | 500 020 |
| bond `SC1-SC1` (inter-monomer backbone) | 0.255 | 0.011 | 0.952 | 0.27 | −0.005 | 475 019 |
| bond `Q1-TP2a` (ester→ammonium) | 0.294 | 0.010 | **0.892** | 0.31 | −0.022 | 500 020 |
| bond `Q1-SC1 #2` (ammonium→propyl) | 0.305 | 0.005 | 1.000 | 0.33 | −0.026 | 500 020 |
| angle `SC1-TN5a-TP2a` (°) | 97.4 | 5.7 | 0.996 | 122.2 | **−24.7** | 500 020 |

Only the one bonded angle the `.itp` defines is scored here; the angle-coverage
audit (`score_report_all_angles.json`) measures the five it omits, including the
bimodal `SC1-Q1-TP2a` (R² 0.84) that the repair loop targets. The `Q1-TP2a` bond
and that angle are the terms the W2 repair fixes (R² 0.892 → 0.996 and 0.840 →
0.894). See `derived/PSBMA20/{bond,angle}_hists.pdf`.

The projection itself is verified bit-exact against a hand-coded COM in
`tests/test_project.py`, so the Δ's above are real chemistry signals — not
projector or sampling artifacts.

## Repo layout

```
autoMartiniAgent/
├── agent/                      # core agent code
│   ├── project.py              # #3 — AA→CG trajectory projector
│   ├── score.py                # #3 — Gaussian-fit bond/angle scorer vs .itp target
│   ├── rules.py                # #3 — Martini rule checker (2–4 heavy/bead, charge, FG integrity)
│   ├── repair.py               # #4 — mapping-edit verbs (reassign/merge/split)
│   ├── evaluate.py             # #4 — project→score→Gaussianity-error loop evaluator
│   ├── loop.py                 # #4 — autonomous loop + LLM policy (any OpenAI-compatible endpoint)
│   ├── validate.py             # #4 — rank / recover validation
│   └── ablation.py             # #4 — greedy vs. LLM ablation
├── scripts/                    # standalone helpers
│   ├── build_peo20_mapping.py  # build PEO20_mapping.json + PEO20.map
│   ├── check_peo20_mapping.py  # single-frame mapping sanity check
│   ├── build_psbma20_mapping.py, build_psbma20_itp.py  # PSBMA-20 mapping + topology
│   ├── build_library_polymer_mapping.py               # PMMA-20 + PS-20 mapping + topology from Polyply's library
│   ├── add_heavy_atom_bonds.py                        # store AA heavy-atom bonds in a mapping (connected-bead rule)
│   └── build_result_note.py, build_progress_html.py    # render RESULTS.md / PROGRESS.md to HTML
├── examples/                   # scripted W2 repair + LLM endpoint config template
├── docs/TEST_SET.md            # 8-polymer benchmark spec
├── reference/                  # inputs (committed)
│   ├── gromacs/                # AA PEO-20 (legacy 10-frame GROMACS dump)
│   ├── peo20_solu/             # AA PEO-20 production: NAMD, 2000 frames, solvated
│   ├── polyply_PEO20/          # PEO-20 CG topology + AA→CG mapping
│   ├── PSBMA_20mer/            # AA PSBMA-20mer 25k-frame trajectory (.xtc gitignored) + CG topology + mapping
│   ├── pp/, pla/, ps/, pvp/, pmma/  # AA benchmark 20-mers (see AA_REFERENCE_STRUCTURES.md)
│   └── email_chain.md          # April 2026 ORNL conversation seed
├── validation/                 # ad-hoc analysis notebooks/scripts (e.g. Chris's PR)
│   └── PEO20/                  # superseded by agent/score.py — kept as worked example
├── tests/                      # pytest suite
├── vendor/                     # third-party backends (gitignored)
│   └── Automartini_M3/         # logP-based small-molecule mapper
├── derived/                    # runtime outputs (committed as reference snapshots; regeneratable from inputs)
├── RESULTS.md                  # findings log (R1–R5); result_note.html renders it
├── PROGRESS.md                 # full plan, scope, status log; PROGRESS.html renders it
├── program.md                  # agent-runnable protocol (original design draft)
├── requirements.txt
└── README.md                   # this file
```

## Background

Triggered by an April 2026 ORNL email chain in which Seonghan Kim
circulated a reproducible SMILES → Martini 3 pipeline using
[Auto-MartiniM3](https://github.com/Martini-Force-Field-Initiative/Automartini_M3),
and Chris Walker stress-tested it on charged polymer monomers (PMETAC,
PSBMA). Two failure modes surfaced — subprocess stalls on zwitterionic
chemistry and Martini-3-rule-violating bead sizes — and motivated the
agent-driven QA + repair loop on top.

Collaborators (ORNL): Lijie Ding (driver), Seonghan Kim (Stage-1
pipeline, AA data), Chris Walker (chemistry validation, AA data), Jan
Michael Carrillo. Reference paper:
[Souza et al., *J. Chem. Inf. Model.* 2026](https://doi.org/10.1021/acs.jcim.5c02903).

## License

MIT.
