# kb/decisions.md — user decisions and physics/method Q&A

| ID | Date | Question | User answer / decision | Recorded in |
|---|---|---|---|---|
| D1 (superseded by D9) | 2026-10-21, confirmed 2026-10-21 | Which `O(α_em^3)` contributions? | "All corrections"; the exchanged (initial) photon is not counted; all diagrams with α_s and α_em to the relevant powers → all `α_s^a α_em^b`, `1 ≤ a+b ≤ 3`; hadronic side, lepton side, lepton–quark boxes; photon-initiated/-tagged routes if produced | rules R1 |
| D2 | 2026-10-21 | γ5 scheme at `n = 3` | Larin, and it must not conflict with the previous NLO calculation when combined → recompute `n ≤ 2` in Larin, gate L-G1 against the reference | rules R28, PLAN §3 |
| D3 | 2026-10-21 | GitHub access | User added the deploy key; push from Hoffman2 works | rules R11 |
| D4 | 2026-10-21 | Storage on Hoffman2 | Home ~10 GB free of 60 GB; caches on scratch; Git LFS for large results | cluster.md |
| D5 | 2026-10-21 | Spin content | Full 4×4 (U,X,Y,H) × 9 photon components | rules R2 |
| D6 | 2026-10-21 | Authority and isolation | Parent CLAUDE.md is outdated, ignore it; ignore everything outside the local folder; locally only notes, rules and agent-workflow files; code/results on Hoffman2 and repo | rules R9, R29 |
| D7 | 2026-10-21 | Start | Calculation starts only on the user's signal | rules R30 |
| D8 | 2026-10-21 | Memory/tokens | Keep organized local knowledge files and read only what is relevant | kb/INDEX.md |
| D9 | 2026-10-21 | User asks for all a ≤ 3 and b ≤ 3, incl. (3,3), (2,3), in the final cross section | Resolved: count the exchanged photon in `b`; scope `a ≤ 3, b ≤ 3` = (1,2),(2,2),(3,2),(0,3),(1,3),(2,3),(3,3); (3,3) gets its own block with a feasibility gate. Supersedes the `a+b ≤ 3` reading of D1 | rules R1, PLAN §2 |
| D10 | 2026-10-21 | GitHub authorship | Only the user as author; no Co-Authored-By trailers (R32). Rewriting the 5 earlier commits needs a force-push, which the permission system blocked; left to the user | rules R32 |
| D11 | 2026-10-21 | Use the ML Kira seeding repo to speed up Kira? | Yes where it helps: trial in s12/s13 on a sample against default Kira; adopt only if faster and coefficients identical (outside its demonstrated domain otherwise) | PLAN §4, kb/tools.md |
| D12 | 2026-10-22 | Master evaluation after the automatic Libra attempt failed on rr129 | User: F hats symbolic and as simplified as possible; agent to pick the appropriate method from the literature and continue | Chosen (literature: arXiv:2412.16509 NNLO SIDIS phase-space masters via DE + Libra → GPLs; arXiv:2002.08173): (1) d-factorizing basis with findFactorizedBasis.m + Kira; (2) ε-form with Libra (Rookie/FactorOut blockwise) along a variable with linear denominators, roots rationalized (RationalizeRoots) only if needed; (3) boundary values + GPLs (PolyLogTools), simplified in a fixed function basis. Trial on rr129 first, then scale. |
| D13 | 2026-10-22 | After rr129 canonical form: how to proceed? | User: find methods (not small tweaks) to make the pipeline as fast as possible — read the equations, use the web, think — then measure and continue; update the notes about everything | in progress (PLAN §11, progress.md) |
