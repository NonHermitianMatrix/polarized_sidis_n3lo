# Polarized SIDIS at large transverse momentum through third order in α_s and α_em

Symbolic partonic coefficients ("F hats") for polarized semi-inclusive deep-inelastic
scattering at large transverse momentum, for every coupling order `α_s^a α_em^b` with
`1 ≤ a+b ≤ 3` (the exchanged photon's couplings are not counted). Each F hat is a 4×4
spin matrix (incoming × tagged outgoing parton, U/X/Y/H) for each of 9 photon components.
New work uses the Larin γ5 scheme; lower orders are recomputed in it and checked against
the reference.

The calculation extends the polarized `α_s^2` results of
[SIDIS_dsigma_till_NLO](https://github.com/NonHermitianMatrix/SIDIS_dsigma_till_NLO)
(`polarized_SIDIS/`, commit `4b61b363`).

| File / folder | Purpose |
|---|---|
| [notes/notes.pdf](notes/notes.pdf) | Research notes: physics, method and status in plain language |
| [rules.md](rules.md) | Standing rules for the project |
| [PLAN.md](PLAN.md) | Stage map, scheme strategy, tools, risks |
| [WORKFLOW.md](WORKFLOW.md) | How the agent works: loop, contracts, gates, cluster use |
| [progress.md](progress.md) | Live status |
| [kb/](kb/INDEX.md) | Knowledge base: conventions, artifacts, decisions, tools, cluster, literature, results, lessons |
| `common/` | Shared stages (inventory, conventions, integral families, masters, kernels) |
| `Hqq/`, `Hqg/`, `Hgq/`, `Hgg/`, `Hqqbar/`, `Hqqprime/` | One folder per partonic channel; more are added by `common/s03_process_inventory` |

Scripts are named `sNN_<name>.<ext>` and write to `sNN_result/`. Calculations run on the
UCLA Hoffman2 cluster.
