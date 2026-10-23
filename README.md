# Polarized SIDIS at large transverse momentum through third order in α_s and α_em

Symbolic partonic coefficients ("F hats") for polarized semi-inclusive deep-inelastic
scattering at large transverse momentum, for every coupling order `α_s^a α_em^b` with
`a ≤ 3` and `b ≤ 3`, where `b` counts the exchanged photon's couplings: (1,2), (2,2), (3,2), (0,3), (1,3),
(2,3), (3,3). Each F hat is a 4×4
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
| [common/](common/README.md) | Shared stages; its README lists every script, what it does, and the final script for each step |
| `Hqq/`, `Hqg/`, `Hgq/`, `Hgg/`, `Hqqbar/`, `Hqqprime/` | One folder per partonic channel; more are added by `common/s03_process_inventory` |

Scripts are named `sNN_<name>.<ext>` and write to `sNN_result/`. Calculations run on the
UCLA Hoffman2 cluster.

Every folder has a README describing its scripts and results (rule R37).

## Mirror and large files

The repository is mirrored at <https://gitlab.com/sidis_n3lo/sidis-n3lo-test>; every push updates both. Files of
10 MB or more are stored with [Git LFS](https://git-lfs.com) on GitLab only. On GitHub such a file is a small
pointer, and its folder contains `LFS_FILES.md` listing each large file with its size, SHA-256 and GitLab download
link. To get all of them from a GitHub clone: `git lfs install && git lfs pull` (the committed `.lfsconfig` points
Git LFS to GitLab).
