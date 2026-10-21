# kb/artifacts.md — registry of inputs and accepted results

One row per artifact a later stage may read. Hashes are sha256 of the file on Hoffman2.

## External inputs

| ID | What | Location | Pin / hash | Recorded |
|---|---|---|---|---|
| REF | Reference repo `SIDIS_dsigma_till_NLO` | github.com/NonHermitianMatrix/SIDIS_dsigma_till_NLO | commit `4b61b3635f22ed62b51a89075c2873019c6ae421` (~3.5 GB checkout, Git LFS) | 2026-10-21 |
| REF-F | Reference final polarized F hats | `polarized_SIDIS/<ch>/s15_result/s15_result.wl` (+ `s15_F1_hat.wl`, `s15_F2_hat.wl`); Hgg in `polarized_SIDIS/misc/s15_result/` | hashes in its `s15_execution.json`; re-hash in s01 | 2026-10-21 |
| REF-RPT | Reference report | `polarized_SIDIS/polarized_SIDIS_report.tex/.pdf` | — | 2026-10-21 |

## Project results

| ID | Stage | Path (Hoffman2, under `~/polarized_sidis_n3lo/`) | sha256 | Schema | Accepted |
|---|---|---|---|---|---|
| — | — | — | — | — | none yet |
