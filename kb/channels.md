# kb/channels.md — channel inventory

Provisional list = the reference's six QCD channels. `common/s03_process_inventory` fixes the
final list for all coupling tags (new channels likely: distinct-flavour antiquark,
photon-initiated, photon-tagged, lepton-side structures). Folder per channel on Hoffman2.

| Channel | Incoming → tagged | Reference content at `n ≤ 2` | New in this project | Caveats |
|---|---|---|---|---|
| Hqq | q → same-flavour q | Born, real, virtual; qgg, same- and distinct-flavour pair sectors | all `(a,b)`; Larin recompute | — |
| Hqg | q → g | Born, real, virtual | all `(a,b)`; Larin recompute | — |
| Hgq | g → fixed-flavour q | Born, real, virtual; dimensional gluon average | all `(a,b)`; Larin recompute | — |
| Hgg | g → g | real only at `n = 2` | all `(a,b)` | reference results live in `polarized_SIDIS/misc` |
| Hqqbar | q → same-flavour q̄ | real only at `n = 2` | all `(a,b)` | — |
| Hqqprime | q → distinct-flavour q | real only at `n = 2`; three charge-polynomial components | all `(a,b)` | — |
