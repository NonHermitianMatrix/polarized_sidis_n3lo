# Kira setup of every family

This folder contains one sub-folder per integral family (`F1`, `F2`, ...). Each one holds the Kira job file `job.yaml` and the folder `config/` with `integralfamilies.yaml` (the propagators) and `kinematics.yaml`.
Sub-folders with a suffix belong to the gluon channels (`_g1`: qg and gq, `_g2`: gg), to the gauge check (`_xi`) or to the Ward-identity check (`_wi`, `_wiy`).
The reduction output itself (tens of GB) is not included; `run_kira_export_ibp_system.sh` and the Ratracer scripts of step 2 make it again.
(These family folders do not have their own README; this file describes all of them.)
