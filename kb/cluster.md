# kb/cluster.md — Hoffman2 facts and job history

## Access and paths
- `ssh -i ~/.ssh/hoffman2_key -o BatchMode=yes rushil@hoffman2.idre.ucla.edu` (never the
  password). Login node hostname seen: `login1`. Scheduler: Grid Engine (`qsub`, `qstat`,
  `qquota`, `myquota`).
- Project: `~/polarized_sidis_n3lo` (git repo, branch `main`, remote `origin` =
  `github-pol-n3lo:NonHermitianMatrix/polarized_sidis_n3lo.git`).
- Caches: `/u/scratch/r/rushil/polarized_sidis_n3lo_work`.
- Deploy key `~/.ssh/polarized_sidis_n3lo_deploy`, host alias `github-pol-n3lo` in
  `~/.ssh/config`. First contact needs `-o StrictHostKeyChecking=no` (old OpenSSH).
- Login node has internet (downloads OK).

## Quotas (2026-10-21)
- `/u/home`: 49.3 GB used of 60 GB; file count 1.2 M of 5 M.
- `/u/scratch`: 1289 GB used of 2000 GB. Re-check with `myquota` before large jobs.
- Slot quota: read `qquota | grep rushil` before each submission (not yet read).

## Submission pattern
See WORKFLOW.md §4 (`qsub -b y … bash -lc '…'`, markers, monitor).

## Sync
- Local → Hoffman2 (workflow files, kb, notes source):
  `rsync -az -e "ssh -i ~/.ssh/hoffman2_key -o BatchMode=yes" rules.md WORKFLOW.md PLAN.md progress.md CLAUDE.md kb notes/notes.tex rushil@hoffman2.idre.ucla.edu:polarized_sidis_n3lo/` (notes.tex goes to `notes/`; use `-R` or two calls).
- Hoffman2 → local: `notes/notes.pdf` only.

## Job history

| Job id | Stage | Submitted | Resources | Outcome |
|---|---|---|---|---|
| — | — | — | — | no jobs yet |
