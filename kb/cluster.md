# kb/cluster.md — Hoffman2 facts and job history

## Access and paths
- **Current method (2026-10-21):** persistent ControlMaster via `nx2` on socket
  `~/.ssh/cm-pol-n3lo.sock` (WORKFLOW §4). The main address and nx1 were locked out after too
  many fresh logins; Hoffman2 KB 101967339 recommends multiplexing.
- `ssh -i ~/.ssh/hoffman2_key -o BatchMode=yes rushil@hoffman2.idre.ucla.edu` (never the
  password). Login node hostname seen: `login1`. Scheduler: Grid Engine (`qsub`, `qstat`,
  `qquota`, `myquota`).
- Project: `~/polarized_sidis_n3lo` (git repo, branch `main`, remote `origin` =
  `github-pol-n3lo:NonHermitianMatrix/polarized_sidis_n3lo.git`).
- Caches: `/u/scratch/r/rushil/polarized_sidis_n3lo_work`.
- Deploy key `~/.ssh/polarized_sidis_n3lo_deploy`, host alias `github-pol-n3lo` in
  `~/.ssh/config`.
- GitLab mirror (2026-10-23, user's GitHub LFS quota full from other repos): gitlab.com/sidis_n3lo/sidis-n3lo-test,
  remote `gitlab` = `git@gitlab-pol-n3lo:sidis_n3lo/sidis-n3lo-test.git`, deploy key (write)
  `~/.ssh/polarized_sidis_n3lo_gitlab`, alias `gitlab-pol-n3lo`. `origin` has two push URLs (GitHub + GitLab):
  `git push origin main` updates both. LFS objects go ONLY to GitLab: local `lfs.url =
  ssh://gitlab-pol-n3lo/sidis_n3lo/sidis-n3lo-test.git` (SSH auth via git-lfs-authenticate; tested 2026-10-23:
  4 KB object up + fresh-clone download, sha256 identical); committed `.lfsconfig` gives the HTTPS URL for clones
  (anonymous only if the GitLab project is Public). GitLab `main` is protected (no force push). First contact needs `-o StrictHostKeyChecking=no` (old OpenSSH).
- Login node has internet (downloads OK). `hoffman2.idre.ucla.edu` round-robins login1–4; for
  detached work use `rushil@login4.hoffman2.idre.ucla.edu` (same key) and check `ps` there.
- Login-node sessions: start detached work with `setsid nohup bash -lc '…' > log 2>&1 < /dev/null &`.

## Quotas (2026-10-21)
- `/u/home`: 49.3 GB used of 60 GB; file count 1.2 M of 5 M.
- `/u/scratch`: 1289 GB used of 2000 GB. Re-check with `myquota` before large jobs.
- Slot quota (2026-10-21): `smp/1 slots=182/200`, `h_data=728/2400 GB` — the account's other
  jobs use most slots; re-read before each submission.
- git-lfs 2.10.0 available after `module load git/2.40.0`. Reference repo is public (HTTPS).

## Submission pattern
See WORKFLOW.md §4 (`qsub -b y … bash -lc '…'`, markers, monitor).
- Hoffman2 policy (Job-scheduling page, read 2026-10-21): 24 h max on shared queues; default h_rt
  2 h; `highp` (14 d) only for node-contributing groups; interactive `qrsh` ≤ 8 cores/user,
  starts in 5–10 min or immediately for 1 core; over-requesting time/memory delays start.
- Fast path used: `qrsh -l h_rt=0:40:00,h_data=6G "bash -lc '…'"` from an ssh session (started
  within seconds, 2026-10-21).
- Apptainer: `module load apptainer/1.2.2` (also singularity 3.8.5).

## Sync
- Local → Hoffman2 (workflow files, kb, notes source):
  `rsync -az -e "ssh -i ~/.ssh/hoffman2_key -o BatchMode=yes" rules.md WORKFLOW.md PLAN.md progress.md CLAUDE.md kb notes/notes.tex rushil@hoffman2.idre.ucla.edu:polarized_sidis_n3lo/` (notes.tex goes to `notes/`; use `-R` or two calls).
- Hoffman2 → local: `notes/notes.pdf` only.

## Job history

| Job id | Stage | Submitted | Resources | Outcome |
|---|---|---|---|---|
| — | — | — | — | no jobs yet |
