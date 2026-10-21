# lessons.md — self-improvement log (WORKFLOW.md §8)

Format: date — symptom → cause → fix → how to avoid. Promoted lessons say where they went.

## Inherited from the reference calculation (read once, 2026-10-21)

- 2026-10-21 — The reference's `common/` grew 100+ variant scripts for stages s05/s08 →
  each fix became a new file → hard to know which version is accepted → **one script per
  stage; replace, keep history in git** (promoted to WORKFLOW.md §9).
- 2026-10-21 — Wolfram `Put`/`Get` writes short symbol names; a reader without the same
  packages loaded rebinds them to ``Global` `` and patterns silently match nothing →
  load the same packages before `Get` and assert the number of rewrites.
- 2026-10-21 — Tracing all diagram pairs together and taking one global common
  denominator blew intermediate expressions up by orders of magnitude → contract photon
  projectors early, process each diagram pair separately, combine without a global
  `Together`.

## Setup session

- 2026-10-21 — Hoffman2 has OpenSSH without `StrictHostKeyChecking=accept-new` and git
  1.8.3 by default → use `StrictHostKeyChecking=no` for the first GitHub contact and
  `module load git/2.40.0`.
- 2026-10-21 — The first tectonic run downloads its bundle (~2 min) → expect the first
  notes build to be slow; later builds take seconds.
- 2026-10-21 — A scripted multi-replacement edit aborted on one non-matching string after
  the next command already ran on the old file → chain edit and build with `&&` and
  assert all replacements before writing.
- 2026-10-21 — A detached clone looked dead and a cleanup deleted its files mid-write → the
  hostname `hoffman2.idre.ucla.edu` round-robins between login1–4, so `ps` ran on a different
  node than the job → **pin detached login-node work to `login4.hoffman2.idre.ucla.edu`**, start
  it with `setsid nohup … &`, and check processes on that same node. Never delete a directory a
  job may still be writing.
- 2026-10-21 — Entries were dated one day ahead → take dates from `date`, never infer them.
