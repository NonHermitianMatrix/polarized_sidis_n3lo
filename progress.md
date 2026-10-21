# progress.md — live status (only status record; rule R19)

## 2026-10-21 — Workspace setup and plan

**Requested.** Set up the workspace (local, Hoffman2, GitHub), a `notes/` folder with
LaTeX research notes and PDF, a `rules.md` with all user rules, an RSI-style agent
workflow, and a plan for polarized SIDIS through `α_s^3` and `α_em^3`.

**Actions.**
- Inspected the empty local folder; it sits inside the AI_Assisted_SIDIS git repo.
- Hoffman2: key login works (`~/.ssh/hoffman2_key`); created
  `~/polarized_sidis_n3lo/` and `/u/scratch/r/rushil/polarized_sidis_n3lo_work/`.
  Home quota 49.3/60 GB used; scratch 1289/2000 GB used.
- Found installed on Hoffman2 scratch: Kira 3.1, Fermat (Ferl7), SubTropica 1.2.10,
  polymake (from the reference run, `/u/scratch/r/rushil/AI_Assisted_SIDIS/SIDIS_20260907/software/`).
  Modules: mathematica/13.1, git/2.40.0, python/3.9.6.
- Installed tectonic 0.17.0 in `~/polarized_sidis_n3lo/.tools/` (archive and binary
  sha256 match the reference's pinned values).
- GitHub: the local key `github_sidis_nlo` is a deploy key for the reference repo only;
  `polarized_sidis_n3lo` is not reachable with it. Generated deploy key
  `~/.ssh/polarized_sidis_n3lo_deploy` on Hoffman2 (host alias `github-pol-n3lo`).
- Cloned the reference repo (commit `4b61b363`) to the session scratchpad and read the
  polarized_SIDIS README and report outline: BMHV γ5, U/X/Y/H 4×4 response, 9 photon
  components, distributions δ, [1/s23]_+, [ln(s23/B)/s23]_+, regular.
- Web search: Gopen & Swan writing guide; NNLO polarized SIDIS (qT-integrated:
  arXiv:2404.08597, 2404.09959); unpolarized SIDIS N3LO via qT subtraction
  (arXiv:2603.29673, 2602.06364).
- Wrote rules.md, PLAN.md, README.md, .gitignore, common/ and six channel folders.

**Questions asked and answers (R8).**
- QED scope → user: "all corrections"; the exchanged photon is not counted; all
  diagrams with α_s and α_em to the relevant powers. Recorded as R1/D1:
  all `α_s^a α_em^b`, `1 ≤ a+b ≤ 3`. Exact reading sent back for confirmation.
- Spin scope → full 4×4 × 9 photon components (R2).

- Wrote notes/notes.tex (9 pages, 7 TikZ/pgfplots figures); built notes/notes.pdf on
  Hoffman2 with tectonic (exit 0, no undefined references); figures checked visually and fixed.
- Initialized the git repository on Hoffman2 (`~/polarized_sidis_n3lo`, branch `main`)
  with the first commit. Push is blocked until the deploy key is added (D3).
- Saved a memory note for session resume.

**Status.** Setup complete except the GitHub push (waiting for the user to add the deploy key).
No physics stage started.

**Next user-authorized step.** Confirm D1 (QED reading) and D2 (γ5 scheme); add the
deploy key to GitHub (D3). Then start Block F (common/s01_import_reference).
