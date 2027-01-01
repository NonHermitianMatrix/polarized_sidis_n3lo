# Step 8: final hats

This folder contains the script that collects the hats of all channels and writes them in their final, clean form.

| File | What it does |
|---|---|
| `final_hats_all_channels.wls` | Collects all channels and writes the final hats in clean form (polynomial in N, Nf, cm1, cm2 and the value at N = 3). |

## Terms at s23 = 0: `threshold_terms/`

These Python programs give the distributions L0 ... L3 and the delta(s23) terms at O(alpha_s^3). They need no cluster. The first two reproduce `results/alpha_s3/threshold_distributions.m` from the O(alpha_s^2) functions in `results/alpha_s2/`:

    cd threshold_terms
    python3 threshold_coefficients.py coefficients.pkl                          # 20 seconds
    python3 write_threshold_distributions.py coefficients.pkl threshold.m       # 2 minutes
    python3 delta_terms_qq_qg_gq.py coefficients.pkl Hqq 3 -1/2                 # needs PUBLISHED_DIR

`PUBLISHED_DIR` is a folder with the ancillary files of arXiv:2306.10170: `arxiv_2306.10170/FiniteRemainders/Vgqq/decay.m` and `.../Vggg/decay.m`.

| File | What it does |
|---|---|
| `threshold_coefficients.py` | Coefficients of the distributions L0 ... L3 at s23 = 0 from the published jet and soft functions |
| `write_threshold_distributions.py` | Writes results/alpha_s3/threshold_distributions.m |
| `goncharov_polylogarithms.py` | Numerical values of Goncharov polylogarithms |
| `two_loop_hard_function.py` | Two-loop hard function of photon + quark -> quark + gluon and its crossings |
| `delta_terms_qq_qg_gq.py` | The delta(s23) terms of qq, qg and gq |
| `delta_term_gg.py` | The delta(s23) term of gg |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
