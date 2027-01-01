# Main data folder

This folder contains the input and intermediate files of the main working folder (`nnlo/` on the cluster).

| File or folder | What it contains |
|---|---|
| `allch_e/` | The list of integral families and the region tables used in step 4. |
| `kf/` | The Kira setup (family definition, kinematics, job file) of every integral family. |
| `Kfam/` | Family sum of the first full quark run (`sum206.m`), read by the counterterm script. |
| `logs_x01/x269b_tmp/` | Small list files that the gluon-channel drivers read (family lists, ranges, counterterm lines). |
| `born.m`, `born_fc.m` | Born forward functions (one projection, and full colour per channel). |
| `ct1.m`, `ct1x.m`, `ct1g.m` | One-loop part of the counterterm (quark channels, extra projections, gluon channels). |
| `ctfc.m` | Full-colour counterterm of the quark channels. |
| `K1fc_gg_in.m`, `K1fc_gg_out.m`, `K1fc_gg_pt.m` | One-loop gg forward function on the two convolution lines and at the point (gluon counterterms). |
| `K1fc4.m`, `K1fc_q.m` | One-loop forward functions (all channels, and the summed quark channel) used by the counterterms. |
| `w2G.m`, `w2Gg.m` | O(alpha_s^2) forward functions in D dimensions (quark and gluon channels) used by the counterterms. |
| `hat_fc_as3_point.m` | Quark-channel hats of the first full run (superseded by the file in `results/alpha_s3/`, kept because some scripts read it as default). |
| `allch_e/export_step3_sl*.txt` | The diagonal blocks of every family with their powers of s23 (output of step 3, input of the region census). |
| `b2red.m` | Reduction of one-loop boxes with two masses, used by a library of step 4. |
| `born_fc_HH.m`, `born_fc_xx.m` | Born functions for helicity and for transverse polarization. |
| `Kfam/F12_y1top_base*.m`, `kf/F12_hd/` | Starting value of the extra function of the T-odd terms. |
| `cl3/`, `keyval/`, `allch_e/y*.txt` | Lists of points, of path segments and of work packages for the scripts of steps 4 and 9. |

Not included because they are too large (they are made again by the scripts): the reduction output of each family (`kf/<family>/`, about 54 GB), the per-family Mathematica files (`Kfam/`, about 40 GB), the region store (`keyval/`), the per-diagram integrands (`pf_raw_*`, up to 20 GB each), the family sums (`allch_e/fs_*`, `allch_e/gch/`), the one-loop integrands and reductions of the counterterm inputs (`int1fc*.m`, `k1fc4/`, `k1fcg/`) and the counterterm lines (`ctl/`, 0.5 GB).
