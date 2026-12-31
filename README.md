# Large-pT SIDIS partonic cross sections at O(alpha_s^3)

This github repo contains the scripts and the results of a calculation of the partonic cross sections ("hats") of semi-inclusive deep-inelastic scattering (SIDIS) at large transverse momentum, at third order in the strong coupling, O(alpha_s^3).

**Start with the report:** [`report/report.pdf`](report/report.pdf). It explains the calculation step by step for a reader who has had a first course in quantum field theory, and gives all results.

It contains:

- the **O(alpha_s^3) hats F1 and F2 of all channels** (qq, q qbar, qg, gq, gg) at the phase-space point s = 3, t = -1/2, s23 = 1/3, with Q = mu = 1. Each result gives the full dependence on the number of colours N, the number of flavours Nf and the charge moments cm1 and cm2, to 12 significant digits;
- the same hats at **two more points**, with **polarized partons, a polarized lepton, the cos(phi) and cos(2 phi) terms, the scale dependence, and Z and W exchange**, and the channels q -> q' and q -> qbar' (`results/alpha_s3/points/`);
- the scripts that evaluate the hats at **any point** (s, t, s23) with s23 > 0 (`pipeline_alpha_s3/step9_any_point_spin_azimuth/`);
- the subtraction terms and the last starting value in **exact form** (`exact_forms/`);
- the **O(alpha_s^2) hats of all six channels in closed form**, as full functions of s, t, s23 and Q, made with the same method and equal to the reference results to 30 digits;
- every script needed to make these results again, the independent checks, and the research notes.

## Main result

O(alpha_s^3) hats at N = 3 (units alpha_s^3 e_q^2; point s = 3, t = -1/2, s23 = 1/3, Q = mu = 1):

| Channel | F1 | F2 |
|---|---|---|
| qq | -20.9561310682 + 2.91123714749 Nf - 0.0549512296958 Nf^2 + 0.0100731131558 cm1 + 0.0159001829234 cm2 - 0.000122929713089 cm2 Nf | -12.2143522976 + 1.70751768512 Nf - 0.0344120576078 Nf^2 + 0.00782760452974 cm1 + 0.0163995906433 cm2 - 0.000109582856171 cm2 Nf |
| q qbar | 0.402623539398 + 0.00153268504539 Nf | -0.101015654524 + 0.0134785605971 Nf |
| qg | 5.10882826349 + 0.318881697954 Nf - 0.00278844086711 cm1 + 0.0263276648564 cm2 | 2.78120466646 + 0.169975053004 Nf + 0.000945848964137 cm1 + 0.0175025403338 cm2 |
| gq | 3.96830774017 + 0.240729149146 Nf - 0.00100835748509 cm1 + 0.00450363349387 cm2 | 2.38789004104 + 0.227885775370 Nf - 0.00206977254913 cm1 + 0.00241123936630 cm2 |
| gg | (1 + cm2)(0.202045390597 - 0.000281038893713 Nf) - 0.0129602382587 (1 + cm1)^2 | (1 + cm2)(0.230500109454 - 0.000135623872418 Nf) - 0.00753679988602 (1 + cm1)^2 |

cm1 and cm2 come from closed quark loops attached to one or two photons (a closed loop without a photon gives Nf). The full dependence on N is in `results/alpha_s3/final_hats_alpha_s3_all_channels.m`.

## The form of the result

For s23 > 0 every hat is

    F(s, t, s23) = sum over 113 families of K(s, t, s23) . h(s, t, s23)  +  subtraction terms(s, t, s23)

- K: exact rational functions.
- h: solutions of linear differential equations with exact rational coefficients. The starting values are exact numbers made of pi, logarithms and polylogarithms.
- subtraction terms: finite sums of polylogarithms of weight three or less.

To get numbers one inserts s, t, s23 and solves the equations to the wanted number of digits. Beyond leading colour there is no formula for h in terms of functions with standard names.

## How the repo is organised

| Folder | What it contains |
|---|---|
| `report/` | **The report**: physics, method, results, checks, comparison with other work. |
| `results/` | The final results: O(alpha_s^3) at three points, O(alpha_s^2) in closed form, and the logs of the final runs. |
| `exact_forms/` | Closed form of the subtraction terms, and the exact starting value of the T-odd terms. |
| `pipeline_alpha_s3/` | All scripts of the O(alpha_s^3) calculation, in nine step folders, plus the input data they read. |
| `pipeline_alpha_s2/` | All scripts of the O(alpha_s^2) calculation. |
| `checks/` | Independent checks of the results, with their output. |
| `notes/` | The research notes (`notes.pdf`): physics, method, every step and every check. |
| `tools/` | `setup_workdir.sh`, which builds the working folder that the scripts expect. |
| `archive/` | Every original script of the project under its original name (for completeness). |
| `file_map.tsv` | Table of the files of steps 1 to 8 and of the first checks: original name and place on the cluster, and its place in this repo. |

Every folder has its own README that lists its files and says what each one does.

## How the O(alpha_s^3) result is made

The calculation does not compute the master integrals one by one. It solves their differential equations in the variable s23, starting from the threshold s23 = 0, where the integrals are known from the method of regions:

1. **Diagrams and integrands** (`step1_diagrams_and_integrands/`): all two-loop forward diagrams photon + parton -> photon + parton, turned into integrands and summed per integral family (about 150 families).
2. **Reduction** (`step2_integral_families_and_reduction/`): each family is reduced to master integrals with Kira and Ratracer, which also give the differential equations.
3. **Differential equations** (`step3_differential_equations/`): each equation is brought to Fuchsian form at s23 = 0.
4. **Boundary constants** (`step4_boundary_constants/`): the values at s23 = 0 from the method of regions, in closed form order by order in eps.
5. **Transport** (`step5_transport_to_physical_point/`): the equation is solved from s23 = 0 to s23 = 1/3.
6. **Quark channels** (`step6_quark_channels_sum_and_counterterms/`): sum over families, mass-factorization counterterm, cancellation of the eps poles, finite hats.
7. **Gluon channels** (`step7_gluon_channels/`): the same for qg, gq, gg.
8. **Final hats** (`step8_final_hats/`): all channels written in clean form.
9. **Any point, spin, azimuth** (`step9_any_point_spin_azimuth/`): the solution is moved from the base point to any (s, t, s23); polarized partons, scales, cos(phi) and cos(2 phi), Z and W.

## How to make the results again

What you need: Mathematica 15 with FeynCalc, FORM 5, Kira (with Fermat), Ratracer, and a Slurm cluster (the reductions and the boundary step need many core-hours and up to 180 GB of memory per job).

1. Build the working folder (the scripts expect the folder layout of the cluster on which they were run):

        TOOLS_DIR=/path/to/kira_fermat_ratracer MATHEMATICA_APPS=/path/to/Applications \
        FORM_BIN=/path/to/form REFERENCE_DIR=/path/to/polarized_SIDIS \
        bash tools/setup_workdir.sh /path/to/workdir

2. Run the steps in order, from the folder `/path/to/workdir/detector_test/nnlo/`. Each step folder has a file `run_commands.txt` with the exact commands that were used (taken from the Slurm job records), and every script starts with a comment that says what it reads and writes. The `#SBATCH` lines and the `-A` account options are those of the original cluster; change them to yours.
3. Large intermediate files are not in this repo: the reduction output of each family (about 54 GB), the per-family Mathematica files (about 40 GB), the per-diagram integrands and family sums (several files of up to 20 GB) and the region store. The scripts make them again. Smaller intermediate files are included in `pipeline_alpha_s3/data/`, so a later step can be run without running all earlier ones.
4. To check only the last steps, run `step8_final_hats/final_hats_all_channels.wls`; it reads the files in `results/alpha_s3/` (copied into the working folder by the setup script) and writes `hats_as3_all_clean.m`, which must equal `results/alpha_s3/final_hats_alpha_s3_all_channels.m`.

The O(alpha_s^2) scripts (`pipeline_alpha_s2/`) also need the integrands of the reference O(alpha_s^2) calculation, from the repository SIDIS_dsigma_till_NLO (folder `polarized_SIDIS/`), set by `REFERENCE_DIR`.

## Checks

| Check | Result |
|---|---|
| Cancellation of the eps poles against the counterterm, every channel | holds (residuals below 1e-17) |
| Nf^2 and cm2*Nf parts of qq, predicted from the O(alpha_s^2) result times the quark bubble | agree to 19-30 digits |
| Furry's theorem (no cm1*Nf term in the quark channels) | holds |
| Colour structure of the gg (1+cm1)^2 term, proportional to N^2 (N^2-1)(N^2-4) | holds exactly |
| N^3 (N^2-1) F vanishes at N = 1 and N = -1, term by term | holds in all channels (to 1e-16) |
| Gauge-parameter independence and photon Ward identity of the q qbar sum | every term zero through eps^0 |
| O(alpha_s^2) by the same method against the reference results | agree to 30 digits, all six channels |

| Limit of small transverse momentum at O(alpha_s^3), against published TMD functions (independent of this calculation) | agrees in every channel, colour factor by colour factor; also for a polarized lepton and for two longitudinally polarized partons |
| O(alpha_s^2) hats integrated over qT, against published coefficient functions (arXiv:2401.16281, arXiv:2510.00100) | agree in all channels compared |
| F_L at O(alpha_s^3), integrated over all qT at x = 20/81, z = 323/405, against arXiv:2612.41861 (independent of this calculation; no fitted factor) | agrees in all seven channels and all 31 charge and Nf structures, largest relative difference 3.1e-5, the accuracy of the integration over 21 values of s23 |
| Cancellation of the poles at s = 61/20, t = -13/25, s23 = 3/10, high-precision data | to about 40 digits |

**Not tested independently:** F_T at O(alpha_s^3) away from small transverse momentum, and F_L there beyond the one integral at one pair (x, z); polarized partons away from small transverse momentum; the terms with cos(phi) and cos(2 phi), transversity, linearly polarized gluons, T-odd terms, and the axial couplings of Z and W at O(alpha_s^3). These are tested only inside the calculation. The top-quark mass in closed loops is not included.

Details are in the report, in `checks/README.md` and in the notes.

## File names

The scripts were renamed for this repo so that their names say what they do. The notes and the comments inside the scripts still use the original names (for example `x166y22_bdry_reg.wls`, now `boundary_constants_from_regions.wls`). `file_map.tsv` translates between the two. The scripts of step 9 and of `exact_forms/` keep their original names. Data files keep their original names, because the scripts build those paths by name.
