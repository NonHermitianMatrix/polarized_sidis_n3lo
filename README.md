# Partonic structure functions for polarized semi-inclusive deep-inelastic scattering at large transverse momentum at O(alpha_s^3)

This github repo contains the scripts and the results of a calculation of the partonic cross sections ("hats") of semi-inclusive deep-inelastic scattering (SIDIS) at large transverse momentum, at third order in the strong coupling, O(alpha_s^3).

**Start with the paper:** [`report/report.pdf`](report/report.pdf). It is written for a reader who has had a first course in quantum field theory. It defines every variable, derives the method, and gives all results and tests.

## Use the results

Python 3 is enough (the O(alpha_s^2) program also needs `mpmath`):

    cd results
    python3 evaluate_alpha_s3.py                                       # list of the points and tables
    python3 evaluate_alpha_s3.py base_point qq_UU Nf=5                 # F1, F2 of q -> q at O(alpha_s^3)
    python3 evaluate_alpha_s3.py s23_3o10_hats UU/qg Nf=5 muF2=4 muR2=4   # with other scales
    python3 evaluate_alpha_s3.py s23_3o10_photon_Z_W "Z/qq u/hp0 hk0"      # Z exchange
    python3 evaluate_alpha_s2.py qg 61/20 -13/25 3/10 Nf=5             # O(alpha_s^2), any point, closed form

What is there:

| Result | Where | Form |
|---|---|---|
| F1, F2 at O(alpha_s^3), unpolarized, all channels (qq, q qbar, qg, gq, gg, q -> q', q -> qbar') | `results/alpha_s3/` | numbers at 23 points, as polynomials in N, Nf, cm1, cm2 |
| the same for polarized partons, a polarized lepton, cos(phi), cos(2 phi), T-odd terms, scale dependence, Z and W exchange | `results/alpha_s3/tables/` | numbers at 2 points |
| coefficients of the distributions L0 ... L3 at s23 = 0 | `results/alpha_s3/threshold_distributions.m` | closed formula in s, t |
| starting values of all 113 families of integrals | `results/alpha_s3/starting_values/` | 50 digits |
| F1, F2 at O(alpha_s^2), all channels and spin states | `results/alpha_s2/` | closed formula in s, t, s23, Q |
| subtraction terms at O(alpha_s^3) | `exact_forms/` | closed formula |
| F1, F2 at O(alpha_s^3) at another point | `pipeline_alpha_s3/step9_any_point_spin_azimuth/` | `evaluate_unpolarized.sh s t s23`, on a cluster, after steps 1 to 8 |

Variables: s = (p+q)^2, t = (q-k1)^2, s23 = (p+q-k1)^2, where p is the incoming parton, q the photon and k1 the detected parton; Q^2 = -q^2. All numbers are for Q = 1. The physical region is 0 < s23 < s, s23 - 1 - s < t < -s23/s.

## Main result

O(alpha_s^3) hats at N = 3 (units alpha_s^3 e_q^2; point s = 3, t = -1/2, s23 = 1/3, Q = mu = 1):

| Channel | F1 | F2 |
|---|---|---|
| qq | -20.9561310682 + 2.91123714749 Nf - 0.0549512296958 Nf^2 + 0.0100731131558 cm1 + 0.0159001829234 cm2 - 0.000122929713089 cm2 Nf | -12.2143522976 + 1.70751768512 Nf - 0.0344120576078 Nf^2 + 0.00782760452974 cm1 + 0.0163995906433 cm2 - 0.000109582856171 cm2 Nf |
| q qbar | 0.402623539398 + 0.00153268504539 Nf | -0.101015654524 + 0.0134785605971 Nf |
| qg | 5.10882826349 + 0.318881697954 Nf - 0.00278844086711 cm1 + 0.0263276648564 cm2 | 2.78120466646 + 0.169975053004 Nf + 0.000945848964137 cm1 + 0.0175025403338 cm2 |
| gq | 3.96830774017 + 0.240729149146 Nf - 0.00100835748509 cm1 + 0.00450363349387 cm2 | 2.38789004104 + 0.227885775370 Nf - 0.00206977254913 cm1 + 0.00241123936630 cm2 |
| gg | (1 + cm2)(0.202045390597 - 0.000281038893713 Nf) - 0.0129602382587 (1 + cm1)^2 | (1 + cm2)(0.230500109454 - 0.000135623872418 Nf) - 0.00753679988602 (1 + cm1)^2 |

cm1 and cm2 come from closed quark loops attached to one or two photons (a closed loop without a photon gives Nf). For an incoming quark q they are the sums over the other flavours of e_f/e_q and (e_f/e_q)^2. The full dependence on N is in `results/alpha_s3/final_hats_alpha_s3_all_channels.m`.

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
| `report/` | **The paper**: physics, method, results, tests, comparison with other work. |
| `results/` | The final results as tables and Mathematica files, and two small programs that evaluate them. |
| `exact_forms/` | Closed form of the subtraction terms, and the exact starting value of the T-odd terms. |
| `pipeline_alpha_s3/` | All scripts of the O(alpha_s^3) calculation, in nine step folders, plus the lists and tables they read (`data/`). |
| `pipeline_alpha_s2/` | All scripts of the O(alpha_s^2) calculation. |
| `checks/` | Independent checks of the results, with their output. |
| `notes/` | The research notes (`notes.pdf`): physics, method, every step and every check. |
| `tools/` | `setup_workdir.sh`, which builds the working folder that the scripts expect. |
| `archive/` | History: every script under its first name, and the list of all commands in order of time. You do not need it to follow the calculation. |
| `file_map.tsv` | Table of the files: original name and place, and place in this repo. |

Every folder has its own README that lists its files and says what each one does.

## How the O(alpha_s^3) result is made

The calculation does not compute the master integrals one by one. It solves their differential equations in the variable s23, starting from the threshold s23 = 0, where the integrals are known from the method of regions:

1. **Diagrams and integrands** (`step1_diagrams_and_integrands/`): all two-loop forward diagrams photon + parton -> photon + parton, turned into integrands and summed per integral family (families F1 to F151; 113 of them are needed).
2. **Reduction** (`step2_integral_families_and_reduction/`): each family is reduced to master integrals with Kira and Ratracer, which also give the differential equations.
3. **Differential equations** (`step3_differential_equations/`): each equation is brought to Fuchsian form at s23 = 0.
4. **Boundary constants** (`step4_boundary_constants/`): the values at s23 = 0 from the method of regions, in closed form order by order in eps.
5. **Transport** (`step5_transport_to_physical_point/`): the equation is solved from s23 = 0 to s23 = 1/3.
6. **Quark channels** (`step6_quark_channels_sum_and_counterterms/`): sum over families, mass-factorization counterterm, cancellation of the eps poles, finite hats.
7. **Gluon channels** (`step7_gluon_channels/`): the same for qg, gq, gg.
8. **Final hats** (`step8_final_hats/`): all channels written in clean form.
9. **Any point, spin, azimuth** (`step9_any_point_spin_azimuth/`): the solution is moved from the base point to any (s, t, s23); polarized partons, scales, cos(phi) and cos(2 phi), Z and W.

## How to make the results again

**Programs.** These versions were used:

| Program | Version | Used for |
|---|---|---|
| [Mathematica](https://www.wolfram.com/mathematica/) | 15.0 | everything after the reduction |
| [FeynArts](https://feynarts.de) | 3.11 | diagrams |
| [FeynCalc](https://feyncalc.github.io) | 10.2.1 | amplitudes |
| [FORM](https://github.com/form-dev/form) | 5.0.1 | traces |
| [Kira](https://gitlab.com/kira-pyred/kira) with [Fermat](https://home.bway.net/lewis/) | 3.1 | integration-by-parts equations |
| [Ratracer](https://github.com/magv/ratracer) | commit 88646ca | solution of these equations |
| Python 3 with numpy, scipy, sympy, mpmath | | regions at s23 = 0, checks and small tools |
| Slurm | | the scripts are written as Slurm jobs |

The reductions and the starting values need many core-hours and up to 180 GB of memory per job.

**1. Build the working folder.** The scripts expect one folder layout. This command makes it and puts your paths into the scripts:

    TOOLS_DIR=/your/kira_fermat_ratracer  MATHEMATICA_APPS=/your/Mathematica/Applications \
    FORM_BIN=/your/form  SLURM_ACCOUNT_NAME=your_account \
    bash tools/setup_workdir.sh /your/workdir

`TOOLS_DIR` must contain `bin/kira`, `Ferl7/fer64` and Ratracer. `tools/README.md` explains all settings. The scripts load Mathematica with `module load mathematica/15.0`; change this line if your cluster has another name for it.

**2. Run the steps in order**, from `/your/workdir/detector_test/nnlo/`. The section *From nothing to the result* in [`pipeline_alpha_s3/README.md`](pipeline_alpha_s3/README.md) gives the commands from the first diagram to F1 and F2. In short:

| Step | Start with | Main output (in `nnlo/`) |
|---|---|---|
| 1 | `generate_two_loop_diagrams.wls`, `run_two_loop_integrands.sh`, `run_map_diagrams_to_families.sh`, `sum_integrands_per_family_*.wls` | integrand of each family, `allch_e/fs_*/` |
| 2 to 5 | `run_one_family.sh <family>` for each of the 113 families | `Kfam/<family>_*_tr200.m`: integrals at the base point |
| 6, 7 | the counterterm scripts, and the reduction and transport of the gluon channels | counterterms, `Kfam/*_tr200.m.gch` |
| 6 to 8 | `run_sums_and_hats.sh` | `hats_as3_all_clean.m` = `results/alpha_s3/final_hats_alpha_s3_all_channels.m` |
| 9 | `evaluate_unpolarized.sh s t s23` | the result at any other point |

Each step folder has a `README.md` with one line for every script and a `run_commands.txt` with the exact commands that were used. `pipeline_alpha_s3/commands_per_family.tsv` lists the commands for each family, because some families needed special options.

`archive/all_commands.tsv.gz` lists every command of the whole project in order of time, from the first diagram to the last table, with the original script names. Use it when you want to know what was run before or after a given command.

**3. Intermediate files** are not in this repo: the traces of the diagrams (45 GB), the reductions (54 GB), the matrices of the differential equations (16 GB), the files of each family (40 GB). The scripts make them again.

**4. Without a cluster** you can run the programs in `results/`, the terms at s23 = 0 in `pipeline_alpha_s3/step8_final_hats/threshold_terms/`, and most Python programs in `checks/`.

**The lower order.** The O(alpha_s^3) scripts do not need any earlier calculation: they make the one-loop and O(alpha_s^2) functions they use themselves (step 6). Only the separate folder `pipeline_alpha_s2/` starts from integrands of an earlier, unpublished O(alpha_s^2) calculation (`REFERENCE_DIR`), which are not part of this repo. It was used for the closed forms in `results/alpha_s2/`.

**What was tested from this copy.** Each test started from a new clone and a new working folder. They were made before the files were sorted into the present folders; after that the names and the syntax of all scripts were checked, and several of the small Python programs were run again.

| Test | Result |
|---|---|
| `tools/setup_workdir.sh` | all files in place, no placeholder left in the scripts |
| Programs in `results/` and the Python checks | run without errors |
| Step 1, q qbar: all 1504 two-loop diagrams generated again | all 1504 integrands identical; in the amplitudes only the numbering of summation indices and a label for the order of work differ |
| Step 2, families F66 and F93: reduction with Kira and Ratracer | closes in the second pass; for F66 the differential equation is identical to the original one |
| Region census, all families: diagonal blocks (2152 lines) and all master integrals (8579 lines) | identical to the stored tables |
| Region census: regions with soft momenta (2079 entries) | 2064 agree; in the other 15 the program now recognizes a type that is marked as not recognized in the stored table |
| Steps 6 to 8 for all channels, from the integrals of step 5 and the stored counterterm lines | file with F1 and F2 identical to `results/alpha_s3/final_hats_alpha_s3_all_channels.m`; poles cancel to 6e-18 (relative); 1 h 21 min |

The whole chain for all 113 families was run once, on the original cluster, with the scripts under their original names. It was not repeated from this copy, so small changes of paths or job options may be needed.

## Checks

| Check | Result |
|---|---|
| Cancellation of the eps poles against the counterterm, every channel | holds |
| Nf^2 and cm2*Nf parts of qq, predicted from the O(alpha_s^2) result times the quark bubble | agree to 19-30 digits |
| Furry's theorem (no cm1*Nf term in the quark channels) | holds |
| Colour structure of the gg (1+cm1)^2 term, proportional to N^2 (N^2-1)(N^2-4) | holds exactly |
| N^3 (N^2-1) F vanishes at N = 1 and N = -1, term by term | holds in all channels (to 1e-16) |
| Gauge-parameter independence and photon Ward identity of the q qbar sum | every term zero through eps^0 |
| O(alpha_s^2) by the same method against the reference results | agree to 30 digits, all six channels |
| Limit of small transverse momentum at O(alpha_s^3), against published TMD functions (independent of this calculation) | agrees in every channel, colour factor by colour factor; also for a polarized lepton and for two longitudinally polarized partons |
| O(alpha_s^2) hats integrated over qT, against published coefficient functions (arXiv:2401.16281, arXiv:2510.00100) | agree in all channels compared |
| F_L at O(alpha_s^3), integrated over all qT at x = 20/81, z = 323/405, against arXiv:2612.41861 (independent of this calculation; no fitted factor) | agrees in all seven channels and all 31 charge and Nf structures, largest relative difference 3.1e-5, the accuracy of the integration over 21 values of s23 |
| Limit s23 -> 0 at O(alpha_s^3): the functions at s23 = 1/12071 times s23, against the closed coefficients of L0 ... L3, which follow from published jet and soft functions (qq, qg, gq; N = 3) | agrees for every power of Nf; relative difference at most 9.3e-5, and it goes to zero like s23 |
| Cancellation of the poles at s = 61/20, t = -13/25, s23 = 3/10, high-precision data | to about 40 digits |

**Not tested independently:** F_T at O(alpha_s^3) away from small transverse momentum, and F_L there beyond the one integral at one pair (x, z); polarized partons away from small transverse momentum; the terms with cos(phi) and cos(2 phi), transversity, linearly polarized gluons, T-odd terms, and the axial couplings of Z and W at O(alpha_s^3). These are tested only inside the calculation. The top-quark mass in closed loops is not included.

Details are in the paper, in `checks/README.md` and in the notes.

## File names

The names of the files say what they do. During the calculation the scripts had short names (for example `x166y22_bdry_reg.wls`, now `boundary_constants_from_regions.wls`). The research notes, the archive and some comments inside the scripts still use these. `file_map.tsv` translates between the two: working place, place in this repo, first name.
