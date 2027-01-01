# Step 1: diagrams and integrands

This folder contains the scripts that generate all Feynman diagrams and turn them into loop integrands. Each integrand is then written in terms of a fixed list of integral families (called F1, F2, ...), and the integrands of all diagrams are added up family by family.

| File | What it does |
|---|---|
| `collect_propagator_sets.wls` | Collects the sets of propagators of all diagrams of the given channels. |
| `build_integral_families.wls` | Completes these sets to integral families with nine propagators (`allch_e/families.m`). |
| `classify_two_loop_diagrams.wls` | Sorts the two-loop diagrams by topology and colour structure. |
| `generate_one_loop_diagrams.wls` | The same at one loop (needed for the counterterms). |
| `generate_two_loop_diagrams.wls` | Generates all two-loop forward diagrams (photon + parton -> same) for every channel and writes their amplitudes. |
| `map_diagrams_to_integral_families.wls` | Writes each diagram integrand as a sum of integrals of a fixed list of integral families (partial fractions of the loop lines). |
| `map_diagrams_to_integral_families_with_labels.wls` | Same, reading the projection labels from the integrand file (used for the gluon channels and the extra projections). |
| `one_loop_integrand_per_diagram.wls` | One-loop version of the integrand script. |
| `run_map_diagrams_to_families.sh` | Slurm array that runs the family mapping in chunks of diagrams. |
| `run_map_gg_diagrams_to_families.sh` | Slurm array that runs the family mapping for the gg channel. |
| `run_one_loop_diagrams_and_integrands.sh` | Runs the one-loop diagram generation and integrands for one channel. |
| `run_sum_integrands_gluon_channels.sh` | Slurm array for the gluon-channel family sums. |
| `run_two_loop_integrands.sh` | Slurm worker that runs the integrand script over the diagrams of one channel. |
| `sum_integrands_per_family_gluon_channels.wls` | Same for the gluon channels. |
| `sum_integrands_per_family_quark_channels.wls` | Adds up, family by family, the integrands of all diagrams (quark channels). |
| `two_loop_integrand_per_diagram.wls` | Turns each two-loop diagram into its loop integrand (Dirac traces with FORM), one diagram at a time. |

## Special cases and older versions: `special_cases/`

These scripts were used only for single families, for repairs or for tests. They are needed only if you meet the same problem.

| File | What it does |
|---|---|
| `two_loop_integrand_per_diagram_v3e.wls` | Later version of the integrand script; the one-loop script is built on it. |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
