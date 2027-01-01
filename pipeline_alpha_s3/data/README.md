# Lists and tables that the scripts read

These are inputs: definitions, lists and tables. No results are stored here. `tools/setup_workdir.sh` copies every file to the place where the scripts read it (`file_map.tsv`).

| Folder | What it contains |
|---|---|
| `integral_families/` | `families.m`: definition of the integral families by their nine propagators; `fams_all.txt`: list of the 113 families that are needed; `fam_p123.wl`: families of the lower-order integrals |
| `region_tables/` | master integrals of every family (`masters_*`), and for each of them the regions that contribute at s23 = 0 (`regions_*`), with the collinear pairs and triples (`pairs_*`, `trips_*`, `kitetrees_*`) and the recipes for the soft regions (`eik_recipes*`; `eik_recipes_g4.txt` is the complete one); `n4_J2*`: the soft-kite function. `run_region_census.sh` makes the region tables again. |
| `family_lists/` | lists of families and of lines for the array jobs: gluon transport, subtraction lines, integrals shared between families, points on the line of the F_L check |
| `work_packages/` | lists that divide the computation of the region integrals into jobs of similar size |
| `extra_function_todd/` | lists for the T-odd terms, and the starting value of their extra function (`F12_y1top_base.hz100.m`, also exact in `exact_forms/todd_starting_value/`) |
