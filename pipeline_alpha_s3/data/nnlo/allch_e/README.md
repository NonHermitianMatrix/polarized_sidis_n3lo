# Families and region tables

This folder contains the list of integral families and the tables that the boundary step (step 4) reads.
The tables were made by the census of regions described in the notes.

| File | What it contains |
|---|---|
| `families.m` | Definition of every integral family (its propagators). |
| `masters_g.txt`, `masters_tw.txt` | Master integrals of every family, in the order used by the region tables. |
| `regions_g.txt`, `regions_S.txt`, `regions_tw.txt` | For every master: the threshold exponents at which regions contribute. |
| `regions_gc.txt` | The same for the facet census (used together with `regions_g.txt`). |
| `regions_all1.txt`, `regions_new2.txt`, `regions_cen4.txt` | Block-level exponent tables of the census rounds. |
| `pairs_S.txt`, `trips_g.txt`, `kitetrees_g.txt` | Collinear pairs, collinear triples and kite trees used to build the region integrals. |
| `eik_recipes.txt`, `eik_recipes_g.txt`, `eik_recipes_g2.txt`, `eik_recipes_g3.txt`, `eik_recipes_g4.txt`, `eik_recipes_tw.txt` | Recipes for the soft (eikonal) regions; `eik_recipes_g4.txt` is the complete one used last. |
| `n4_J2.m`, `n4_J2_words.m` | The soft-kite function J2 and its expansion in words. |
