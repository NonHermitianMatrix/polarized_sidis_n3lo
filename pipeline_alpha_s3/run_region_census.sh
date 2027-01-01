#!/bin/bash
# run_region_census.sh blocks|masters [number of processes]
#
# The momentum regions at the threshold s23 = 0, found from the Newton polytope of the Feynman-parameter polynomials (Python only).
#   blocks   after diagonal_blocks_per_family.wls, singular_points_per_family.wls and export_blocks_for_region_census.wls of step 3:
#            which diagonal blocks of each family have a region with a non-integer power of s23.
#            Reads allch_e/export_step3_sl*.txt, writes allch_e/regions_all1.txt (lines "BLK family block 0/1 powers", "POP family blocks").
#   masters  after master_list_for_regions.wls of step 4 (allch_e/masters_g.txt): the regions of every master integral, the
#            integrals over soft momenta, and the masters with several cuts.
#            Writes allch_e/{regions_g,regions_gc,eik_recipes_g4,kitetrees_g,trips_g,pairs_S}.txt.
# These tables are also in the repo (data/nnlo/allch_e/), so this script is needed only to make them again.
cd /path/to/workdir/detector_test/nnlo || exit 1
PY=${PYTHON:-python3}; N=${2:-8}; L=allch_e_local; mkdir -p $L
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cp allch_e/families.m $L/families.m; cp allch_e/families.m $L/families2.m
case $1 in
  blocks)
    cat allch_e/export_step3_sl*.txt > $L/blocks.txt
    $PY -I x96b_batch.py $L/blocks.txt $L/families.m $L/regions_all1.txt $N && cp $L/regions_all1.txt allch_e/ &&
    : > allch_e/regions_new2.txt && : > allch_e/regions_cen4.txt ;;       # step 4 reads the three files together
  masters)
    cp allch_e/masters_g.txt $L/
    $PY -I x107b_regions.py $N $L/masters_g.txt $L/regions_g.txt &&
    $PY -I x107c_regions.py $N $L/masters_g.txt $L/regions_gc.txt || exit 1
    cut -d' ' -f1 $L/masters_g.txt | sort -u | xargs -P $N -I{} sh -c "$PY -I x111i_eikrec.py {} > /dev/null || echo 'x111i failed: {}'"
    cat $L/eiki_*.txt > $L/eik_recipes_g4.txt
    $PY -I x149_kitecensus.py > $L/kites.log && $PY -I x149_trips.py > $L/trips.log && $PY -I x149_kitetrees.py > $L/kitetrees.log &&
    $PY -I x111g_pairs.py > $L/pairs.log && cp $L/pairs_g_new.txt $L/pairs_S.txt &&
    for f in regions_g regions_gc eik_recipes_g4 kitetrees_g trips_g pairs_S; do cp $L/$f.txt allch_e/; done ;;
  *) sed -n 2,13p $0; exit 2 ;;
esac
