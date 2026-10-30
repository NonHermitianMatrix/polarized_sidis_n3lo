#!/bin/bash
# s06 step 4b (PLAN §12): maximal-cut DE of distinct sectors, the input of the per-sector canonicalization.
# For each sector id (sector_list.json of s06_sector_list.wls): a Kira directory s06_sec/<id>/<family> with the family's
# config, top_level_sectors = the sector and cut_propagators = ALL lines of the sector (Kira sets every integral with a
# cut line at power <= 0 to zero: the maximal cut), 'preferred' = the sector masters; then the validated family steps
# unchanged in per-sector mode (SECTOR=<id>, s06_family.wl): derivatives (s06_de.wls prepare), Kira FireFly reduction of
# the targets (s06_de_kira.sh), DE matrix (s06_de_points.wls DE_MODE=matrix, gate targets_reduce_to_masters).
# Not RatRacer: Kira's input export (run_initiate: input) omits the intra-sector symmetry relations (sectorSymmetries),
# so a sector integral related to the master only by a symmetry stays unreduced (RR0021, 2026-10-23).
# Each step must print ALLCHECKS PASS (or DONE for the shell step); a sector whose de_matrix.m exists with ALLCHECKS PASS
# in its log is skipped (resume, R40).
# Run: SECTORS="RR0001 RR0002 ..." bash common/s06_sector_de.sh   or as an array job: SECTOR_FILE=<file with one id per
#      line>, task $SGE_TASK_ID handles ids (TASK_ID-1)*PER_TASK+1 .. TASK_ID*PER_TASK (PER_TASK default 1).
# Then step 4c, s06_sector_canon.wls (one-master sectors: canonical normalization -> canon.m), recorded as CANON ok/FAIL/skipped.
# Output per sector: s06_result/sec/<id>/de_matrix.m (A_s, A_t, A_w on the maximal cut, gates), canon.m, sector_de.log
ulimit -c 0   # no core dumps (crashed Kira/Mathematica processes filled the home quota, 2026-10-24)
T=/u/home/r/rushil/polarized_sidis_n3lo; W=/u/scratch/r/rushil/polarized_sidis_n3lo_work; C=$T/common
M=/u/local/apps/mathematica/13.1/Executables/math
export MATHEMATICA_USERBASE=$T/.tools/wolfram_userbase FERMATPATH=$T/.tools/Ferl7/fer64 PATH=$T/.tools/bin:$PATH
if [ -n "$SECTOR_FILE" ]; then
  P=${PER_TASK:-1}; IDS=$(sed -n "$(( (SGE_TASK_ID - 1) * P + 1 )),$(( SGE_TASK_ID * P ))p" "$SECTOR_FILE")
else IDS=$SECTORS; fi
[ -z "$IDS" ] && { echo "FAILED no sector ids"; exit 1; }
# step 4c: canonical form; one-master sectors s06_sector_canon.wls, multi-master sectors s06_sector_lee.wls then
# s06_sector_canon_multi.wls
# (CANONICA on the sector, one square root retried per D19). Recorded as CANON <id> ok | noRationalT | deferred | FAIL.
canon() { [ -n "$SKIP_CANON" ] && return 0   # SKIP_CANON=1: DE pass only
  local ID=$1 FAM=$2 NMV=$3 O=$C/s06_result/sec/$1 t1=$(date +%s) st
  # sectors whose roots the current charts cannot rationalize (s06_sector_classify.wls: P, quartic radicands, two
  # non-linear roots; canon_skip_by_class.txt) are recorded as deferred at once, for the RationalizeRoots / algebraic pass
  if [ -z "$CANON_NO_SKIP" ] && grep -qx "$ID" $C/s06_result/sec/canon_skip_by_class.txt 2>/dev/null; then
    echo "CANON $ID deferred 0 s (by class)" >> $O/sector_de.log; return 0; fi
  env FAMILY=$FAM SECTOR=$ID SECTOR_NMASTERS=$NMV $M -script $C/s06_sector_canon.wls > $O/canon.log 2>&1
  if grep -q "skipped" $O/canon.log && [ "$CANON_METHOD" = initial ]; then
    # CANON_METHOD=initial: INITIAL on FiniteFlow only (s06_sector_initial.wls; seed from the adjoint eps^0 system)
    env FAMILY=$FAM SECTOR=$ID SECTOR_NMASTERS=$NMV LD_LIBRARY_PATH=$T/.tools/finiteflow/install/lib:/u/local/compilers/gcc/12.5.0/lib64:/u/local/apps/flint/2.8.0/lib:/u/local/apps/gmp/6.2.1/lib:/u/local/apps/mpfr/4.1.0/lib \
      LD_PRELOAD=/u/local/compilers/gcc/12.5.0/lib64/libstdc++.so.6 \
      $M -script $C/s06_sector_initial.wls > $O/canon_initial.log 2>&1
    if grep -q "^ALLCHECKS PASS" $O/canon_initial.log; then st=ok; else st=deferred; fi
  elif grep -q "skipped" $O/canon.log; then
    # multi-master: Lee/Libra first (no ansatz; RR0003 9.5 s), then CANONICA (ansatz; small alphabets), each budgeted
    env FAMILY=$FAM SECTOR=$ID SECTOR_NMASTERS=$NMV LEE_TOTAL_S=${LEE_TOTAL_S:-120} $M -script $C/s06_sector_lee.wls > $O/canon_lee.log 2>&1
    if grep -q "^ALLCHECKS PASS" $O/canon_lee.log; then st=ok
    else
      env FAMILY=$FAM SECTOR=$ID SECTOR_NMASTERS=$NMV CANON_TOTAL_S=${CANON_TOTAL_S:-240} $M -script $C/s06_sector_canon_multi.wls > $O/canon_multi.log 2>&1
      if grep -q "^ALLCHECKS PASS" $O/canon_multi.log; then st=ok; elif grep -q "TOOL deferred" $O/canon_multi.log; then st=deferred
      elif grep -q "noRationalT" $O/canon_multi.log; then st=noRationalT; else st=FAIL; fi
    fi
  else if grep -q "^ALLCHECKS PASS" $O/canon.log; then st=ok; else st=FAIL; fi; fi
  echo "CANON $ID $st $(( $(date +%s) - t1 )) s" >> $O/sector_de.log; }
nfail=0
for ID in $IDS; do
  O=$C/s06_result/sec/$ID; mkdir -p $O; L=$O/sector_de.log
  if [ -s $O/de_matrix.m ] && { grep -q "^ALLCHECKS PASS" $O/matrix.log 2>/dev/null || grep -q "^ALLCHECKS PASS" $O/fixbasis.log 2>/dev/null; }; then
    # canonical form not yet attempted, or deferred/noRationalT/FAIL and CANON_RETRY_DEFERRED=1 (rerun with larger budgets;
    # sectors deferred by class only with CANON_NO_SKIP=1: decision D20, Lee per sector without budget)
    if ! grep -q "^CANON $ID \(ok\|noRationalT\|deferred\)" $O/sector_de.log 2>/dev/null || \
       { [ -n "$CANON_RETRY_DEFERRED" ] && [[ "$(grep -oE "^CANON $ID [a-zA-Z]+" $O/sector_de.log | tail -1 | cut -d' ' -f3)" =~ ^(deferred|noRationalT|FAIL)$ ]] \
         && { [ -n "$CANON_NO_SKIP" ] || ! grep -qx "$ID" $C/s06_result/sec/canon_skip_by_class.txt; }; }; then
      FAM=$(/usr/bin/python3 -c "import json;print([x for x in json.load(open(\"$C/s06_result/sec/sector_list.json\")) if x[\"id\"]==\"$ID\"][0][\"family\"])")
      canon $ID $FAM $(grep -c '\[' $W/s06_sec/$ID/$FAM/preferred); tail -1 $O/sector_de.log
    fi
    echo "SKIP $ID (DE done)"; continue; fi
  read FAM KIND SEC LINES < <(/usr/bin/python3 - "$ID" <<'PY'
import json, sys
r = [x for x in json.load(open("/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result/sec/sector_list.json")) if x["id"] == sys.argv[1]][0]
print(r["family"], r["kind"], r["sector"], ",".join(str(l) for l in r["lines"]))
PY
)
  [ -z "$FAM" ] && { echo "FAILED $ID not in sector_list.json"; nfail=$((nfail+1)); continue; }
  K=$W/s06_sec/$ID/$FAM; rm -rf $W/s06_sec/$ID; mkdir -p $K/config
  sed 's/Q2/qq/g' $W/s05_kira/$KIND/$FAM/config/kinematics.yaml > $K/config/kinematics.yaml   # Fermat rejects capitals (lessons)
  # family config with the sector as top sector and all its lines cut
  sed -e "s/top_level_sectors: \[b[01]*\]/top_level_sectors: [$SEC]/" -e "s/cut_propagators: \[[0-9, ]*\]/cut_propagators: [$LINES]/" \
      $W/s05_kira/$KIND/$FAM/config/integralfamilies.yaml > $K/config/integralfamilies.yaml
  grep -q "top_level_sectors: \[$SEC\]" $K/config/integralfamilies.yaml && grep -q "cut_propagators: \[$LINES\]" $K/config/integralfamilies.yaml \
    || { echo "FAILED $ID config edit"; nfail=$((nfail+1)); continue; }
  /usr/bin/python3 - "$ID" > $K/preferred <<'PY'
import json, sys
r = [x for x in json.load(open("/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result/sec/sector_list.json")) if x["id"] == sys.argv[1]][0]
for m in r["masters"]: print(r["family"] + "[" + ", ".join(str(i) for i in m) + "]")
PY
  # masters ON THE MAXIMAL CUT from Kira (the distinct-master mapping of s06 step 1 can assign some masters of this sector
  # to another representative, e.g. RR0021: 1 listed, 2 on the cut); the listed masters are preferred
  read R0 S0 D0 < <(/usr/bin/python3 -c "
import re
r=s=d=0
for l in open('$K/preferred'):
    v=[int(x) for x in re.search(r'\[(.*)\]', l).group(1).split(',')]
    r=max(r, sum(x for x in v if x>0)); s=max(s, -sum(x for x in v if x<0)); d=max(d, sum(x-1 for x in v if x>0))
print(r+1, s+1, max(d,1))")
  cp $K/preferred $K/preferred_masters; cp $K/preferred $O/listed_masters.txt
  printf "jobs:\n  - reduce_sectors:\n      reduce:\n        - {topologies: [$FAM], sectors: [$SEC], r: $R0, s: $S0, d: $D0}\n      preferred_masters: preferred_masters\n      run_initiate: masters\n" > $K/job_masters.yaml
  (cd $K && export PATH=$T/.tools/bin:$PATH FERMATPATH=$T/.tools/Ferl7/fer64 && kira --parallel=1 job_masters.yaml > kira_masters.log 2>&1)
  MF=$(ls $K/results/$FAM/masters.final $K/results/$FAM/masters 2>/dev/null | head -1)
  [ -n "$MF" ] && grep -o "^$FAM\[[-0-9,]*\]" $MF > $K/preferred.kira && [ -s $K/preferred.kira ] \
    || { echo "FAILED $ID Kira master determination"; nfail=$((nfail+1)); continue; }
  mv $K/preferred.kira $K/preferred; rm -rf $K/results $K/sectormappings $K/tmp $K/preferred_masters
  NM=$(grep -c '\[' $K/preferred); NL=$(grep -c '\[' $O/listed_masters.txt)
  echo "START $ID family $FAM sector $SEC lines [$LINES] masters on the cut $NM (listed $NL) $(hostname) $(date)" > $L
  ok=1; t0=$(date +%s)
  run() { local name=$1; shift; local t1=$(date +%s); env FAMILY=$FAM SECTOR=$ID SECTOR_NMASTERS=$NM KIRA_DIR=$K "$@" > $O/$name.log 2>&1
          echo "STEP $name $(( $(date +%s) - t1 )) s" >> $L
          grep -q "^ALLCHECKS PASS\|^DONE$" $O/$name.log && ! grep -qE "ALLCHECKS FAIL|^FAILED|GATE .* FAIL|::failmsg|fatal problem|File not found|not set|not found or not in" $O/$name.log \
            || { echo "FAILED $name" >> $L; ok=0; }; }
  run prepare env DE_STEP=prepare $M -script $C/s06_de.wls
  [ $ok = 1 ] && run kira env NSLOTS=${NSLOTS:-1} KIRA_BUNCH=1 bash $C/s06_de_kira.sh
  [ $ok = 1 ] && run matrix env DE_MODE=matrix NSLOTS=${NSLOTS:-1} $M -script $C/s06_de_points.wls
  # masters not d-factorizing (only gate failed: eps_factorized_denominators) -> basis repair from the same Kira reductions
  # (s06_fix_basis.wls, Smirnov-Smirnov replacements, decision D15), which must then pass
  if [ $ok = 0 ] && [ -s $O/de_matrix.m ] && grep -q "GATE eps_factorized_denominators FAIL" $O/matrix.log && [ "$(grep -c "GATE .* FAIL" $O/matrix.log)" = 1 ]; then
    sed -i "/^FAILED matrix$/d" $L; echo "TOOL masters not d-factorizing: basis repair" >> $L; ok=1
    run fixbasis $M -script $C/s06_fix_basis.wls
  fi
  # step 4c (one-master sectors): canonical normalization; its result is recorded, not counted as a DE failure
  [ $ok = 1 ] && canon $ID $FAM $NM
  echo "END $ID ok=$ok $(( $(date +%s) - t0 )) s" >> $L; cat $L
  [ $ok = 1 ] || nfail=$((nfail+1))
done
[ $nfail = 0 ] && echo "DONE all sectors" || { echo "FAILED $nfail sector(s)"; exit 1; }
