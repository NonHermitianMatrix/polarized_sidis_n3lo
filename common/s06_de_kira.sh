#!/bin/bash
# s06 step 2b/2e: Kira (FireFly) reduction of the derivative targets of family $FAMILY onto its d-factorizing basis
# (s06_factorized_basis.wls). Seeds: r = max(largest target r + 1, lines of the top sector + 1), s = max(target s, 1).
# Kira mode: run_firefly: true (full FireFly reconstruction; default). KIRA_FIREFLY=back = run_triangular: sectorwise +
# run_firefly: back (Kira 2.0 paper, arXiv:2008.06494) was measured SLOWER on rr154 (> 13400 s, unfinished, vs 8331 s).
# Run: qsub ... -v FAMILY=<family> /bin/bash common/s06_de_kira.sh
T=/u/home/r/rushil/polarized_sidis_n3lo; W=/u/scratch/r/rushil/polarized_sidis_n3lo_work
export PATH=$T/.tools/bin:$PATH FERMATPATH=$T/.tools/Ferl7/fer64
[ -z "$FAMILY" ] && { echo "FAMILY not set"; exit 1; }
F=${KIRA_DIR:-$W/s06_ffb/$FAMILY}   # KIRA_DIR: separate work directory (A/B timing tests)
echo "START $(hostname) $(date) family $FAMILY"
cd $F || exit 1
SEC=$(grep -o "top_level_sectors: \[b[01]*\]" config/integralfamilies.yaml | grep -o "b[01]*")
LINES=$(echo -n "${SEC#b}" | tr -cd 1 | wc -c)
read R S < <(/usr/bin/python3 -c "
import re
r=s=0
for l in open('DETargets'):
    m=re.search(r'\[(.*)\]', l)
    if not m: continue
    v=[int(x) for x in m.group(1).split(',')]
    r=max(r, sum(x for x in v if x>0)); s=max(s, -sum(x for x in v if x<0))
print(r, s)")
R=$(( R + 1 > LINES + 1 ? R + 1 : LINES + 1 )); S=$(( S > 1 ? S : 1 ))
KIRA_FIREFLY=${KIRA_FIREFLY:-true}
TRI=""; [ "$KIRA_FIREFLY" = back ] && TRI="
      run_triangular: sectorwise"
echo "TOOL top sector $SEC lines $LINES seeds r=$R s=$S firefly=$KIRA_FIREFLY"
rm -rf results tmp sectormappings firefly_saves ff_save; cp preferred preferred_masters
cat > job_de.yaml <<Y
jobs:
  - reduce_sectors:
      reduce:
        - {topologies: [$FAMILY], sectors: [$SEC], r: $R, s: $S}
      select_integrals:
        select_mandatory_list:
          - [$FAMILY, DETargets]
      preferred_masters: preferred_masters
      run_initiate: true$TRI
      run_firefly: $KIRA_FIREFLY
  - kira2math:
      target:
        - [$FAMILY, DETargets]
Y
kira --parallel=${NSLOTS:-4} job_de.yaml > kira_de.log 2>&1; rc=$?; echo "TOOL kira exit=$rc"
grep -E "master integrals|Total time" kira_de.log | tail -3
[ $rc -eq 0 ] && [ -s results/$FAMILY/kira_DETargets.m ] || { echo "FAILED kira (exit $rc or no results/$FAMILY/kira_DETargets.m)"; exit 1; }
echo DONE
