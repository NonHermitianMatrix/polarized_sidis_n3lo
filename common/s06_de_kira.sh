#!/bin/bash
# s06 step 2b/2e: Kira (FireFly) reduction of the derivative targets of family $FAMILY onto its d-factorizing basis
# (s06_factorized_basis.wls). Seeds: r = max(largest target r + 1, lines of the top sector + 1), s = max(target s, 1).
# Run: qsub ... -v FAMILY=<family> /bin/bash common/s06_de_kira.sh
T=/u/home/r/rushil/polarized_sidis_n3lo; W=/u/scratch/r/rushil/polarized_sidis_n3lo_work
export PATH=$T/.tools/bin:$PATH FERMATPATH=$T/.tools/Ferl7/fer64
[ -z "$FAMILY" ] && { echo "FAMILY not set"; exit 1; }
F=$W/s06_ffb/$FAMILY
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
echo "TOOL top sector $SEC lines $LINES seeds r=$R s=$S"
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
      run_initiate: true
      run_firefly: true
  - kira2math:
      target:
        - [$FAMILY, DETargets]
Y
kira --parallel=${NSLOTS:-4} job_de.yaml > kira_de.log 2>&1; echo "TOOL kira exit=$?"
grep -E "master integrals|Total time" kira_de.log | tail -3
echo DONE
