#!/bin/bash
# s06 step 2b: Kira (FireFly) reduction of the derivative targets of family rr129 onto its preferred masters.
T=/u/home/r/rushil/polarized_sidis_n3lo; F=/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira/RR/rr129
export PATH=$T/.tools/bin:$PATH FERMATPATH=$T/.tools/Ferl7/fer64
echo "START $(hostname) $(date)"
[ "$DE_BASIS" = ffb ] && F=/u/scratch/r/rushil/polarized_sidis_n3lo_work/s06_ffb/rr129
cd $F
read R S < <(/usr/bin/python3 -c "
import re
r=s=0
for l in open('DETargets'):
    m=re.search(r'\[(.*)\]', l)
    if not m: continue
    v=[int(x) for x in m.group(1).split(',')]
    r=max(r, sum(x for x in v if x>0)); s=max(s, -sum(x for x in v if x<0))
print(r, s)")
R=$(( R > 9 ? R + 1 : 10 )); S=$(( S > 1 ? S : 1 ))   # Kira needs r >= lines of the top sector (9)
echo "TOOL seeds r=$R s=$S"
if [ "$DE_BASIS" = ffb ]; then rm -rf results tmp sectormappings firefly_saves ff_save; cp preferred preferred_masters
else cp results/rr129/masters preferred_masters; fi
cat > job_de.yaml <<Y
jobs:
  - reduce_sectors:
      reduce:
        - {topologies: [rr129], sectors: [b111111111], r: $R, s: $S}
      select_integrals:
        select_mandatory_list:
          - [rr129, DETargets]
      preferred_masters: preferred_masters
      run_initiate: true
      run_firefly: true
  - kira2math:
      target:
        - [rr129, DETargets]
Y
kira --parallel=${NSLOTS:-4} job_de.yaml > kira_de.log 2>&1; echo "TOOL kira exit=$?"
grep -E "master integrals|Total time" kira_de.log | tail -3
echo DONE
