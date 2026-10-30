#!/bin/bash
# s06 DE via RatRacer (arXiv:2211.03572, sec. 4.3): the derivatives d/dv M_i are reduced directly and only the DE matrix
# entries are reconstructed. Kira exports the IBP equations (no solving); RatRacer traces their Gaussian elimination
# together with
#   master@k - M_k = 0                     (our basis; family 'master' defined first = eliminated last),
#   dv@j - sum_t kap_j(t) I_t = 0          (j-th derivative, from amplitudes_DE of DE_MODE=amplitudes s06_de_points.wls;
#                                            family 'dv' defined last = eliminated first),
# keeps only the outputs CO[dv@j, master@k] = A entries, removes the dead code, and reconstructs with FireFly.
# Run: FAMILY=<family> [KIRA_DIR=<dir>] [NSLOTS=n] bash common/s06_de_ratracer.sh   (needs amplitudes_DE in the dir)
# Output: <dir>/ratracer_A.txt (CO[dv@j,master@k] = expr;), read by s06_de_ratracer_read.wls.
# RT_MODE=targets: reduce the DE targets themselves (outputs CO[target, master@k], same equations; the Kira export is
# reused if present) and write results/<family>/kira_DETargets.m in Kira's rule format -- the input of the basis
# repair s06_fix_basis.wls.
T=/u/home/r/rushil/polarized_sidis_n3lo; W=/u/scratch/r/rushil/polarized_sidis_n3lo_work
export PATH=$T/.tools/bin:$PATH FERMATPATH=$T/.tools/Ferl7/fer64
RT=$T/.tools/ratracer/ratracer
[ -z "$FAMILY" ] && { echo "FAMILY not set"; exit 1; }
F=${KIRA_DIR:-$W/s06_ffb/$FAMILY}
echo "START $(hostname) $(date) family $FAMILY (RatRacer DE route)"
cd $F || exit 1
RT_MODE=${RT_MODE:-de}
[ "$RT_MODE" = targets ] || [ -s amplitudes_DE ] || { echo "FAILED no amplitudes_DE (run DE_MODE=amplitudes s06_de_points.wls first)"; exit 1; }
SEC=$(grep -o "top_level_sectors: \[b[01]*\]" config/integralfamilies.yaml | grep -o "b[01]*")
LINES=$(echo -n "${SEC#b}" | tr -cd 1 | wc -c)
read RT_ ST DT < <(/usr/bin/python3 -c "
import re
r=s=d=0
for l in open('DETargets'):
    m=re.search(r'\[(.*)\]', l)
    if not m: continue
    v=[int(x) for x in m.group(1).split(',')]
    r=max(r, sum(x for x in v if x>0)); s=max(s, -sum(x for x in v if x<0)); d=max(d, sum(x-1 for x in v if x>0))
print(r, s, d)")
R=$(( RT_ + 1 > LINES + 1 ? RT_ + 1 : LINES + 1 )); S=$(( ST > 1 ? ST : 1 ))
NP=$(head -1 DETargets | grep -o "\[.*\]" | tr -cd , | wc -c); NP=$(( NP + 1 ))
echo "TOOL top sector $SEC lines $LINES; targets r<=$RT_ s<=$ST dots<=$DT; seeds r=$R s=$S d=$DT; propagators $NP; threads ${NSLOTS:-4}"
if [ "$RT_MODE" = targets ] && ls input_kira/*/*.kira* >/dev/null 2>&1; then echo "TOOL reusing the Kira export"; else
rm -rf results tmp sectormappings firefly_saves ff_save input_kira
# 1. Kira: export the IBP system for the targets' range (paper's export job; dots capped at the targets' maximum)
cat > job_export.yaml <<Y
jobs:
  - reduce_sectors:
      reduce:
        - {topologies: [$FAMILY], sectors: [$SEC], r: $R, s: $S, d: $DT}
      select_integrals:
        select_mandatory_recursively:
          - {topologies: [$FAMILY], sectors: [$SEC], r: $RT_, s: $ST, d: $DT}
      run_symmetries: true
      run_initiate: input
      run_triangular: false
      run_back_substitution: false
      run_firefly: false
Y
t0=$(date +%s); kira --parallel=${NSLOTS:-4} job_export.yaml > kira_export.log 2>&1; rc=$?
NF=$(ls input_kira/*/*.kira* 2>/dev/null | wc -l)
echo "TOOL kira export exit=$rc $(( $(date +%s) - t0 )) s; equation files $NF"
[ $rc -eq 0 ] && [ "$NF" -gt 0 ] || { echo "FAILED kira export"; tail -15 kira_export.log; exit 1; }
fi
# 2. basis and derivative equations in Kira's equation format (one term per line, no spaces, blank line between equations)
/usr/bin/python3 - "$FAMILY" <<'PY'
import re, sys
fam = sys.argv[1]
nospace = lambda x: re.sub(r"\s+", "", x)
ms = [nospace(m.group(0)) for l in open("preferred") for m in [re.search(r"\w+\[[-0-9,\s]*\]", l.split("#")[0])] if m]   # basis files may carry "# sector" comments
with open("masters.eqns", "w") as o:
    for k, m in enumerate(ms, 1):
        o.write(f"master@{k}*1\n{m}*-1\n\n")
import os
txt = open("amplitudes_DE").read().replace("---", "") if os.path.exists("amplitudes_DE") else ""
amps = [a for a in re.split(r"\n\s*\n", txt) if "[" in a]
with open("dv.eqns", "w") as o:
    for j, a in enumerate(amps, 1):
        o.write(f"dv@{j}*1\n")
        for line in a.strip().splitlines():
            integral, coef = nospace(line).split("*", 1)
            o.write(f"{integral}*(-{coef})\n")
        o.write("\n")
print(f"TOOL masters {len(ms)}, derivative equations {len(amps)}")
PY
# 3. RatRacer: trace the elimination, keep the A entries, optimize, reconstruct
if [ "$RT_MODE" = targets ]; then
  sed "s/ //g" DETargets | grep "\[" | sed "s/^/CO[/; s/$/,*]/" > keep_targets.txt
  t0=$(date +%s)
  $RT set qq 1 define-family master define-family $FAMILY --indices=$NP load-equations masters.eqns \
      $(for x in input_kira/*/*.kira*; do echo load-equations $x; done) \
      solve-equations choose-equation-outputs --family=$FAMILY --maxr=$RT_ --maxs=$ST --maxd=$DT keep-outputs keep_targets.txt \
      drop-equations optimize finalize show \
      reconstruct --inmem --threads=${NSLOTS:-4} --factor-scan --shift-scan --to=ratracer_targets.txt > ratracer_targets.log 2>&1; rc=$?
  echo "TOOL ratracer targets exit=$rc $(( $(date +%s) - t0 )) s; outputs $(grep -c '^CO\[' ratracer_targets.txt 2>/dev/null)"
  [ $rc -eq 0 ] && [ -s ratracer_targets.txt ] || { echo "FAILED ratracer targets"; tail -20 ratracer_targets.log; exit 1; }
  /usr/bin/python3 - "$FAMILY" <<'PY2'
import re, sys, os
fam = sys.argv[1]
ms = [re.sub(r"\s+", "", m.group(0)) for l in open("preferred") for m in [re.search(r"\w+\[[-0-9,\s]*\]", l.split("#")[0])] if m]
txt = open("ratracer_targets.txt").read()
rules = {}
for t, k, e in re.findall(r"CO\[(\w+\[[-0-9,]*\]),master@(\d+)\]\s*=\s*(.*?);", txt, re.S):
    rules.setdefault(t, []).append("(" + e.strip() + ")*" + ms[int(k) - 1])
targets = [re.sub(r"\s+", "", l.strip()) for l in open("DETargets") if "[" in l]
os.makedirs("results/" + fam, exist_ok=True)
with open("results/" + fam + "/kira_DETargets.m", "w") as o:
    o.write("{\n" + ",\n".join(t + " -> " + (" + ".join(rules[t]) if t in rules else "0") for t in targets) + "\n}\n")
print("TOOL targets written:", len(targets), "with outputs:", sum(t in rules for t in targets))
PY2
  echo DONE; exit 0
fi
t0=$(date +%s)
$RT set qq 1 define-family master define-family $FAMILY --indices=$NP define-family dv \
    load-equations masters.eqns load-equations dv.eqns \
    $(for x in input_kira/*/*.kira*; do echo load-equations $x; done) \
    solve-equations choose-equation-outputs --family=dv drop-equations \
    optimize finalize show \
    reconstruct --inmem --threads=${NSLOTS:-4} --factor-scan --shift-scan --to=ratracer_A.txt > ratracer.log 2>&1; rc=$?
echo "TOOL ratracer exit=$rc $(( $(date +%s) - t0 )) s; outputs $(grep -c '^CO\[' ratracer_A.txt 2>/dev/null)"
grep -iE "probe|prime|outputs|instructions|time" ratracer.log | tail -8
[ $rc -eq 0 ] && [ -s ratracer_A.txt ] || { echo "FAILED ratracer"; tail -20 ratracer.log; exit 1; }
echo DONE
