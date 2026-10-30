#!/bin/bash
# s06 direct route, Kira part: reduce the derivatives d/dv M_i themselves (amplitudes written by
# DE_MODE=amplitudes s06_de_points.wls into <work>/amplitudes_DE) instead of every derivative target.
# Kira 2.0 paper (arXiv:2008.06494) sec. 3.11 and example aah-nl-sing (Kira 2.3): amplitude_translate turns each linear
# combination into one equation with weight 2^64-2, 2^64-3, ... (first, second, ...) in input_kira/; the user-defined
# system is then reduced for those weights only, so FireFly reconstructs the DE matrix entries directly.
# Pass 1: system generation for the family seeds (same seeds as s06_de_kira.sh; KIRA_D as there) + amplitude_translate
#   (no select_integrals: Kira allows only select_mandatory_recursively with generate_input; pass 2 selects by amplitude;
#   level 1 as in aah-nl-sing: level 0 needs the master list of a previous reduction; no preferred_masters here:
#   with them Kira's regeneration looks for results/<family>/masters; the basis is imposed in pass 2).
# Pass 2: reduce_user_defined_system on input_kira with config: true and preferred_masters (our basis), run_firefly.
# Run: FAMILY=<family> [KIRA_DIR=<dir>] [KIRA_D=auto|n] bash common/s06_de_kira_direct.sh
T=/u/home/r/rushil/polarized_sidis_n3lo; W=/u/scratch/r/rushil/polarized_sidis_n3lo_work
export PATH=$T/.tools/bin:$PATH FERMATPATH=$T/.tools/Ferl7/fer64
[ -z "$FAMILY" ] && { echo "FAMILY not set"; exit 1; }
F=${KIRA_DIR:-$W/s06_ffb/$FAMILY}
echo "START $(hostname) $(date) family $FAMILY (direct route)"
cd $F || exit 1
[ -s amplitudes_DE ] || { echo "FAILED no amplitudes_DE (run DE_MODE=amplitudes s06_de_points.wls first)"; exit 1; }
SEC=$(grep -o "top_level_sectors: \[b[01]*\]" config/integralfamilies.yaml | grep -o "b[01]*")
LINES=$(echo -n "${SEC#b}" | tr -cd 1 | wc -c)
read R S DT < <(/usr/bin/python3 -c "
import re
r=s=d=0
for l in open('DETargets'):
    m=re.search(r'\[(.*)\]', l)
    if not m: continue
    v=[int(x) for x in m.group(1).split(',')]
    r=max(r, sum(x for x in v if x>0)); s=max(s, -sum(x for x in v if x<0)); d=max(d, sum(x-1 for x in v if x>0))
print(r, s, d)")
R=$(( R + 1 > LINES + 1 ? R + 1 : LINES + 1 )); S=$(( S > 1 ? S : 1 ))
# generation without a selection seeds every sector of the family: rmax must reach the number of propagators NP;
# the dots are then capped at the targets' maximum (default KIRA_D=auto; identical reductions, seed test 2026-10-23)
NP=$(head -1 DETargets | grep -o "\[.*\]" | tr -cd , | wc -c); NP=$(( NP + 1 )); R=$(( R > NP ? R : NP ))
KIRA_D=${KIRA_D:-auto}; [ "$KIRA_D" = auto ] && KIRA_D=$DT; DSEED=", d: $KIRA_D"
NAMP=$(awk 'BEGIN{n=0; inb=0} /^---/{next} NF==0{if(inb){n++; inb=0}; next} {inb=1} END{if(inb)n++; print n}' amplitudes_DE)
echo "TOOL top sector $SEC lines $LINES seeds r=$R s=$S d=${KIRA_D:-none}; amplitudes $NAMP"
rm -rf results tmp sectormappings firefly_saves ff_save input_kira; cp preferred preferred_masters
# Pass 0: one numeric reduction (s, t, w, d rational) of the targets in our basis; Kira's generation with
# amplitude_translate needs results/<family>/masters (Kira::set_masters2zero). Also checks the master list.
cat > job_num.yaml <<Y
jobs:
  - reduce_sectors:
      reduce:
        - {topologies: [$FAMILY], sectors: [$SEC], r: $R, s: $S$DSEED}
      select_integrals:
        select_mandatory_list:
          - [$FAMILY, DETargets]
      preferred_masters: preferred_masters
      run_initiate: true
      run_triangular: true
      run_back_substitution: true
Y
t0=$(date +%s)
kira --parallel=${NSLOTS:-4} --set_value="s=13/7" --set_value="t=-5/11" --set_value="w=2/13" --set_value="d=41/10" job_num.yaml > kira_num.log 2>&1; rc=$?
NM=$(grep -c "\[" results/$FAMILY/masters 2>/dev/null); NP0=$(grep -c "\[" preferred_masters)
echo "TOOL kira numeric pass exit=$rc $(( $(date +%s) - t0 )) s; masters $NM (basis $NP0); unreduced: $(grep -o "unreduced integrals: [0-9]*" kira_num.log | tail -1)"
[ $rc -eq 0 ] && [ "$NM" = "$NP0" ] || { echo "FAILED numeric pass"; tail -20 kira_num.log; exit 1; }
cp results/$FAMILY/masters masters.numeric; rm -rf results tmp sectormappings; mkdir -p results/$FAMILY; cp masters.numeric results/$FAMILY/masters
cat > job_gen.yaml <<Y
jobs:
  - reduce_sectors:
      reduce:
        - {topologies: [$FAMILY], sectors: [$SEC], r: $R, s: $S$DSEED}
      generate_input: {level: 1}
      amplitude_translate: ["amplitudes_DE"]
Y
t0=$(date +%s)
kira --parallel=${NSLOTS:-4} job_gen.yaml > kira_gen.log 2>&1; rc=$?; echo "TOOL kira generation exit=$rc $(( $(date +%s) - t0 )) s"
ls -la input_kira 2>&1 | head -20
[ $rc -eq 0 ] && [ -d input_kira ] || { echo "FAILED kira generation"; tail -20 kira_gen.log; exit 1; }
# the amplitude weights: 2^64-2 down to 2^64-1-NAMP, in the order of amplitudes_DE
/usr/bin/python3 -c "
for j in range($NAMP): print(2**64-2-j)" > amp_list
# system = the family's IBP equations (input_kira/<family>) + one equation per amplitude (input_kira/amplitude_<weight>);
# NOT input_kira/amplitude (Kira's weight -> amplitude index) nor the unfinished_jobs_* marker
FILES=$( { echo "input_kira/$FAMILY"; ls input_kira | grep -E '^amplitude_[0-9]+$' | sed 's|^|input_kira/|'; } | sed 's|^|"|;s|$|"|' | paste -sd, -)
echo "TOOL system files: $FILES"
cat > job_red.yaml <<Y
jobs:
  - reduce_user_defined_system:
      input_system: {files: [$FILES], config: true}
      select_integrals:
        select_mandatory_list:
          - ["amp_list"]
      preferred_masters: preferred_masters
      run_initiate: true
      run_firefly: true
  - kira2math:
      target:
        - ["amp_list"]
Y
t0=$(date +%s)
kira --parallel=${NSLOTS:-4} job_red.yaml > kira_red.log 2>&1; rc=$?; echo "TOOL kira reduction exit=$rc $(( $(date +%s) - t0 )) s"
grep -E "master integrals|unreduced|Total time" kira_red.log | tail -4
ls -la results results/* 2>&1 | head -20
OUTF=$(ls results/*amp_list* results/*/*amp_list* 2>/dev/null | head -1); echo "TOOL output $OUTF"
[ $rc -eq 0 ] && [ -n "$OUTF" ] || { echo "FAILED kira direct reduction (exit $rc or no kira_amp_list.m)"; tail -30 kira_red.log; exit 1; }
echo DONE
