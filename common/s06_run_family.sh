#!/bin/bash
# s06 pipeline for one family in ONE job (no queue waits between steps; a runner is needed because the Grid Engine
# job shell is csh). Run:
#   qsub -b y -cwd -N s06fam -j y -o <log> -l h_data=10G,h_rt=24:00:00 -pe shared 4 -v FAMILY=<family> /bin/bash common/s06_run_family.sh
# Steps: basis -> derivatives (s06_de.wls prepare) -> Kira (s06_de_kira.sh) -> DE matrix (s06_de_points.wls matrix)
#   -> eps^0 removal -> Lee (cyclic sectors only) -> assemble -> couplings (CANONICA) -> end-to-end check.
# Basis: Kira's default masters first (FORCE_FFB=1: search first); findFactorizedBasis only if the DE has mixed eps-kinematic
#   denominators and the repair from the DE reductions (s06_fix_basis.wls, Smirnov-Smirnov replacements) fails
#   (search started from an empty preferred file). A step counts as done only if: exit 0, no failed gate or fatal
#   message, and "ALLCHECKS PASS" when it prints ALLCHECKS. After a search the
#   DE steps are redone in the new basis. Each step is timed; a step with a marker .<step>.ok is skipped (resume, R40);
#   the run stops at the first failed gate. Logs and results: common/s06_result/fam/<family>/.
T=/u/home/r/rushil/polarized_sidis_n3lo; C=$T/common; W=/u/scratch/r/rushil/polarized_sidis_n3lo_work
M=/u/local/apps/mathematica/13.1/Executables/math
export MATHEMATICA_USERBASE=$T/.tools/wolfram_userbase FERMATPATH=$T/.tools/Ferl7/fer64 PATH=$T/.tools/bin:$PATH
[ -z "$FAMILY" ] && { echo "FAMILY not set"; exit 1; }
case $FAMILY in rr*) KIND=RR;; rv*) KIND=RV;; *) echo "unknown kind"; exit 1;; esac
O=$C/s06_result/fam/$FAMILY; F=$W/s06_ffb/$FAMILY; SRC=$W/s05_kira/$KIND/$FAMILY
# S06_SUB=<name>: run only the canonical-form steps on the closed subsystem fam/<family>/sub_<name> (s06_subsystem.wls)
[ -n "$S06_SUB" ] && { O=$O/sub_$S06_SUB; [ -f $O/de_matrix.m ] || { echo "FAILED no subsystem de_matrix.m in $O"; exit 1; }; }
mkdir -p $O $F/config
echo "START $FAMILY $(hostname) $(date) slots=$NSLOTS"
step() { local name=$1; shift
  [ -f $O/.$name.ok ] && { echo "SKIP $name (done)"; return 0; }
  local t0=$(date +%s); env "$@" > $O/$name.log 2>&1; local rc=$?
  echo "STEP $name $(( $(date +%s) - t0 )) s rc=$rc"
  if [ $rc -ne 0 ] || grep -qE "GATE .* FAIL|ALLCHECKS FAIL|not set|not in masters|transformation failed|epsilon form failed|malformed|not handled|::failmsg|fatal problem|File not found|FAILED" $O/$name.log \
     || { grep -q "ALLCHECKS" $O/$name.log && ! grep -q "ALLCHECKS PASS" $O/$name.log; }; then return 1; fi
  touch $O/.$name.ok; }
# DE_ROUTE=ratracer (default): the derivatives are reduced directly by RatRacer and only the DE entries are
# reconstructed (rv126: identical DE, 35 s instead of 8.6 h); DE_ROUTE=kira: previous route (Kira + DE build).
DE_ROUTE=${DE_ROUTE:-ratracer}
run_de() {
  step de_prepare DE_STEP=prepare $M -script $C/s06_de.wls || return 1
  if [ "$DE_ROUTE" = ratracer ]; then
    step de_amplitudes DE_MODE=amplitudes $M -script $C/s06_de_points.wls || return 1
    step de_ratracer /bin/bash $C/s06_de_ratracer.sh || return 1
    step de_matrix $M -script $C/s06_de_ratracer_read.wls
  else
    step de_kira /bin/bash $C/s06_de_kira.sh || return 1
    step de_matrix DE_MODE=matrix $M -script $C/s06_de_points.wls
  fi; }
if [ ! -f $F/preferred ]; then          # default basis: Kira's masters of the s05 reduction; kinematics with Q2 -> qq
  cp $SRC/config/integralfamilies.yaml $F/config/
  sed 's/Q2/qq/g' $SRC/config/kinematics.yaml > $F/config/kinematics.yaml
  grep -o "$FAMILY\[[-0-9,]*\]" $SRC/results/$FAMILY/masters > $F/preferred   # integrals only (no "# sector" comments)
  echo "BASIS default Kira masters: $(wc -l < $F/preferred)"
fi
start_ffb() {   # d-factorizing basis search from an empty preferred file (as validated for rr129), fresh resume files
  mkdir -p $O/default_basis; cp $O/de_matrix.log $O/de_letters_matrix.txt $O/default_basis/ 2>/dev/null
  rm -f $O/.de_prepare.ok $O/.de_kira.ok $O/.de_matrix.ok $O/.fixbasis.ok $O/.de_amplitudes.ok $O/.de_ratracer.ok $O/.de_targets.ok
  (cd $F && rm -f problematicSectors resultsA.m resultsB.m trimBasis core.* && : > preferred)
  step ffb NSLOTS=$NSLOTS $M -script $C/s06_factorized_basis.wls || { echo "FAILED ffb"; exit 1; }
  touch $O/.basis_ffb; }
if [ "$FORCE_FFB" = 1 ] && [ ! -f $O/.basis_ffb ]; then echo "BASIS FORCE_FFB=1 -> findFactorizedBasis first"; start_ffb; fi
only_eps() { grep -q "GATE eps_factorized_denominators FAIL" $O/de_matrix.log 2>/dev/null && [ $(grep -cE "GATE .* FAIL" $O/de_matrix.log) -eq 1 ]; }
de_ok() {        # DE of the current basis; mixed eps-kinematic denominators only -> repair the basis from the reductions
  [ -f $O/.fixbasis.ok ] && { echo "SKIP DE (basis repaired)"; return 0; }
  run_de && return 0
  only_eps || return 1
  echo "BASIS mixed eps-kinematic denominators -> s06_fix_basis (Smirnov-Smirnov replacements from the DE reductions)"
  if [ "$DE_ROUTE" = ratracer ]; then step de_targets RT_MODE=targets /bin/bash $C/s06_de_ratracer.sh || return 1; fi
  step fixbasis $M -script $C/s06_fix_basis.wls; }
if [ -z "$S06_SUB" ] && ! de_ok; then
  if [ ! -f $O/.basis_ffb ] && only_eps; then
    echo "BASIS repair failed -> findFactorizedBasis"
    start_ffb
    de_ok || { echo "FAILED DE in the d-factorizing basis"; exit 1; }
  else echo "FAILED DE"; exit 1; fi
fi
step eps0 $M -script $C/s06_eps0_removal.wls || { echo "FAILED eps0"; exit 1; }
step lee $M -script $C/s06_2x2_lee.wls || { echo "FAILED lee"; exit 1; }
step assemble $M -script $C/s06_assemble.wls || { echo "FAILED assemble"; exit 1; }
step offdiag $M -script $C/s06_offdiag2.wls || { echo "FAILED offdiag"; exit 1; }
step verify $M -script $C/s06_verify_canonical.wls || { echo "FAILED verify"; exit 1; }
echo "DONE $FAMILY $(date)"
