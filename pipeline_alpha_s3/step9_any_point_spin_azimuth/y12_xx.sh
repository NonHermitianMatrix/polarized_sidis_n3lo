#!/bin/bash
# y12_xx.sh (= y11_xx.sh with the rows of y12_k.sh) <ch = qq | qqbar> <s> <t> <s23> [btag | none] [ctdig = 38] [stage = all | k | ct | asm] (2026-12-23, notes 245(i)): the transversity
# block XX (= YY) of the channel at O(alphaS^3), full colour, at a general point, with the spin constants kept as labels.  Login node; submits only.
#   k   : amplitude rows per family, kf/<F>_<xs|bs>/K_ampE_<pt>.txt (y12_k.sh; needs allch_e/fs_<ch>_XX_sm of y12_famsum)
#   ct  : counterterm (qq: y09_ct1xx, y09_ctline, y09_ct -> ctst/<pt>.xx/ctfc_xx.m;  qqbar: y10_ct1xb, y10_ctline, y10_ct -> ctst/<pt>.xb/ctfc_xb.m)
#   asm : y11_assemble.wls with the masters of the UU run at the point (Kfam/<F>_ev517_<pt>[.btag].m) -> hat518<xx|xb>_<pt>[.btag].m
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; CH=$1; S1=$2; T1=$3; Y1=$4; BT=${5:-none}; CD=${6:-38}; ST=${7:-all}
case $CH in
  qq)    KS=xs; XT=xx; C1=y09_ct1xx.wls; CL=y09_ctline.wls; CC=y09_ct.wls; LN=y09_lines.txt; KF=K1fc_xx.m ;;
  qqbar) KS=bs; XT=xb; C1=y10_ct1xb.wls; CL=y10_ctline.wls; CC=y10_ct.wls; LN=y10_lines.txt; KF=K1fc_xb.m ;;
  *) echo "channel qq or qqbar"; exit 1 ;;
esac
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG
SB="sbatch --parsable -A YOUR_ACCOUNT"; NF=$(wc -l < fams_all.txt); DEP=
if [ $ST = all ] || [ $ST = k ]; then
  [ -s allch_e/fs_${CH}_XX_sm/norm.m ] || { echo "no family sums allch_e/fs_${CH}_XX_sm"; exit 1; }
  jk=$($SB -J k${KS}_$PT -c4 --mem=64G -t 12:00:00 --array=1-$NF -o $LG/amp${KS}_%a.log y12_k.sh fams_all.txt ${CH}_XX_sm $KS $S1 $T1 $Y1 2> /dev/null); DEP="$DEP:$jk"; fi
if [ $ST = all ] || [ $ST = ct ]; then
  P=$D/pt_${PT}_$XT; O=$D/ctst/$PT.$XT; mkdir -p $P/logs $O/ctl $O/logs
  for f in $KF born_fc_xx.m x213_kernels.m x217_mpl2.m x221_int.m; do
    [ -e $P/$f ] || ln -s $D/$f $P/$f; [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done
  ENV="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' CTDIG=$CD"
  j1=$($SB -J ct${XT}1 -c1 --mem=16G -t 2:00:00 -o $P/logs/ct1.log --wrap "module load mathematica/15.0; $ENV; cd $P; WolframKernel -noprompt -script $D/$C1" 2> /dev/null)
  j2=$($SB -J ct${XT}l -c8 --mem=32G -t 3:00:00 --array=1-4 -o $O/logs/ctl_%a.log \
    --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/$LN | tr '|' ' '); module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/$CL \$1 \"\$2\" \$3 \$4" 2> /dev/null)
  j3=$($SB -J ct${XT}c -c1 --mem=16G -t 2:00:00 -d afterok:$j1:$j2 -o $O/logs/ct.log --wrap "module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/$CC" 2> /dev/null); DEP="$DEP:$j3"; fi
if [ $ST = all ] || [ $ST = asm ]; then
  SX=; [ $BT = none ] || SX=.$BT
  ja=$($SB -J a${XT}_$PT -c8 --mem=64G -t 6:00:00 ${DEP:+-d afterany$DEP} -o $LG/assemble_$XT$SX.log --wrap "module load mathematica/15.0; cd $D; export Y11_CH=$CH; WolframKernel -noprompt -script y11_assemble.wls $S1 $T1 $Y1 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt ctst/$PT.$XT 1 $BT" 2> /dev/null); fi
echo "$(date '+%F %T') $CH XX point ($S1, $T1, $Y1) boundary $BT ctdig $CD stage $ST: K ${jk:-none}, counterterm ${j1:-none} ${j2:-none} ${j3:-none}, assembly ${ja:-none} -> hat518${XT}_$PT.m" | tee -a logs_x01/y12_jobs.txt
