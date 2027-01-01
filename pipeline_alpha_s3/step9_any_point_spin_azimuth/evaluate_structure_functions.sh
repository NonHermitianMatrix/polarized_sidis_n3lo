#!/bin/bash
# evaluate_structure_functions.sh: All structure functions: cos(phi), cos(2 phi), polarized lepton, photon, Z and W exchange.
# evaluate_structure_functions.sh <s> <t> <s23> [tag of the masters | none]   all structure functions at a point: cos phi, cos 2 phi, polarized lepton, blocks for Z and W (after evaluate_unpolarized.sh, evaluate_polarized.sh, evaluate_flavour_change.sh
#                                                        and evaluate_scale_dependence.sh at the same point, which provide the masters and the averaged hats) -> hatsf_<pt>.m; hours
# s, t, s23 are fractions in units of Q^2.  Login node; submits only.
# evaluate_structure_functions.sh show <s> <t> <s23> <muF^2/Q^2> <muR^2/Q^2> [sin^2 theta_W]   photon, Z and W at the point for these scales (listing, and file hatew_<pt>.m)
if [ "$1" = show ]; then shift; [ $# -ge 5 ] || { sed -n 6p $0; exit 2; }; srun -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c1 --mem=16G -t 00:20:00 bash -c "module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; WolframKernel -noprompt -script print_photon_z_w.wls $*" 2> /dev/null | tr -d '"'; exit 0; fi
[ $# -ge 3 ] || { sed -n 3,6p $0; exit 2; }
D=/path/to/workdir/detector_test/nnlo; cd $D; source $D/wait_for_mathematica_licence.sh; S1=$1; T1=$2; Y1=$3; TG=${4:-none}; G=logs_x01/z
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); sx=; [ $TG = none ] || sx=.$TG
n=$(ls Kfam/*_ev517_$PT$sx.m 2> /dev/null | wc -l); [ $n = $(grep -c . fams_all.txt) ] || { echo "masters at the point: $n families only; run evaluate_unpolarized.sh first"; exit 1; }
[ -s hatmu_$PT.m ] || { echo "hatmu_$PT.m missing: run evaluate_scale_dependence.sh first"; exit 1; }
ZL="z1 z2 z2b z3 z4 z5 z5l z6 z6l z7 z8s z8hs z9"; RW=
# rows from the traces stored by the first run of reduce_polarized_set_reuse_equations.sh (values at the point only: seconds per family); eight families per task
for z in $ZL; do fs=$(sed -n "s/^$z //p" $G/rowsets.txt); [ -n "$fs" ] || { echo "no sum list for $z"; exit 1; }
  j=$(sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c2 --mem=48G -t ${RTIME:-4:00:00} -J zr_$z --array=1-15 -o /dev/null run_several_families_per_job.sh 8 $G/rows_${z}_${PT}_ reduce_polarized_set_reuse_equations.sh fams_all.txt $z $fs $S1 $T1 $Y1 2> /dev/null); RW="$RW $z:$j"
  echo "$(date '+%F %T') rows $z at $PT: $j" | tee -a $G/jobs.txt; done
bash azimuthal_run_subtraction.sh $S1 $T1 $Y1 zA none UUz EI EO; bash azimuthal_run_subtraction.sh $S1 $T1 $Y1 zP none HHz LIz LOz L2z L3z XXz; bash azimuthal_run_subtraction.sh $S1 $T1 $Y1 zS none UUg
bash run_structure_functions.sh $S1 $T1 $Y1 $TG "$RW"
