#!/bin/bash
# evaluate_scale_dependence.sh: Dependence on muF and muR, and helicity in the standard MSbar scheme.
# evaluate_scale_dependence.sh <s> <t> <s23>                                  scale dependence of every finished block at the point (after evaluate_unpolarized.sh, evaluate_polarized.sh, evaluate_flavour_change.sh); minutes;
#                                                            also adds the helicity blocks in the standard MSbar scheme (second-order term, helicity_standard_msbar.wls)
# evaluate_scale_dependence.sh show <s> <t> <s23> <muF^2/Q^2> <muR^2/Q^2> [digits]   numbers at these scales (alphaS at muR).  s, t, s23 in units of Q^2.
D=/path/to/workdir/detector_test/nnlo; cd $D; M="module load mathematica/15.0; cd $D; WolframKernel -noprompt -script"
if [ "$1" = show ]; then shift; srun -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c1 --mem=8G -t 00:10:00 bash -c "$M print_hats_at_scales.wls $*" 2> /dev/null | tr -d '"'; exit 0; fi
[ $# = 3 ] || { sed -n 3,5p $0; exit 2; }; source $D/wait_for_mathematica_licence.sh; PT=$(echo "${1}_${2}_${3}" | sed 's|/|o|g; s|-|m|g'); mkdir -p logs_x01/pt3/$PT
sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -J fmu -c1 --mem=16G -t 00:50:00 -o logs_x01/pt3/$PT/mu.log --wrap "$M helicity_standard_msbar.wls $1 $2 $3 && $M scale_dependence.wls $1 $2 $3"
