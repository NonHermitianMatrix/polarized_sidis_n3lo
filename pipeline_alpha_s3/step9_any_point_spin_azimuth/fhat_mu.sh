#!/bin/bash
# fhat_mu.sh <s> <t> <s23>                                  scale dependence of every finished block at the point (after fhat.sh, fhat_pol.sh, fhat_qo.sh); minutes;
#                                                            also adds the helicity blocks in the standard MSbar scheme (second-order term, y195_ms.wls)
# fhat_mu.sh show <s> <t> <s23> <muF^2/Q^2> <muR^2/Q^2> [digits]   numbers at these scales (alphaS at muR).  s, t, s23 in units of Q^2.
D=/path/to/workdir/detector_test/nnlo; cd $D; M="module load mathematica/15.0; cd $D; WolframKernel -noprompt -script"
if [ "$1" = show ]; then shift; srun -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c1 --mem=8G -t 00:10:00 bash -c "$M y193_show.wls $*" 2> /dev/null | tr -d '"'; exit 0; fi
[ $# = 3 ] || { sed -n 2,4p $0; exit 2; }; source $D/wkenv.sh; PT=$(echo "${1}_${2}_${3}" | sed 's|/|o|g; s|-|m|g'); mkdir -p logs_x01/pt3/$PT
sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -J fmu -c1 --mem=16G -t 00:50:00 -o logs_x01/pt3/$PT/mu.log --wrap "$M y195_ms.wls $1 $2 $3 && $M y193b_mu.wls $1 $2 $3"
