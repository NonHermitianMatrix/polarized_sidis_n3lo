#!/bin/bash
# y104_der.sh <fam> <cut line> <cut line> <indices> <s> <t> <s23> [tag = hd] (2026-12-25): the derivatives of one integral in s23, t, s
# reduced in the system with the pair cut: y104_dereq.wls (equations), then y103_cutrows.sh (Kira with cut_propagators, Ratracer rows
# at the point, trace kept in kf/<fam>_<tag>/E_amp.trace.gz).  Log logs_x01/y24/<tag>_<fam>.log.
D=/path/to/workdir/detector_test/nnlo; cd $D; module load mathematica/15.0
F=$1; C1=$2; C2=$3; IV=$4; S1=$5; T1=$6; Y1=$7; TAG=${8:-hd}; L=logs_x01/y24/${TAG}_$F.log
WolframKernel -noprompt -script y104_dereq.wls $F $TAG $IV $C1 $C2 > $L 2>&1 || { echo "$F: equations failed" >> $L; exit 1; }
echo "$F $C1 $C2" > kf/${F}_$TAG/famline.txt
FS=$(ls -d allch_e/fs_*_sm | while read d; do [ -s $d/$F.m ] && { basename $d; break; }; done)
SLURM_ARRAY_TASK_ID=1 bash y103_cutrows.sh kf/${F}_$TAG/famline.txt $TAG $FS $S1 $T1 $Y1 >> $L 2>&1
