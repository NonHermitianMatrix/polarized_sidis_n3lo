#!/bin/bash
# job_export_line_integrands.sh: job script: writes the integrands of all lines
# job_export_line_integrands.sh <chunks>: array task a exports the lines a, a+chunks, a+2 chunks, .. of x530/list.txt -> ctx/61o20_m13o25_3o10<set>/dump/
D=/path/to/workdir/detector_test/nnlo; NC=$1; module load mathematica/15.0
awk -v a=$SLURM_ARRAY_TASK_ID -v n=$NC '(NR-1)%n==a-1' $D/x530/list.txt | while read SET SC ZS PS L K C P; do
  [ $SET = - ] && SET=; [ $PS = - ] && PS=; O=$D/ctx/61o20_m13o25_3o10$SET; mkdir -p $O/dump $O/logs
  [ $SC$SET = qo ] && { O=$D/ctx/61o20_m13o25_3o10.qo; mkdir -p $O/dump $O/logs; }
  B=${L}_${K/<-/_}_${C}_$P; [ -s $O/dump/$B.txt ] && continue
  export CTDIR=$D/pt_61o20_m13o25_3o10$PS/ CTOUT=$O/ CTPT='61/20,-13/25,3/10' X220_SGG=1 CTDIG=60 ZSET=$ZS CTSET=$ZS
  cd $O; WolframKernel -noprompt -script $D/x530/x530_$SC.wls $L "$K" $C $P > logs/$B.log 2>&1 < /dev/null
  grep -q "dump written" logs/$B.log && echo "ok $SET $B" || echo "FAIL $SET $B: $(grep -m1 -E 'FAIL|::' logs/$B.log)"
done
