#!/bin/bash
# install_fixed_constants_F12_F16_F26.sh <F> <suf> (2026-12-19, notes 244(ba)): after the J2 fix, install the re-solved step-4 constants of F12/F16/F26,
# carry to _slnb (F12, F16), 240-digit transport tag=v240 (production command of 12-16).  Old files kept as *.pre_j2fix.
R=/u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0; cd $R || exit 1
F=$1; S=$2
for f in Kfam/${F}_sl_c166q.m Kfam/${F}_slnb_c166q.m Kfam/${F}${S}_tr200.m.v240; do [ -e $f ] && cp -p $f $f.pre_j2fix; done
cp -p Kfam/${F}_sl_c166r.m Kfam/${F}_sl_c166q.m || exit 1
if [ "$S" = "_slnb" ]; then WolframKernel -noprompt -script carry_constants_to_numerator_basis.wls $F || exit 2; fi
WolframKernel -noprompt -script transport_quark_channels_v1.wls $F $S '{1/3}' 96 240 40 tag=v240 || exit 3
ls -la Kfam/${F}${S}_tr200.m.v240; echo x414 $F done
