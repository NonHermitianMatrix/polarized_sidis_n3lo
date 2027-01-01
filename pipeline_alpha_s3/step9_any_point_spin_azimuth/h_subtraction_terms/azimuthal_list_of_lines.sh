#!/bin/bash
# azimuthal_list_of_lines.sh: List of the line integrals of a set.
# azimuthal_list_of_lines.sh <set> (2026-12-28): list line|kernel|channel|projection of the collinear lines of a z set (kernel types and channels as azimuthal_sets.m)
case $1 in
 UUz) I=U; O=U; P="PK KK"; C="qq qqbar qg gq gg qp qpb qqS qbS";; EI) I=H; O=U; P="EP EK"; C="qq qqbar qg gq gg qp qpb qqS qbS";; EO) I=U; O=H; P="EP EK"; C="qq qqbar qg gq gg qp qpb";;
 HHz) I=H; O=H; P="PK KK"; C="qq qqbar qg gq gg qp qpb";; LIz) I=L; O=U; P="PK KK"; C="gq gg";; LOz) I=U; O=L; P="PK KK"; C="qg gg";;
 L2z|L3z) I=L; O=L; P="PK KK"; C="gg";; XXz) I=T; O=T; P="PK KK"; C="qq qqbar";; UUg) I=U; O=U; P="G PP"; C="qqS qbS";; *) exit 1;; esac
ok() { case $1 in L) [ "$2" = "g<-g" ];; T) [ "$2" = "u<-u" ];; U) [ "$2" != "z<-z" ];; H) true;; esac; }
while IFS='|' read c ln k ch; do [[ " $C " = *" $c "* ]] || continue
  [ $ln = in ] && ty=$I || ty=$O; ok $ty "$k" || continue; for p in $P; do echo "$ln|$k|$ch|$p"; done; done <<'L' | sort -u
qq|in|u<-u|qq
qq|in|z<-z|qq
qq|in|g<-u|gq
qq|out|u<-u|qq
qq|out|z<-z|qq
qq|out|u<-g|qg
qqbar|in|u<-u|qqbar
qqbar|in|z<-z|qqbar
qqbar|in|g<-u|gq
qqbar|out|u<-u|qqbar
qqbar|out|z<-z|qqbar
qqbar|out|u<-g|qg
qp|in|u<-u|qp
qp|in|z<-z|qp
qp|out|u<-u|qp
qp|out|z<-z|qp
qpb|in|u<-u|qpb
qpb|in|z<-z|qpb
qpb|out|u<-u|qpb
qpb|out|z<-z|qpb
qqS|in|u<-u|qqS
qqS|in|z<-z|qqS
qqS|out|u<-u|qqS
qqS|out|z<-z|qqS
qbS|in|u<-u|qbS
qbS|in|z<-z|qbS
qbS|out|u<-u|qbS
qbS|out|z<-z|qbS
qp|in|g<-u|gq
qp|out|u<-g|qg
qpb|in|g<-u|gq
qpb|out|u<-g|qg
qg|in|u<-u|qg
qg|in|z<-z|qg
qg|in|g<-u|gg
qg|out|g<-g|qg
qg|out|g<-u|qall
gq|in|g<-g|gq
gq|in|u<-g|allq
gq|out|u<-u|gq
gq|out|z<-z|gq
gq|out|u<-g|gg
gg|in|g<-g|gg
gg|in|u<-g|qg
gg|out|g<-g|gg
gg|out|g<-u|gq
L
