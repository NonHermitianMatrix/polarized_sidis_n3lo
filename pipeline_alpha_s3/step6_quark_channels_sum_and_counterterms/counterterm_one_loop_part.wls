(* x215b_ct1 (2026-12-14, notes item 242(b); x215a without the Born colour factor cfB, fixed here): the omega_1 part of the full-colour counterterm of the channels qq (u -> u) and
   qqbar (u -> ubar) at the point (s, t, s23) = (3, -1/2, 1/3), Q = mu = 1.  Collecting the omega_1 terms of
      CT = (2 b0/eps) w2 - (1/eps) P (x) hat-w2 + [(P_in^2 + P_out^2 + b0 P)/(2 eps^2) + P_in P_out/eps^2 - P1/(2 eps)] (x) w1,
   hat-w2 = w2 - (b0/eps) w1 + (1/eps) P (x) w1,  P = P_in + P_out  (item 141, matrices in the flavour labels u, ubar, g):
      CT_1 = (3 b0/(2 eps^2)) P (x) w1 - (1/(2 eps^2)) P^2 (x) w1 - (1/(2 eps)) P1 (x) w1.
   Born entries (e40 world): w1_{uu} = w1_{ubar ubar} = channel qq, w1_{ug} = qg, w1_{gu} = w1_{g ubar} = gq, all others 0;
   w1 = 9 Res_{s23=0} K0 (born_fc.m), the same operator as w2 = 9 e^(gamma eps) Disc K1/(2 pi i).
   Line convolutions with w1 ~ delta(s23) as in m25b (InE, OutE, mixE), kernels with the colour outside all integrals.
   output nnlo/ct1.m = <|ch -> <|p -> <|"Pw1" -> eps^0..2, "P2w1" -> eps^0..2, "P1w1" -> eps^0..1, "CT1" -> eps^-2..0|>|>|> *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/"; wp = 40;
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
Get[odir <> "splitting_kernels.m"];
{sv, tv, mv} = {3, -1/2, 1/3}; xs = -tv/(mv - tv); zs = (sv - mv)/sv;
nxz = <|"G" -> {0, 0}, "PP" -> {-2, 0}|>; projs = Keys[nxz];
bfc = Get[odir <> "born_fc.m"];
cfB = <|"qq" -> 2 kCF, "qg" -> 2 kCF, "gq" -> 1|>;
bsh = Association[Table[ch -> Association[Table[p -> Factor[Together[9 bfc[ch][p]/cfB[ch]]], {p, projs}]], {ch, Keys[cfB]}]];
If[! FreeQ[bsh, SUNN | Nf], Print["colour left in the Born shapes: ", InputForm[bsh]]; Abort[]];
Bf[ch_, p_][ss_, tt_] := bsh[ch][p] /. {s -> ss, t -> tt};
(* LO kernels "a<-b" as terms {colour, regular shape r, plus coefficient A, delta coefficient B}; time-like LO = space-like LO *)
kt = <|"u<-u" -> {{2 kCF, Function[x, -1 - x], 2, 3/2}}, "g<-u" -> {{2 kCF, Function[x, pgqF[x]], 0, 0}},
   "u<-g" -> {{1, Function[x, pqgF[x]], 0, 0}},
   "g<-g" -> {{4 kCA, Function[x, 1/x - 2 + x - x^2], 1, 0}, {kb0, Function[x, 0], 0, 1}}|>;
reg[tm_] := Function[x, tm[[2]][x] + tm[[3]]/(1 - x)];
ni[f_, a_, b_] := NIntegrate[f, {yy, a, b}, WorkingPrecision -> wp, PrecisionGoal -> 25, MaxRecursion -> 30];
inE[f_, ch_, p_] := f[xs] xs^(nxz[p][[1]] - 1) Bf[ch, p][xs (sv + 1) - 1, tv]/(mv - tv);
outE[f_, ch_, p_] := f[zs] zs^(nxz[p][[2]] - 1) Exp[2 eps Log[zs]] Bf[ch, p][sv, (tv + 1)/zs - 1]/sv;
ser[e_, n_] := Expand[N[Table[SeriesCoefficient[e, {eps, 0, k}], {k, 0, n}], wp]];
(* one kernel *)
k1v[k_] := Function[x, Sum[tm[[1]] reg[tm][x], {tm, kt[k]}]];
(* two kernels at x0 < 1 (verified against the closed form of p (x) p, scratchpad convchk.py) *)
plusC[g_, x0_] := ni[(g[yy] - g[1])/(1 - yy), x0, 1] + g[1] Log[1 - x0];
c2[t1_, t2_, x0_] := Module[{r1 = t1[[2]], A1 = t1[[3]], B1 = t1[[4]], r2 = t2[[2]], A2 = t2[[3]], B2 = t2[[4]]},
   ni[r1[yy] r2[x0/yy]/yy, x0, 1] + A1 plusC[Function[y, r2[x0/y]/y], x0] + A2 plusC[Function[y, r1[x0/y]/y], x0]
   + A1 A2 (2 Log[1 - x0] - Log[x0])/(1 - x0) + B1 reg[t2][x0] + B2 reg[t1][x0]];
k2v[k1_, k2_, x0_] := With[{v = Sum[t1[[1]] t2[[1]] c2[t1, t2, x0], {t1, kt[k1]}, {t2, kt[k2]}]}, Function[x, v]];
(* in-kernel t1 and out-kernel t2 on w1 of channel ch: one-dimensional integral on the curve s23(x, z) = 0 (m25b mixE) *)
mixS[t1_, t2_, ch_, p_] := Module[{nx = nxz[p][[1]], nz = nxz[p][[2]], spx, zeta, F, a1, a2, dz, Ig, sigp = 1 + sv - mv + tv, fn},
   spx[xi_] := xi (sv + 1) - 1; zeta[xi_] := (xi sigp - 1 - tv)/spx[xi];
   F[xi_] := xi^(nx - 1) zeta[xi]^(nz - 1) Exp[2 eps Log[zeta[xi]]] Bf[ch, p][spx[xi], (tv + 1)/zeta[xi] - 1]/spx[xi];
   a1 = t1[[3]] outE[reg[t2], ch, p]; a2 = t2[[3]] inE[reg[t1], ch, p]; dz[xi_] = -D[zeta[xi], xi];
   Ig[xi_] := reg[t1][xi] reg[t2][zeta[xi]] F[xi] - a1/(1 - xi) - a2 dz[xi]/(1 - zeta[xi]);
   Table[fn = Function[{xx}, Evaluate[SeriesCoefficient[Ig[xx], {eps, 0, n}]]]; ni[fn[yy], xs, 1], {n, 0, 2}] +
    ser[a1 Log[1 - xs] + a2 Log[1 - zs] + t1[[4]] outE[reg[t2], ch, p] + t2[[4]] inE[reg[t1], ch, p], 2]];
mixv[kin_, kout_, ch_, p_] := Sum[t1[[1]] t2[[1]] mixS[t1, t2, ch, p], {t1, kt[kin]}, {t2, kt[kout]}];
(* the entries of item 242(b); {kernel(s), Born channel} *)
spec = <|"qq" -> <|
     "in1" -> {{"u<-u", "qq"}, {"g<-u", "gq"}}, "out1" -> {{"u<-u", "qq"}, {"u<-g", "qg"}},
     "in2" -> {{"u<-u", "u<-u", "qq"}, {"u<-g", "g<-u", "qq"}, {"g<-u", "u<-u", "gq"}, {"g<-g", "g<-u", "gq"}},
     "out2" -> {{"u<-u", "u<-u", "qq"}, {"u<-g", "g<-u", "qq"}, {"u<-u", "u<-g", "qg"}, {"u<-g", "g<-g", "qg"}},
     "mix" -> {{"u<-u", "u<-u", "qq"}, {"u<-u", "u<-g", "qg"}, {"g<-u", "u<-u", "gq"}},
     "P1in" -> {{"u<-u", "qq"}, {"g<-u", "gq"}}, "P1out" -> {{"u<-u", "qq"}, {"u<-g", "qg"}}|>,
   "qqbar" -> <|
     "in1" -> {{"g<-u", "gq"}}, "out1" -> {{"u<-g", "qg"}},
     "in2" -> {{"u<-g", "g<-u", "qq"}, {"g<-u", "u<-u", "gq"}, {"g<-g", "g<-u", "gq"}},
     "out2" -> {{"u<-g", "g<-u", "qq"}, {"u<-u", "u<-g", "qg"}, {"u<-g", "g<-g", "qg"}},
     "mix" -> {{"g<-u", "u<-u", "gq"}, {"u<-u", "u<-g", "qg"}},
     "P1in" -> {{"ub<-u", "qq"}, {"g<-u", "gq"}}, "P1out" -> {{"ub<-u", "qq"}, {"u<-g", "qg"}}|>|>;
one[c_, p_] := Module[{sp = spec[c], pw, p2, p1, i2, o2},
   pw = ser[Sum[cfB[e[[2]]] inE[k1v[e[[1]]], e[[2]], p], {e, sp["in1"]}] + Sum[cfB[e[[2]]] outE[k1v[e[[1]]], e[[2]], p], {e, sp["out1"]}], 2];
   i2 = Sum[cfB[e[[3]]] inE[k2v[e[[1]], e[[2]], xs], e[[3]], p], {e, sp["in2"]}];
   o2 = Sum[cfB[e[[3]]] outE[k2v[e[[1]], e[[2]], zs], e[[3]], p], {e, sp["out2"]}];
   p2 = ser[i2 + o2, 2] + 2 Sum[cfB[e[[3]]] mixv[e[[1]], e[[2]], e[[3]], p], {e, sp["mix"]}];
   p1 = ser[Sum[cfB[e[[2]]] inE[P1S[e[[1]]], e[[2]], p], {e, sp["P1in"]}] + Sum[cfB[e[[2]]] outE[P1T[e[[1]], wp], e[[2]], p], {e, sp["P1out"]}], 1];
   <|"Pw1" -> pw, "P2w1" -> Expand[p2], "P1w1" -> p1,
     "CT1" -> Expand[{3 kb0/2 pw[[1]] - p2[[1]]/2, 3 kb0/2 pw[[2]] - p2[[2]]/2 - p1[[1]]/2, 3 kb0/2 pw[[3]] - p2[[3]]/2 - p1[[2]]/2}]|>];
LaunchKernels[4];
DistributeDefinitions["Global`"];
jobs = Tuples[{Keys[spec], projs}];
res = Association[ParallelMap[# -> one @@ # &, jobs, Method -> "FinestGrained"]];
out = Association[Table[c -> Association[Table[p -> res[{c, p}], {p, projs}]], {c, Keys[spec]}]];
Put[out, odir <> "ct1.m"];
Do[Print[c, " ", p, ":"]; Do[Print["   ", q, ": ", InputForm[N[Collect[out[c][p][q], {SUNN, Nf}], 16]]], {q, {"Pw1", "P2w1", "P1w1", "CT1"}}], {c, Keys[spec]}, {p, projs}];
stamp["done"];
