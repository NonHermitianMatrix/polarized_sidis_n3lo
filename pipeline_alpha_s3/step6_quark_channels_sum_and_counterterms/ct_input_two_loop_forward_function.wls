(* x217a2_w2G = x217a_w2G with multiple_polylog_library.m (empty-word fix).
   x217a_w2G (2026-12-14, notes item 242(k)): omega_2 = 9 e^(gamma eps) s23^-eps Gamma(1-eps)/Gamma(2-2eps) Sum_{cut masters} K_j C_j
   at (s, t, s23) = (3, -1/2, 1/3) in closed form (C_j from the one-line formulas as multiple polylogarithms, x217_mpl.m), channels qq, qqbar,
   gq, qg (K1fc4.m).  Normalization check, exact: the eps^-1 pole of omega_2 equals -kappa (P_in + P_out) (x) omega_1 (LO kernels at the
   collinear points, x215b spec; gq, qg as item 242(b)) with one kappa for all channels, projections and colour monomials.
   Engine checks: gEval vs GeneralizedPolyLog (weight 2); massless triangle vs -(1-2eps)/(2 eps a); one massive triangle and one box
   vs the eps-coefficients of the one-line integrals.
   output nnlo/w2G.m = <|"w2" -> <|{ch, p} -> {eps^(-1-kp) .. eps^1, exact}|>, "kappa" -> .., "cuts" -> <|key -> exact series|>|> *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/"; prec = 30;
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
Get[odir <> "splitting_kernels.m"]; Get[odir <> "multiple_polylog_library.m"];
{sv, tv, mv} = {3, -1/2, 1/3}; kin0 = {sv, tv, mv}; xs = -tv/(mv - tv); zs = (sv - mv)/sv;
(* engine checks *)
Print["gEval vs GeneralizedPolyLog: ", N[gEval[{{5/2, -3/2}, {-3/2, 1}}, 25] - {-0.15240289330048467295698003719582630006`25, -0.44928297447128166446473340237631947363`25}, 5]];
KK = Get[odir <> "K1fc4.m"]; K = KK["K"]; cen = KK["census"];
chs = {"qq", "qqbar", "gq", "qg"}; projs = {"G", "PP"};
cutKeys = Select[Keys[cen], TrueQ[cen[#]["cut"]] &];
Print["cut masters: ", InputForm[cutKeys]];
If[AnyTrue[cutKeys, ! VectorQ[#, IntegerQ] &], Print["FAIL: cut master with raised indices ", InputForm[Select[cutKeys, ! VectorQ[#, IntegerQ] &]]]; Exit[1]];
lowE[pl_] := Module[{cl = CoefficientList[pl, eps]}, First[FirstPosition[cl, x_ /; x =!= 0, {1}, {1}]] - 1];
Kpt = Association[Table[{ch, p} -> Association[Table[key -> Together[K[ch][p][key] /. {s -> sv, t -> tv, s23 -> mv}],
       {key, Intersection[cutKeys, Keys[K[ch][p]]]}]], {ch, chs}, {p, projs}]];
kp = Max[0, Max[Flatten[Table[lowE[Denominator[#]] - lowE[Numerator[#]] & /@ Values[Kpt[cp]], {cp, Keys[Kpt]}]]]];
nC = 1 + kp; Print["eps-pole order of the coefficients: ", kp, "; cuts through eps^", nC];
LaunchKernels[ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "4"]];
DistributeDefinitions["Global`"];
cuts = Association[ParallelMap[# -> Sum[Coefficient[cutG[#, kin0, nC], eps, k] eps^k, {k, -1, nC}] &, cutKeys, Method -> "FinestGrained"]];
If[! FreeQ[Values[cuts], Lreg], Print["FAIL: Lreg left in the cuts"]; Exit[1]];
stamp["cuts in closed form, words: ", Length[Union[Cases[Values[cuts], G[w_, 1] :> w, Infinity]]]];
(* engine checks against the one-line integrals (numerical, check only) *)
Module[{ml = Select[cutKeys, Length[#] == 3 && TrueQ[cdat[Complement[#, {1, 8}][[1]], kin0][[3]]] &],
   mv3 = Select[cutKeys, Length[#] == 3 && ! TrueQ[cdat[Complement[#, {1, 8}][[1]], kin0][[3]]] &], bx = Select[cutKeys, Length[#] == 4 &], a, b2, sg, kx, ky, ax, ay, b2y, c, sx, sy, W2, fo, ex, num},
  If[ml =!= {}, {a, b2} = Most[cdat[Complement[ml[[1]], {1, 8}][[1]], kin0]];
   Print["massless triangle ", ml[[1]], ": ", N[epsTrunc[cuts[ml[[1]]] - Normal[Series[-(1 - 2 eps)/(2 eps a), {eps, 0, nC}]], -1, nC], 5]]];
  If[mv3 =!= {}, {a, b2} = Most[cdat[Complement[mv3[[1]], {1, 8}][[1]], kin0]]; sg = Sign[a]; a = sg a;
   W2[u_] := u^2 (a^2 - b2) + 2 u (1 - u) a + (1 - u)^2;
   ex = Normal[Series[sg (1 - 2 eps) (1 - u)^(-2 eps) W2[u]^(-1 + eps), {eps, 0, nC}]];
   num = Table[NIntegrate[Coefficient[ex, eps, k], {u, 0, 1}, WorkingPrecision -> 40, PrecisionGoal -> 25], {k, 0, nC}];
   Print["massive triangle ", mv3[[1]], ": ", N[Rest[gN[epsTrunc[cuts[mv3[[1]]], -1, nC], 25]] - num, 5]]];
  If[bx =!= {}, {kx, ky} = Complement[bx[[1]], {1, 8}]; If[! TrueQ[cdat[kx, kin0][[3]]], {kx, ky} = {ky, kx}];
   {ax} = Take[cdat[kx, kin0], 1]; {ay, b2y} = Most[cdat[ky, kin0]]; sx = Sign[ax]; sy = Sign[ay];
   c = sx sy (ax ay - bbC[kx, ky, kin0]); ax = sx ax; ay = sy ay;
   W2[u_] := u^2 (ay^2 - b2y) + 2 u (1 - u) ay + (1 - u)^2;
   fo[u_] := W2[u]^eps/(u c + (1 - u) ax);
   ex = Normal[Series[sx sy (1 - 2 eps) (1 - u)^(-1 - 2 eps) (fo[u] - fo[1]), {eps, 0, nC}]];
   num = Table[NIntegrate[Coefficient[ex, eps, k], {u, 0, 1}, WorkingPrecision -> 40, PrecisionGoal -> 25], {k, 0, nC}]
     + Table[SeriesCoefficient[sx sy (1 - 2 eps) fo[1]/(-2 eps), {eps, 0, k}], {k, 0, nC}];
   Print["box ", bx[[1]], ": ", N[Rest[gN[epsTrunc[cuts[bx[[1]]], -1, nC], 25]] - num, 5]]]];
stamp["engine checks"];
(* omega_2 *)
pref = Normal[Series[9 Exp[EulerGamma eps] Exp[-eps Log[mv]] Gamma[1 - eps]/Gamma[2 - 2 eps], {eps, 0, nC + kp + 2}]];
w2 = Association[Table[cp -> Module[{sr = Expand[pref Sum[Normal[Series[Kpt[cp][key], {eps, 0, nC + 1}]] cuts[key], {key, Keys[Kpt[cp]]}]]},
       Table[Coefficient[sr, eps, k], {k, -1 - kp, 1}]], {cp, Keys[Kpt]}]];
stamp["omega_2 assembled"];
(* (P_in + P_out) (x) omega_1 at eps^0, exact (x215b kernels and normalization) *)
nxz = <|"G" -> {0, 0}, "PP" -> {-2, 0}|>;
bfc = Get[odir <> "born_fc.m"]; cfB = <|"qq" -> 2 kCF, "qg" -> 2 kCF, "gq" -> 1|>;
Bf[ch_, p_][ss_, tt_] := (9 bfc[ch][p]/cfB[ch] /. {eps -> 0, s -> ss, t -> tt});
kt = <|"u<-u" -> {{2 kCF, Function[x, -1 - x], 2}}, "g<-u" -> {{2 kCF, Function[x, pgqF[x]], 0}}, "u<-g" -> {{1, Function[x, pqgF[x]], 0}},
   "g<-g" -> {{4 kCA, Function[x, 1/x - 2 + x - x^2], 1}}|>;
k1v[k_] := Function[x, Sum[tm[[1]] (tm[[2]][x] + tm[[3]]/(1 - x)), {tm, kt[k]}]];
inE[f_, ch_, p_] := f[xs] xs^(nxz[p][[1]] - 1) Bf[ch, p][xs (sv + 1) - 1, tv]/(mv - tv);
outE[f_, ch_, p_] := f[zs] zs^(nxz[p][[2]] - 1) Bf[ch, p][sv, (tv + 1)/zs - 1]/sv;
spec1 = <|"qq" -> {{{"u<-u", "qq"}, {"g<-u", "gq"}}, {{"u<-u", "qq"}, {"u<-g", "qg"}}}, "qqbar" -> {{{"g<-u", "gq"}}, {{"u<-g", "qg"}}},
   "gq" -> {{{"u<-g", "qq"}, {"g<-g", "gq"}}, {{"u<-u", "gq"}}}, "qg" -> {{{"u<-u", "qg"}}, {{"g<-u", "qq"}, {"g<-g", "qg"}}}|>;
PW = Association[Table[{ch, p} -> Expand[Sum[cfB[e[[2]]] inE[k1v[e[[1]]], e[[2]], p], {e, spec1[ch][[1]]}] +
       Sum[cfB[e[[2]]] outE[k1v[e[[1]]], e[[2]], p], {e, spec1[ch][[2]]}] /. {kCF -> (SUNN^2 - 1)/(2 SUNN), kCA -> SUNN}], {ch, chs}, {p, projs}]];
mono[e_] := Association[Rule @@@ CoefficientRules[Expand[e SUNN^6], {SUNN, Nf, cm1, cm2}]];
rat[x_, y_] := If[FreeQ[{x, y}, G], RootReduce[x/y], N[gN[x, 20]/y, 15]];
ratios = Flatten[Table[With[{w = mono[w2[cp][[kp + 1]] /. {kCF -> (SUNN^2 - 1)/(2 SUNN), kCA -> SUNN}], pw = mono[-PW[cp]]},
     Table[{cp, m, If[Lookup[pw, Key[m], 0] =!= 0, rat[Lookup[w, Key[m], 0], pw[m]], {"w2 only", Lookup[w, Key[m], 0]}]}, {m, Union[Keys[w], Keys[pw]]}]], {cp, Keys[w2]}], 1];
Print["pole check, eps^-1 of omega_2 / (-(P_in + P_out) (x) omega_1) per {SUNN, Nf, cm1, cm2} monomial (SUNN^6 times):"];
Do[Print["  ", InputForm[r]], {r, ratios}];
If[kp > 0, Do[Print["  lower orders (must vanish) ", cp, ": ", InputForm[N[gN[Take[w2[cp], kp], 15], 10]]], {cp, Keys[w2]}]];
kap = Union[Select[ratios[[All, 3]], ! ListQ[#] &]];
Print["kappa: ", InputForm[kap], If[Length[kap] == 1, "  UNIVERSAL", "  NOT UNIVERSAL"]];
Do[Print[cp, ": omega_2 eps^-1..1 = ", InputForm[N[gN[Take[w2[cp], -3], prec], 20]]], {cp, Keys[w2]}];
Put[<|"w2" -> w2, "kappa" -> kap, "cuts" -> cuts, "PW" -> PW|>, odir <> "w2G.m"];
stamp["done"];
