(* y35_w2gg (2026-12-23, notes 245(i), class 3) = y31_w2 for the channel gg: the one validation of the gg helicity block at O(alphaS^2)
   and the sign sigma_gg.  omega_2 from K1fc_gg_pt.m (UU) and K1fc_gg_HH_pt.m (block, y35_K1gg, sigma = 1) of the point directory; lines
   in u<-g (x) Born qg and out g<-u (x) Born gq, each times 2 (1 + cm2) (quark and antiquark, all flavours).  Expected: UU c_i = kappa;
   block c_i = kappa sigma_gg sigma_Born(i); finite part block/reference {4,4} = sigma_gg.  Former header follows. *)
(* y31_w2 (2026-12-23, notes 245(i), class 3): the one validation of the helicity insertion (blocks HH of y30_raw1_hel / y31_K1, sign
   sigma = 1 in the files), at O(alphaS^2), channels qq, qqbar, gq, qg, against the reference pair {4,4} (helicity on both legs).
   omega_2 = 9 e^(gamma eps) s23^-eps Gamma(1-eps)/Gamma(2-2eps) Sum_cut K_j C_j as y23_w2, for UU (K1fc4.m) and for the block
   (K1fc4_HH.m).  Counterterm lines L_i = kernel (x) omega_1 as in y23_w2 (Born shapes 9 i sB born/cfB with their eps dependence,
   z^(2 eps) on the outgoing line), helicity kernels at leading order (aS/(4 pi)), x < 1:
     u<-u  2 CF [(1+x^2)/(1-x) + 4 eps (1-x)]   (the eps term is the helicity restoration of hep-ph/9612250 Eqs. (46), (47): the
           counterterm of a quark-to-quark helicity transition is -(1/eps) [DeltaP_qq + 4 CF eps (1-z)] (x) Born, space- and time-like)
     g<-u  2 CF (2-x),   u<-g  2x-1,   g<-g  4 CA [1/(1-x) - 2x + 1]
   (1) pole: eps^-1 of omega_2 = -Sum_i c_i L_i|eps^0, c_i fitted per line over all projections and colour monomials (least squares).
       UU: every c_i = kappa of the channel.  Block: c_i = kappa sigma_channel sigma_Born(i) = +1 or -1 exactly; this fixes the signs.
   (2) finite: R = omega_2|eps^0 + Sum_i c_i L_i|eps^1, F_1 = -1/2 R_G + 2 xh^2 R_PP, F_2 = 12 xh^3 R_PP - xh R_G, per colour monomial,
       normalised to the leading UU monomial, against the reference at s23 > 0 (Regular + L0/s23 + L1 ln(s23)/s23, B = mu = Q = 1) of
       nlo2/hats_final/H<ch>_hat.m, pairs {1,1} and {4,4}: mine/reference = 1 (UU) and = sigma_channel (block).
   env CTDIR (inputs), CTPT = s,t,s23. *)
$HistoryLength = 0; odir = Environment["CTDIR"];
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
Get[odir <> "x213g_kernels.m"]; Get[odir <> "x217_mpl2.m"];
{sv, tv, mv} = ToExpression["{" <> Environment["CTPT"] <> "}"]; kin0 = {sv, tv, mv}; xs = -tv/(mv - tv); zs = (sv - mv)/sv; projs = {"G", "PP"};
chs = {"gg"}; colR = {kCF -> (SUNN^2 - 1)/(2 SUNN), kCA -> SUNN};
lowE[pl_] := Module[{cl = CoefficientList[pl, eps]}, First[FirstPosition[cl, x_ /; x =!= 0, {1}, {1}]] - 1];
LaunchKernels[ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "4"]];
DistributeDefinitions["Global`"];
(* omega_2 of a channel from a K file: <|p -> eps series through eps^1 (numbers times colour)|> *)
w2of[KK_, ch_, file_] := Module[{K, cen, cutKeys, Kpt, kp, nC, cuts, pref},
   K = KK["K"]; cen = KK["census"]; cutKeys = Select[Keys[cen], TrueQ[cen[#]["cut"]] &];
   If[AnyTrue[cutKeys, ! VectorQ[#, IntegerQ] &], Print["FAIL: cut master with raised indices"]; Exit[1]];
   Kpt = Association[Table[p -> Association[Table[key -> Together[K[ch][p][key] /. {s -> sv, t -> tv, s23 -> mv}], {key, Intersection[cutKeys, Keys[K[ch][p]]]}]], {p, projs}]];
   kp = Max[0, Max[Flatten[Table[lowE[Denominator[#]] - lowE[Numerator[#]] & /@ Values[Kpt[p]], {p, projs}]]]]; nC = 1 + kp;
   cuts = With[{n = nC, kk = kin0}, Association[ParallelMap[# -> Sum[Coefficient[cutG[#, kk, n], eps, k] eps^k, {k, -1, n}] &, Union @@ (Keys /@ Values[Kpt]), Method -> "FinestGrained"]]];
   If[! FreeQ[Values[cuts], Lreg], Print["FAIL: Lreg left in the cuts"]; Exit[1]];
   pref = Normal[Series[9 Exp[EulerGamma eps] Exp[-eps Log[mv]] Gamma[1 - eps]/Gamma[2 - 2 eps], {eps, 0, nC + kp + 2}]];
   Association[Table[p -> Module[{sr = Expand[pref Sum[Normal[Series[Kpt[p][key], {eps, 0, nC + 1}]] cuts[key], {key, Keys[Kpt[p]]}]], cl},
        cl = Table[Expand[gN[Coefficient[sr, eps, k], 40] /. colR], {k, -1 - kp, 1}];
        Print["  ", file, " ", ch, " ", p, ": orders below eps^-1 (must vanish): ", InputForm[Chop[N[Take[cl, kp], 10], 10^-25]]];
        Sum[cl[[k + 2 + kp]] eps^k, {k, -1, 1}]], {p, projs}]]];
(* counterterm lines *)
nxz = <|"G" -> {0, 0}, "PP" -> {-2, 0}|>;
cfB = <|"qq" -> 2 kCF, "qg" -> 2 kCF, "gq" -> 1|>; sB = <|"qq" -> 1, "qg" -> 1, "gq" -> -1|>;
ktU = <|"u<-u" -> {{2 kCF, Function[x, -1 - x], 2}}, "g<-u" -> {{2 kCF, Function[x, pgqF[x]], 0}}, "u<-g" -> {{1, Function[x, pqgF[x]], 0}},
   "g<-g" -> {{4 kCA, Function[x, 1/x - 2 + x - x^2], 1}}|>;
ktH = <|"u<-u" -> {{2 kCF, Function[x, -1 - x + 4 eps (1 - x)], 2}}, "g<-u" -> {{2 kCF, Function[x, 2 - x], 0}}, "u<-g" -> {{1, Function[x, 2 x - 1], 0}},
   "g<-g" -> {{4 kCA, Function[x, 1 - 2 x], 1}}|>;
k1v[kt_, k_] := Function[x, Sum[tm[[1]] (tm[[2]][x] + tm[[3]]/(1 - x)), {tm, kt[k]}]];
lineOf[bfc_, kt_, {side_, kern_, c_}, p_] := Module[{bsh = Factor[Together[9 I sB[c] bfc[c][p]/cfB[c]]], f = k1v[kt, kern]},
   Expand[N[Normal[Series[cfB[c] If[side === "in", f[xs] xs^(nxz[p][[1]] - 1) (bsh /. {s -> xs (sv + 1) - 1, t -> tv})/(mv - tv),
          f[zs] zs^(nxz[p][[2]] - 1) Exp[2 eps Log[zs]] (bsh /. {s -> sv, t -> (tv + 1)/zs - 1})/sv], {eps, 0, 1}]] /. colR, 40]]];
lines = <|"qq" -> {{"in", "u<-u", "qq"}, {"in", "g<-u", "gq"}, {"out", "u<-u", "qq"}, {"out", "u<-g", "qg"}}, "qqbar" -> {{"in", "g<-u", "gq"}, {"out", "u<-g", "qg"}},
   "gq" -> {{"in", "u<-g", "qq"}, {"in", "g<-g", "gq"}, {"out", "u<-u", "gq"}}, "qg" -> {{"in", "u<-u", "qg"}, {"out", "g<-u", "qq"}, {"out", "g<-g", "qg"}},
   "gg" -> {{"in", "u<-g", "qg"}, {"out", "g<-u", "gq"}}|>;
mono[e_] := Association[Rule @@@ CoefficientRules[Expand[e SUNN^6], {SUNN, Nf, cm1, cm2}]];
(* fit of the line coefficients: rows = {projection, monomial} *)
fitOf[w_, L_] := Module[{rows, A, b, c},
   rows = Flatten[Table[With[{bm = mono[Coefficient[w[p], eps, -1]], am = (mono[-Coefficient[#[p], eps, 0]] &) /@ L},
       Table[{Lookup[#, Key[m], 0] & /@ am, Lookup[bm, Key[m], 0]}, {m, Union[Keys[bm], Flatten[Keys /@ am, 1]]}]], {p, projs}], 1];
   A = rows[[All, 1]]; b = rows[[All, 2]]; c = LeastSquares[A, b];
   {c, Max[Abs[A . c - b]]/Max[Abs[b]], Length[rows]}];
snap[c_] := If[Abs[c - Round[Re[c]]] < 10^-12, Round[Re[c]], c];
KU = Get[odir <> "K1fc_gg_pt.m"]; KX = Get[odir <> "K1fc_gg_HH_pt.m"]; bU = Get[odir <> "born_fc.m"]; bX = Get[odir <> "born_fc_HH.m"];
xh = 1/(1 + sv);
fmap[R_] := <|"F1" -> Expand[-1/2 R["G"] + 2 xh^2 R["PP"]], "F2" -> Expand[12 xh^3 R["PP"] - xh R["G"]]|>;
num = {Q -> 1, mu -> 1, B -> 1, s -> sv, t -> tv, s23 -> mv};
top[m_] := With[{k0 = Select[Keys[m], #[[2 ;;]] === {0, 0, 0} &]}, First[SortBy[k0, -#[[1]] &]]];
Do[Module[{wU, wX, LU, LX, fU, fX, cU, cX, RU, RX, FU, FX, ref, refPart, refVal},
   Print["================ channel ", ch];
   wU = w2of[KU, ch, "K1fc4.m"]; stamp["omega_2 UU"]; wX = w2of[KX, ch, "K1fc4_HH.m"]; stamp["omega_2 block HH"];
   LU = Function[ln, Association[Table[p -> Expand[2 (1 + cm2) lineOf[bU, ktU, ln, p]], {p, projs}]]] /@ lines[ch];
   LX = Function[ln, Association[Table[p -> Expand[2 (1 + cm2) lineOf[bX, ktH, ln, p]], {p, projs}]]] /@ lines[ch];
   fU = fitOf[wU, LU]; fX = fitOf[wX, LX];
   Print["(1) pole fit, lines ", InputForm[lines[ch]]];
   Print["   UU:    c = ", InputForm[N[fU[[1]], 20]], "   relative residual ", ScientificForm[N[fU[[2]], 3]], "   rows ", fU[[3]]];
   Print["   block: c = ", InputForm[N[fX[[1]], 20]], "   relative residual ", ScientificForm[N[fX[[2]], 3]], "   rows ", fX[[3]]];
   cU = snap /@ fU[[1]]; cX = snap /@ fX[[1]];
   RU = Association[Table[p -> Expand[Coefficient[wU[p], eps, 0] + Sum[cU[[i]] Coefficient[LU[[i]][p], eps, 1], {i, Length[LU]}]], {p, projs}]];
   RX = Association[Table[p -> Expand[Coefficient[wX[p], eps, 0] + Sum[cX[[i]] Coefficient[LX[[i]][p], eps, 1], {i, Length[LX]}]], {p, projs}]];
   FU = fmap[RU]; FX = fmap[RX];
   ref = Get["/path/to/workdir/detector_test/nlo2/hats_final/H" <> ch <> "_hat.m"];
   refPart[r_, part_, pr_] := Module[{e = Lookup[ref[r][part], Key[pr], <||>], lam = ref["Lam"] /. num},
     If[e === <||>, 0, Expand[N[Total[KeyValueMap[(#1[[1]] lam^#1[[2]] #2) &, e]] /. {LP1 -> ref["LP1"], LP2 -> ref["LP2"]} /. Lam -> lam /. num /.
          {LG -> Log, LI -> PolyLog, cPi -> Pi, cE -> EulerGamma, cL2 -> Log[2], cZ3 -> Zeta[3]} /. {alphaS -> 1, eq2 -> 1, eq -> 1}, 30]]]];
   refVal[r_, pr_] := refPart[r, "Regular", pr] + refPart[r, "L0", pr]/mv + refPart[r, "L1", pr] Log[mv]/mv;
   Print["(2) finite part against the reference, pairs {1,1} and {4,4}; reference spin pairs: ", InputForm[ref["SpinPairs"]]];
   Do[Module[{mU = mono[FU[r]], mX = mono[FX[r]], r11 = mono[refVal[r, {1, 1}]], rX = mono[refVal[r, {4, 4}]], tU, tR, sh},
     tU = top[mU]; tR = top[r11]; sh = tU - tR;
     Print[r, ": mine UU ", InputForm[N[mU, 15]], "\n    mine block ", InputForm[N[mX, 15]], "\n    reference {1,1} ", InputForm[N[r11, 15]], "\n    reference {4,4} ", InputForm[N[rX, 15]]];
     Print["  ", r, " UU, mine/reference (1 expected): ", InputForm[Table[m -> If[KeyExistsQ[r11, m - sh], N[(mU[m]/mU[tU])/(r11[m - sh]/r11[tR]), 20], "not in the reference"], {m, Keys[mU]}]]];
     Print["  ", r, " block, mine/reference (one sign expected): ", InputForm[Table[m -> If[KeyExistsQ[rX, m - sh], N[(mX[m]/mU[tU])/(rX[m - sh]/r11[tR]), 20], "not in the reference"], {m, Keys[mX]}]]]], {r, {"F1", "F2"}}];
   stamp["channel ", ch, " done"]], {ch, chs}];
stamp["done"];
