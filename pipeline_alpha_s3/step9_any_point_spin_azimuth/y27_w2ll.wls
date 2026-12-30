(* y27_w2ll (2026-12-23, notes 245(i), class 5): the one validation of the linear-linear gg blocks, at O(alphaS^2) (tree level for gg).
   omega_2 from K1fc_gg_L22_pt.m and K1fc_gg_L33_pt.m (y27_K1gg) as in y23_w2.  Both gluons linear: no collinear subtraction at this order
   (the azimuthal average of a traceless tensor vanishes), so (1) the eps^-1 coefficient must vanish and (2) the eps^0 coefficient, mapped to
   F_1, F_2, is the reference function Hgg {2,2}, {3,3} at s23 > 0 times ONE constant (the same for both pairs, both hats and all colour
   monomials; its value is the gq constant of y23_w2 up to the sign convention of gg).  env CTDIR, CTPT = s,t,s23. *)
$HistoryLength = 0; odir = Environment["CTDIR"]; ch = "gg";
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
Get[odir <> "x213g_kernels.m"]; Get[odir <> "x217_mpl2.m"]; 
{sv, tv, mv} = ToExpression["{" <> Environment["CTPT"] <> "}"]; kin0 = {sv, tv, mv}; xs = -tv/(mv - tv); zs = (sv - mv)/sv; projs = {"G", "PP"};
lowE[pl_] := Module[{cl = CoefficientList[pl, eps]}, First[FirstPosition[cl, x_ /; x =!= 0, {1}, {1}]] - 1];
LaunchKernels[ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "4"]];
DistributeDefinitions["Global`"];
(* omega_2 of the channel from a K file: <|p -> eps series through eps^1 (numbers times colour)|> *)
w2of[file_] := Module[{KK = Get[odir <> file], K, cen, cutKeys, Kpt, kp, nC, cuts, pref},
   K = KK["K"]; cen = KK["census"]; cutKeys = Select[Keys[cen], TrueQ[cen[#]["cut"]] &];
   If[AnyTrue[cutKeys, ! VectorQ[#, IntegerQ] &], Print["FAIL: cut master with raised indices"]; Exit[1]];
   Kpt = Association[Table[p -> Association[Table[key -> Together[K[ch][p][key] /. {s -> sv, t -> tv, s23 -> mv}], {key, Intersection[cutKeys, Keys[K[ch][p]]]}]], {p, projs}]];
   kp = Max[0, Max[Flatten[Table[lowE[Denominator[#]] - lowE[Numerator[#]] & /@ Values[Kpt[p]], {p, projs}]]]]; nC = 1 + kp;
   cuts = With[{n = nC, kk = kin0}, Association[ParallelMap[# -> Sum[Coefficient[cutG[#, kk, n], eps, k] eps^k, {k, -1, n}] &, Union @@ (Keys /@ Values[Kpt]), Method -> "FinestGrained"]]];
   If[! FreeQ[Values[cuts], Lreg], Print["FAIL: Lreg left in the cuts"]; Exit[1]];
   pref = Normal[Series[9 Exp[EulerGamma eps] Exp[-eps Log[mv]] Gamma[1 - eps]/Gamma[2 - 2 eps], {eps, 0, nC + kp + 2}]];
   Association[Table[p -> Module[{sr = Expand[pref Sum[Normal[Series[Kpt[p][key], {eps, 0, nC + 1}]] cuts[key], {key, Keys[Kpt[p]]}]], cl},
        cl = Table[Expand[gN[Coefficient[sr, eps, k], 40]], {k, -1 - kp, 1}];
        Print["  ", file, " ", p, ": orders below eps^-1 (must vanish): ", InputForm[Chop[N[Take[cl, kp], 10], 10^-25]]];
        Sum[cl[[k + 2 + kp]] eps^k, {k, -1, 1}]], {p, projs}]]];
w22 = w2of["K1fc_gg_L22_pt.m"]; stamp["omega_2 {2,2}"]; w33 = w2of["K1fc_gg_L33_pt.m"]; stamp["omega_2 {3,3}"];
mono[e_] := Association[Rule @@@ CoefficientRules[Expand[e SUNN^6], {SUNN, Nf, cm1, cm2}]];
Print["(1) eps^-1 of omega_2 (must vanish), relative to eps^0, per projection: {2,2} ", InputForm[Table[p -> N[Max[Abs[Values[mono[Coefficient[w22[p], eps, -1]]]]]/Max[Abs[Values[mono[Coefficient[w22[p], eps, 0]]]]], 5], {p, projs}]],
  "  {3,3} ", InputForm[Table[p -> N[Max[Abs[Values[mono[Coefficient[w33[p], eps, -1]]]]]/Max[Abs[Values[mono[Coefficient[w33[p], eps, 0]]]]], 5], {p, projs}]]];
xh = 1/(1 + sv);
fmap[R_] := <|"F1" -> Expand[-1/2 R["G"] + 2 xh^2 R["PP"]], "F2" -> Expand[12 xh^3 R["PP"] - xh R["G"]]|>;
f22 = fmap[Association[Table[p -> Coefficient[w22[p], eps, 0], {p, projs}]]]; f33 = fmap[Association[Table[p -> Coefficient[w33[p], eps, 0], {p, projs}]]];
ref = Get["/path/to/workdir/detector_test/nlo2/hats_final/Hgg_hat.m"];
num = {Q -> 1, mu -> 1, B -> 1, s -> sv, t -> tv, s23 -> mv};
refPart[r_, part_, pr_] := Module[{e = Lookup[ref[r][part], Key[pr], <||>], lam = ref["Lam"] /. num},
   If[e === <||>, 0, Expand[N[Total[KeyValueMap[(#1[[1]] lam^#1[[2]] #2) &, e]] /. {LP1 -> ref["LP1"], LP2 -> ref["LP2"]} /. Lam -> lam /. num /.
        {LG -> Log, LI -> PolyLog, cPi -> Pi, cE -> EulerGamma, cL2 -> Log[2], cZ3 -> Zeta[3]} /. {alphaS -> 1, eq2 -> 1, eq -> 1}, 30]]]];
refVal[r_, pr_] := refPart[r, "Regular", pr] + refPart[r, "L0", pr]/mv + refPart[r, "L1", pr] Log[mv]/mv;
Print["(2) eps^0 against the reference: mine/reference per colour monomial (one constant expected; reference monomials matched by descending power of SUNN):"];
Do[Module[{m = mono[bk[[2]][r]], rr = mono[refVal[r, bk[[1]]]], km, kr},
   km = SortBy[Keys[m], -#[[1]] &]; kr = SortBy[Keys[rr], -#[[1]] &];
   Print["  ", bk[[1]], " ", r, ": mine ", InputForm[N[KeySort[m], 15]], "\n      reference ", InputForm[N[KeySort[rr], 15]]];
   Print["    ratios ", InputForm[If[Length[km] === Length[kr], N[Table[m[km[[i]]]/rr[kr[[i]]], {i, Length[km]}], 20], "different numbers of monomials"]],
     "  (32 Pi^3 = ", N[32 Pi^3, 20], ")"]], {bk, {{{2, 2}, f22}, {{3, 3}, f33}}}, {r, {"F1", "F2"}}];
stamp["done"];
