(* check_transversity_qqbar.wls: A check of this set at O(alpha_s^2), called by the chain. *)
(* check_transversity_qqbar (2026-12-23, notes 245(i)): one check of the transversity insertion for the detected antiquark.  At O(alphaS^2) the channel
   qqbar has no Born term, so omega_2 (x216a: 9 e^(gamma eps) s23^-eps Gamma(1-eps)/Gamma(2-2eps) Sum_cut K_j C_j) at eps^0 is the
   function itself.  With F_1 = -1/2 R_G + 2 xh^2 R_PP, F_2 = 12 xh^3 R_PP - xh R_G the ratio XX/UU (K1fc_xb.m over K1fc4.m) per colour
   monomial must equal the ratio {2,2}/{1,1} of the Regular part of the reference file nlo2/hats_final/Hqqbar_hat.m at the same point. *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
Get[odir <> "splitting_kernels.m"]; Get[odir <> "one_loop_cut_integrals.m"];
{sv, tv, mv} = {3, -1/2, 1/3}; kin0 = {sv, tv, mv}; projs = {"G", "PP"};
lowE[pl_] := Module[{cl = CoefficientList[pl, eps]}, First[FirstPosition[cl, x_ /; x =!= 0, {1}, {1}]] - 1];
LaunchKernels[ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "4"]];
w2of[file_] := Module[{KK = Get[odir <> file], K, cen, cutKeys, Kpt, kp, nC, cuts, toS, pref},
   K = KK["K"]; cen = KK["census"];
   cutKeys = Select[Keys[cen], TrueQ[cen[#]["cut"]] &];
   If[AnyTrue[cutKeys, ! ListQ[#] || #[[1]] === "X" &], Print["FAIL: cut master with raised indices"]; Exit[1]];
   Kpt = Association[Table[p -> Association[Table[key -> Together[K["qqbar"][p][key] /. {s -> sv, t -> tv, s23 -> mv}],
         {key, Intersection[cutKeys, Keys[K["qqbar"][p]]]}]], {p, projs}]];
   kp = Max[0, Max[Flatten[Table[lowE[Denominator[#]] - lowE[Numerator[#]] & /@ Values[Kpt[p]], {p, projs}]]]]; nC = 1 + kp;
   DistributeDefinitions["Global`"];
   cuts = Association[ParallelMap[# -> cutC[#, kin0, nC] &, cutKeys, Method -> "FinestGrained"]];
   toS[c_] := Sum[c[[k + 2]] eps^k, {k, -1, nC}] + O[eps]^(nC + 1);
   pref = Series[9 Exp[EulerGamma eps] Exp[-eps Log[mv]] Gamma[1 - eps]/Gamma[2 - 2 eps], {eps, 0, nC + kp + 2}];
   Association[Table[p -> Module[{sr = pref Sum[Series[Kpt[p][key], {eps, 0, nC + 1}] toS[cuts[key]], {key, Keys[Kpt[p]]}]},
        Print["  ", file, " ", p, ": pole orders eps^", -1 - kp, "..eps^-1 (must vanish): ", InputForm[Chop[N[Table[Expand[SeriesCoefficient[sr, k]], {k, -1 - kp, -1}], 12], 10^-14]]];
        Expand[N[SeriesCoefficient[sr, 0], 30]]], {p, projs}]]];
wU = w2of["K1fc4.m"]; stamp["UU"]; wX = w2of["K1fc_xb.m"]; stamp["XX"];
xh = 1/(1 + sv);
fmap[w_] := <|"F1" -> Expand[-1/2 w["G"] + 2 xh^2 w["PP"]], "F2" -> Expand[12 xh^3 w["PP"] - xh w["G"]]|>;
mono[e_] := Association[Rule @@@ CoefficientRules[Expand[e SUNN^6], {SUNN, Nf, cm1, cm2}]];
fU = fmap[wU]; fX = fmap[wX];
ref = Get["/path/to/workdir/detector_test/nlo2/hats_final/Hqqbar_hat.m"];
num = {Q -> 1, s -> sv, t -> tv, s23 -> mv};
refVal[r_, pr_] := Module[{e = ref[r]["Regular"][pr], lam = ref["Lam"] /. num},
   Expand[N[Total[KeyValueMap[(#1[[1]] lam^#1[[2]] #2) &, e]] /. {LP1 -> ref["LP1"], LP2 -> ref["LP2"]} /. Lam -> lam /. num /.
       {LG -> Log, LI -> PolyLog, cPi -> Pi, cE -> EulerGamma, cL2 -> Log[2], cZ3 -> Zeta[3]} /. {alphaS -> 1, eq2 -> 1}, 30]]];
top[m_] := Max[Select[Keys[m], #[[2 ;;]] === {0, 0, 0} &][[All, 1]]];
Do[Module[{mU = mono[fU[r]], mX = mono[fX[r]], r11 = mono[refVal[r, {1, 1}]], r22 = mono[refVal[r, {2, 2}]], tU, tR, sh},
   Print[r, ": mine UU ", InputForm[N[mU, 15]], "\n    mine XX ", InputForm[N[mX, 15]], "\n    reference {1,1} ", InputForm[N[r11, 15]], "\n    reference {2,2} ", InputForm[N[r22, 15]]];
   tU = top[mU]; tR = top[r11]; sh = {tU - tR, 0, 0, 0};
   (* both sides normalised to their own leading UU monomial; the powers of SUNN are aligned by the shift sh *)
   Print["  ", r, " UU, mine/reference (1 expected): ", InputForm[Table[m -> If[KeyExistsQ[r11, m - sh], N[(mU[m]/mU[{tU, 0, 0, 0}])/(r11[m - sh]/r11[{tR, 0, 0, 0}]), 20], "not in the reference"], {m, Keys[mU]}]]];
   Print["  ", r, " XX, mine/reference (1 expected; -1 = sign of the antiquark spin vector): ", InputForm[Table[m -> If[KeyExistsQ[r22, m - sh], N[(mX[m]/mU[{tU, 0, 0, 0}])/(r22[m - sh]/r11[{tR, 0, 0, 0}]), 20], "not in the reference"], {m, Keys[mX]}]]]], {r, {"F1", "F2"}}];
stamp["done"];
