(* n11_hat (2026-12-04): closed-form O(as^2) F1/F2 hats of one channel by the new method, one formula in t for both branches:
     real emission  : real_s/ (n10: Sum_Phi Phi x rational function),
     one loop       : virt_<ch>.m (n07; core channels Hqq, Hqg, Hgq),
     algebra        : Born, S11 collinear counterterms, S15 scheme term, fragmentation-measure term (from the S11 FF routes).
   Output hats_new/<ch>_hat.m, then a numerical comparison with the reference hats at one point per branch.
   Usage: WolframKernel -script step5_assemble_hats.wls <channel> *)
$HistoryLength = 0;
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"]; $FeynCalcStartupMessages = False; Get["FeynCalc`"];
Get["/u/scratch/r/rushil/detector_test/nlo2/library_angular_integrals.wl"]; Get["/u/scratch/r/rushil/detector_test/nlo2/library_endpoint_s23_to_0.wl"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ch = args[[1]];
base = "/u/scratch/r/rushil/sidis_full/polarized_SIDIS/" <> ch <> "/"; mydir = "/u/scratch/r/rushil/detector_test/nlo2/";
core = MemberQ[{"Hqq", "Hqg", "Hgq"}, ch];
(* accepted final records (channel READMEs): with an external gluon the subtraction is the native dimensional operator with the
   CDR MS completion (s11_msbar_result; Hgg: s11_native_result), and the scheme record / finite assembly are the matching ones *)
get[f_] := With[{r = Get[base <> f]}, If[! AssociationQ[r], Print["cannot load ", f]; Abort[]]; r];
s11File = Which[MemberQ[{"Hqg", "Hgq"}, ch], "s11_msbar_result", ch === "Hgg", "s11_native_result", True, "s11_result"] <> "/s11_result.wl";
schemeFile = If[MemberQ[{"Hqg", "Hgq"}, ch], "s15_msbar_scheme_result", "s15_scheme_result"] <> "/s15_result.wl";
s14File = If[ch === "Hgg", "s14_local_finite_result", "s14_result"] <> "/s14_result.wl";
sectors = If[ch === "Hqq", {"RealQGG", "RealSame", "RealDistinct"}, {"Real"}];
wgt = <|"RealQGG" -> {1, 0, 0}, "RealSame" -> {1, 0, 0}, "RealDistinct" -> {Nf - 1, otherChargeMoment[1]/eq, otherChargeMoment[2]/eq^2}|>;
W = {{0, 1/2, 1/2}, {2 Q^2/(Q^2 + s), Q^2/(Q^2 + s), Q^2/(Q^2 + s)}};
tag[{j_, i_}] := If[j == i, ToString[j], ToString[j] <> "_" <> ToString[i]];
fname[sec_, h_, pr_] := ch <> "_" <> sec <> "_F" <> ToString[h] <> "_" <> tag[pr] <> ".m";
pairs = Select[Tuples[Range[4], 2], Function[pr, AnyTrue[sectors, FileExistsQ[mydir <> "real_e/" <> fname[#, 1, pr]] &]]];
missing = Select[Flatten[Table[fname[sec, h, pr], {sec, sectors}, {h, 2}, {pr, pairs}]], FileExistsQ[mydir <> "real_e/" <> #] && ! FileExistsQ[mydir <> "real_s/" <> #] &];
If[missing =!= {}, Print["simplified real pieces missing: ", missing]; Abort[]];
Print["spin pairs ", pairs];
ser0[x_] := Expand[Normal[Series[x, {eps, 0, 0}]]];
(* ---- real emission: linear formulas in the pieces op, of (Ordinary pole, finite), vh[n], vs[n] ---- *)
{phase, strong, norm} = If[core, {mu^(2 eps) (2 Pi)^(2 (-1 + eps)), 1, eq^2 (4 Pi alphaS)^2/(16 Pi^4)},
   With[{s14 = get[s14File]}, {s14["RealPhase"], s14["RestoredRealCoupling"], 1}]];
pe = Normal[Series[pE, {eps, 0, 2}]];
VhS = Normal[Series[pe Sum[eps^n vh[n], {n, -1, 1}], {eps, 0, 1}]]; VsS = Normal[Series[pe Sum[eps^n vs[n], {n, -1, 1}], {eps, 0, 1}]];
rD = -VhS B^-eps/eps - VsS B^(-2 eps)/(2 eps); rL0 = ser0[VhS B^-eps + VsS B^(-2 eps)]; rL1 = ser0[-eps (VhS B^-eps + 2 VsS B^(-2 eps))];
rReg = op/eps + of - rL0/s23 - rL1 Log[s23/B]/s23;
lin = Map[Collect[Coefficient[ser0[phase strong #], eps, 0], {op, of, _vh, _vs}, Simplify] &, <|"Delta" -> rD, "L0" -> rL0, "L1" -> rL1, "Regular" -> rReg|>];
Print["real-emission formulas: ", InputForm[lin]];
wcol[sec_][col_] := If[ch === "Hqq", With[{n = Exponent[col, chargeRatio]}, (col /. chargeRatio -> 1) wgt[sec][[n + 1]]], col];
val[sec_][asc_] := Total[KeyValueMap[#1[[1]] Lam^#1[[2]] wcol[sec][#1[[3]]] #2 &, asc]];
pieces[h_, pr_] := Module[{rs = Table[With[{f = mydir <> "real_s/" <> fname[sec, h, pr]}, If[FileExistsQ[f], {sec, Get[f]}, Nothing]], {sec, sectors}]},
   Join[{op -> Total[(val[#[[1]]][#[[2]]["OrdPole"]] &) /@ rs], of -> Total[(val[#[[1]]][#[[2]]["OrdFin"]] &) /@ rs]},
    Flatten[Table[{vh[n] -> Total[(val[#[[1]]][#[[2]]["Vh"][[n + 2]]] &) /@ rs], vs[n] -> Total[(val[#[[1]]][#[[2]]["Vs"][[n + 2]]] &) /@ rs]}, {n, -1, 1}]]]];
(* ---- algebraic pieces ---- *)
s11 = get[s11File]; ct = s11["Counterterms"];
ffRoutes = If[core, #["ReferenceName"] & /@ Select[s11["Routes"], #["Side"] === "FF" &], Select[Keys[s11["RouteConvolutionsD"]], StringStartsQ[#, "FF"] &]];
(* fragmentation-collinear pole of the unsubtracted real emission at fixed s23; real-only channels store one array per route *)
ffReg = If[core, Total[((s11["RouteConvolutionsD"][#]["Regular"] + s11["RouteConvolutionsD"][#]["L0"]/s23) /. D -> 4) & /@ ffRoutes],
   Total[(s11["RouteConvolutionsD"][#] /. D -> 4) & /@ ffRoutes]];
s17c = If[core, norm s11["Prefactor"], Normal[Series[eps s11["PhaseCT"], {eps, 0, 0}]] s11["BornCoupling"]];
Print["FF routes ", ffRoutes, "; constant of the measure term ", InputForm[s17c]]; Clear[s11];
prj[arr_, h_, {j_, i_}] := Sum[W[[h, a]] arr[[a, j, i]], {a, 3}];
ct0 = Map[Function[arr, Map[Coefficient[#, eps, 0] &, arr[[1 ;; 3]], {3}]], ct];
scheme = If[core, get[schemeFile]["RegularCorrection"], None];
If[core,
  virt = Get[mydir <> "virt_" <> ch <> ".m"];
  s03 = Get[base <> "s03_result/s03_result.wl"]; trsB = s03["TransverseSubstitution"]; bornD = s03["ExtendedResponse"]; Clear[s03];
  s13 = Get[base <> "s13_result/s13_result.wl"]; cr = s13["CouplingResidue"]; cw = s13["CouplingWeight"]; msPole = s13["MSPole"]; Clear[s13];
  vren0[a_, pr_] := If[! KeyExistsQ[virt, Prepend[pr, a]], 0, Module[{pre = virt[Prepend[pr, a]], c0},
     If[Cases[{pre}, Power[x_, n_?Negative] /; ! FreeQ[x, eps] && x =!= eps, Infinity] =!= {}, Print["virtual part is not a Laurent polynomial in eps"]; Abort[]];
     c0 = Coefficient[pre, eps, 0];
     (c0 + (c0 /. Complex[x_, y_] :> Complex[x, -y]) + Coefficient[ser0[cw cr msPole bornD[[a, pr[[1]], pr[[2]]]] /. D -> 4 - 2 eps], eps, 0]) /. trsB]]];
(* entries that exist only through the absorptive part of the loop (e.g. outgoing Y, incoming H for an observed gluon): Delta only *)
vpairs = If[core, Complement[Union[Select[Keys[virt], #[[1]] <= 3 && Max[Rest[#]] <= 4 &][[All, {2, 3}]]], pairs], {}];
Print["virtual-only spin pairs ", vpairs];
fin = If[core, Identity, (# /. gs -> Sqrt[4 Pi alphaS] /. Which[ch === "Hgg", eq^2 -> chargeSum, ch === "Hqqbar", eq^2 -> eq2, True, {}]) &];
hat = Association[Table["F" <> ToString[h] -> Module[{pc = Association[Table[pr -> pieces[h, pr], {pr, pairs}]]},
     Association[Table[d -> Association[Table[pr -> fin[
           If[MemberQ[pairs, pr], norm (lin[d] /. pc[pr]), 0] + If[d === "L1", 0, norm prj[ct0[d], h, pr]] +
            If[core && d === "Delta", norm 2 Pi Sum[W[[h, a]] vren0[a, pr], {a, 3}], 0] +
            If[d === "Regular", If[core, prj[scheme, h, pr], 0] + 2 Log[(s - s23)/s] s17c prj[ffReg, h, pr], 0]], {pr, If[d === "Delta", Join[pairs, vpairs], pairs]}]],
       {d, {"Delta", "L0", "L1", "Regular"}}]]], {h, 2}]];
If[! FreeQ[hat, eps | op | of | _vh | _vs | gs | $Failed | _Missing | _Part], Print["unresolved symbol in the hats"]; Abort[]];
If[! DirectoryQ[mydir <> "hats_new"], CreateDirectory[mydir <> "hats_new"]];
Put[<|"Channel" -> ch, "Lam" -> Sqrt[(s + t)^2 + 4 Q^2 s23], "SpinPairs" -> pairs, "F1" -> hat["F1"], "F2" -> hat["F2"]|>, mydir <> "hats_new/" <> ch <> "_hat.m"];
Print["written hats_new/", ch, "_hat.m; leaves ", LeafCount[hat], "; symbols ", Union[Cases[hat, _Symbol, Infinity]], "; heads ", Union[Cases[hat, h_[___] :> h, Infinity]]];
(* ---- comparison with the reference hats ---- *)
ref = <|1 -> Get[base <> "s15_result/s15_F1_hat.wl"], 2 -> Get[base <> "s15_result/s15_F2_hat.wl"]|>;
gen = {SUNN -> 3, Nf -> 5, mu2 -> 7/5, mu -> 7/5, B -> 1/2, eq -> 7/11, eqp -> 3/5, eq2 -> (7/11)^2, chargeSum -> (7/11)^2, alphaS -> 3/10, otherChargeMoment[1] -> 1/7, otherChargeMoment[2] -> 5/11};
pts = {{{Q -> 13/11, s -> 3, t -> -17/7, s23 -> 2/5}, 1, 4/7}, {{Q -> 3/2, s -> 2, t -> -13/5, s23 -> 1/3}, -1, 3/5}};
dev[a_, b_] := If[Abs[b] == 0, Abs[a], Abs[a - b]/Abs[b]];
mterm[h_, pr_] := fin[2 Log[(s - s23)/s] s17c prj[ffReg, h, pr]];
worst = <|"Delta" -> 0, "L0" -> 0, "L1" -> 0, "Regular" -> 0, "Regular without the measure term" -> 0, "imaginary part" -> 0|>;
Do[Module[{pt = Join[pp[[1]], gen], sg = pp[[2]], kin, rl, mine, refd},
   kin = Join[pt, {omega -> pp[[3]]}];
   If[(s + t - sg pp[[3]] /. pt) =!= 0, Print["inconsistent branch point"]; Abort[]];
   rl = MapAt[N[#, 100] &, Join[{Lam -> Sqrt[(s + t)^2 + 4 Q^2 s23 /. pt]}, pt], {All, 2}];
   Do[If[! KeyExistsQ[hat["F" <> ToString[h]][d], pr], Continue[]];
    mine = hat["F" <> ToString[h]][d][pr] /. rl; refd = N[ref[h]["NLO"][sg][d][[pr[[1]], pr[[2]]]] /. kin, 30];
    If[! NumericQ[mine] || ! NumericQ[refd], Print["non-numeric value: ", Union[Cases[{mine, refd}, _Symbol?(! NumericQ[#] &), Infinity]]]; Abort[]];
    worst["imaginary part"] = Max[worst["imaginary part"], Abs[Im[mine]]]; mine = Re[mine];
    worst[d] = Max[worst[d], dev[mine, refd]];
    If[d === "Regular", worst["Regular without the measure term"] = Max[worst["Regular without the measure term"], dev[mine - Re[mterm[h, pr] /. rl], refd]]];
    Print["F", h, " spin ", pr, " branch ", sg, " ", d, ": mine ", N[mine, 15], "  ref ", N[refd, 15], "  rel.dev ", N[dev[mine, refd], 3]],
    {h, 2}, {pr, Join[pairs, vpairs]}, {d, {"Delta", "L0", "L1", "Regular"}}]], {pp, pts}];
Print["RESULT ", ch, " (closed form): max relative deviations ", N[worst, 3]];
(* the branch t = -s of the reference is the limit of the single formula: evaluate at t = -s + 10^-40 with 400 digits
   (individual terms have poles in s + t that cancel) and compare with the reference sign-0 expressions at t = -s *)
worst0 = <|"Delta" -> 0, "L0" -> 0, "L1" -> 0, "Regular" -> 0|>;
Module[{pt = Join[{Q -> 13/11, s -> 3, s23 -> 2/5}, gen], del = 10^-40, rl, kin, mine, refd},
  kin = Join[pt, {t -> -3, omega -> 0}];
  rl = MapAt[N[#, 400] &, Join[{Lam -> Sqrt[(s + t)^2 + 4 Q^2 s23 /. t -> -3 + del /. pt], t -> -3 + del}, pt], {All, 2}];
  Do[If[! KeyExistsQ[hat["F" <> ToString[h]][d], pr], Continue[]];
   mine = Re[hat["F" <> ToString[h]][d][pr] /. rl]; refd = N[ref[h]["NLO"][0][d][[pr[[1]], pr[[2]]]] /. kin, 30];
   If[! NumericQ[mine] || ! NumericQ[refd], Print["non-numeric value on the branch t = -s: ", Union[Cases[{mine, refd}, _Symbol?(! NumericQ[#] &), Infinity]]]; Abort[]];
   worst0[d] = Max[worst0[d], dev[mine, refd]];
   If[dev[mine, refd] > 10^-20, Print["branch 0: F", h, " spin ", pr, " ", d, ": mine ", N[mine, 15], " (precision ", Precision[mine], ")  ref ", N[refd, 15]]],
   {h, 2}, {pr, Join[pairs, vpairs]}, {d, {"Delta", "L0", "L1", "Regular"}}]];
Print["RESULT ", ch, " branch t = -s as the limit (t = -s + 10^-40): max relative deviations ", N[worst0, 3]];
