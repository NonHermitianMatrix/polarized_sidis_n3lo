(* polarized_function_at_point.wls: value of the polarized O(alpha_s^2) function at one point *)
(* z22_pt2 (2026-12-30): the O(alphaS^2) functions of a z set at one point s23 > 0 (no line quadrature): omega_2 at the point from K1z_<set>_pt.m (formulas of z_ctline
   at the end of the line) plus the leading-order counterterm P (x) omega_1 (algebraic at s23 > 0, as "Pw1" of z_ct1).
   env CTDIR (point directory), CTPT, ZSET, TESTCTL (optional: a ctl directory to compare omega_2 with).  output $CTDIR/as2_<set>.m =
   <|{ch, projection} -> {pole eps^-1 of the sum, W0}|>;  hat / alphaS^2 = structure function of W0 / (32 Pi^3) (from the mu_R term of z_mu). *)
$HistoryLength = 0; odir = Environment["CTDIR"]; $MaxExtraPrecision = 4000; wp = 60; t0 = AbsoluteTime[];
Get[odir <> "splitting_kernels.m"]; Get[odir <> "multiple_polylog_library.m"]; Get[odir <> "splitting_kernels_helicity.m"];
kin = {sv, tv, yv} = ToExpression["{" <> Environment["CTPT"] <> "}"]; Get[odir <> "azimuthal_sets.m"]; setN = Environment["ZSET"]; {kI, kO} = zker[setN];
xs = -tv/(yv - tv); zs = (sv - yv)/sv; cv = {SUNN, Nf, cm1, cm2};
If[! NumericQ[(kCA + kCF + kb0) /. {SUNN -> 3, Nf -> 5}], Print["FAIL: kernel library not loaded"]; Exit[1]];
K = Get[odir <> "K1z_" <> setN <> "_pt.m"]["K"];
massless[i_] := TrueQ[Simplify[cdat[i, kin][[3]]]];
lineConst[al1_, lm_, n_] := Module[{t, Eh, E1},
   Eh = expEw[Join[lm, {{1, al1}}], n, t]; E1 = expEw[lm, n + 1, t] /. G[w_, t] :> G[w, 1] /. G[{}, 1] -> 1;
   Expand[gReg[E1/(al1 eps) - (Eh /. G[w_, t] :> G[Prepend[w, 1], 1]) + E1 Sum[(al1 eps)^k G[ConstantArray[1, k + 1], 1], {k, 0, n}]]]];
zeroQ[r_] := TrueQ[Together[r] === 0];
triB[sg_, rp_, rm_, n_] := sg (1 - 2 eps) Which[
    ! zeroQ[rp] && ! zeroQ[rm], With[{tp = 1/rp, tm = 1/rm}, lineInt[{{tp tm/(tp - tm), tp}, {-tp tm/(tp - tm), tm}}, 0, -2, {{tp, 1}, {tm, 1}}, n + 1]],
    zeroQ[rm], lineInt[{{-1/rp, 1/rp}}, 0, -2, {{1/rp, 1}}, n + 1],
    True, lineInt[{{-1/rm, 1/rm}}, 0, -2, {{1/rm, 1}}, n + 1]];
boxB[sxy_, c_, ax_, rp_, rm_, n_] := Module[{lm = (({1/#, 1} &) /@ Select[{rp, rm}, ! zeroQ[#] &])},
   sxy (1 - 2 eps) If[zeroQ[ax - c], lineConst[-2, lm, n + 1]/ax, lineInt[{{1/(c - ax), ax/(ax - c)}}, -1, -2, lm, n + 1]]];
trunc[e_, n_] := Sum[Coefficient[e, eps, k] eps^k, {k, -2, n}];
(* cut master at the point, eps orders up to 1; rb = root symbol, replaced by its number before gN *)
cut[key_] := cut[key] = Module[{xc = Complement[key, {1, 8}], a, sg, ax, ay, sx, sy, c, w, xm, ym, rv},
   Which[Length[key] == 2, 1,
    Length[key] == 4 && AllTrue[xc, massless],
     ax = cdat[xc[[1]], kin][[1]]; ay = cdat[xc[[2]], kin][[1]]; {sx, sy} = Sign[{ax, ay}]; c = Together[sx sy (ax ay - bbC[xc[[1]], xc[[2]], kin])]; ax = sx ax; ay = sy ay;
     w = N[Together[1 - 2 ax ay/c], wp]; If[! TrueQ[w < 1], Print["FAIL: soft box argument ", w]; Exit[1]];
     trunc[Expand[Normal[Series[-sx sy (1 - 2 eps)/(eps c), {eps, 0, 4}]] (1 - Sum[eps^k PolyLog[k, w], {k, 1, 4}])], 1],
    True, rv = SelectFirst[xc, ! massless[#] &]; rv = Sqrt[N[cdat[rv, kin][[2]], wp]];
     trunc[Expand[gN[trunc[Expand[If[Length[xc] == 1, a = cdat[xc[[1]], kin][[1]]; sg = Sign[a]; a = sg a; triB[sg, 1 - a - rb, 1 - a + rb, 1],
         {xm, ym} = If[massless[xc[[1]]], xc, Reverse[xc]]; ax = cdat[xm, kin][[1]]; ay = cdat[ym, kin][[1]]; {sx, sy} = Sign[{ax, ay}];
         c = Together[sx sy (ax ay - bbC[xm, ym, kin])]; ax = sx ax; ay = sy ay; boxB[sx sy, c, ax, 1 - ay - rb, 1 - ay + rb, 1]]], 1] /. rb -> rv, wp]], 1]]];
pref = Normal[Series[9 Exp[EulerGamma eps] Gamma[1 - eps]/Gamma[2 - 2 eps] Exp[-eps Log[yv]], {eps, 0, 4}]];
w2[ch_, p_] := Module[{e}, e = Sum[If[MemberQ[k, 1] && MemberQ[k, 8], Expand[Normal[Series[K[ch][p][k], {eps, 0, 3}]] cut[k]], 0], {k, Select[Keys[K[ch][p]], ListQ[#] && VectorQ[#, IntegerQ] &]}];
   e = Expand[N[If[ch === "gq", -1, 1] pref, wp] e]; Table[Coefficient[e, eps, j], {j, -2, 0}]];
(* P (x) omega_1 at s23 > 0: tables of z_ct1, delta and plus parts drop out *)
bfc = Get[odir <> "bornz_" <> setN <> ".m"]; cfB = <|"qq" -> 2 kCF, "qg" -> 2 kCF, "gq" -> 1|>; sB = <|"qq" -> 1, "qg" -> 1, "gq" -> -1|>;
Bf[c_, p_][ss_, tt_] := Together[9 I sB[c] bfc[c][p]/cfB[c]] /. {s -> ss, t -> tt};
kfU = <|"u<-u" -> Function[x, 2 kCF (-1 - x + 2/(1 - x))], "g<-u" -> Function[x, 2 kCF pgqF[x]], "u<-g" -> Function[x, pqgF[x]], "g<-g" -> Function[x, 4 kCA (1/x - 2 + x - x^2 + 1/(1 - x))]|>;
kfH = <|"u<-u" -> Function[x, 2 kCF (-1 - x + 2/(1 - x) + 4 eps (1 - x))], "g<-u" -> Function[x, 2 kCF (2 - x)], "u<-g" -> Function[x, 2 x - 1], "g<-g" -> Function[x, 4 kCA (1 - 2 x + 1/(1 - x))]|>;
kf = <|"U" -> kfU, "H" -> kfH|>;
inE[k_, c_, p_] := cfB[c] kf[kI][k][xs] xs^(zpow[p][[1]] - 1) Bf[c, p][xs (sv + 1) - 1, tv]/(yv - tv);
outE[k_, c_, p_] := cfB[c] kf[kO][k][zs] zs^(zpow[p][[2]] - 1) Exp[2 eps Log[zs]] Bf[c, p][sv, (tv + 1)/zs - 1]/sv;
spI = <|"qq" -> {{"u<-u", "qq", 1}, {"g<-u", "gq", 1}}, "qqbar" -> {{"g<-u", "gq", 1}}, "qp" -> {{"g<-u", "gq", cm2}}, "qpb" -> {{"g<-u", "gq", cm2}}, "qg" -> {{"u<-u", "qg", 1}},
   "gq" -> {{"u<-g", "qq", 1}, {"g<-g", "gq", 1}}, "gg" -> {{"u<-g", "qg", 2 + 2 cm2}}|>;
spO = <|"qq" -> {{"u<-u", "qq", 1}, {"u<-g", "qg", 1}}, "qqbar" -> {{"u<-g", "qg", 1}}, "qp" -> {{"u<-g", "qg", 1}}, "qpb" -> {{"u<-g", "qg", 1}}, "qg" -> {{"g<-u", "qq", 1}, {"g<-g", "qg", 1}},
   "gq" -> {{"u<-u", "gq", 1}}, "gg" -> {{"g<-u", "gq", 2 + 2 cm2}}|>;
pw[ch_, p_] := Module[{e = Sum[x[[3]] inE[x[[1]], x[[2]], p], {x, spI[ch]}] + Sum[x[[3]] outE[x[[1]], x[[2]], p], {x, spO[ch]}]}, N[Table[SeriesCoefficient[Series[e, {eps, 0, 1}], j], {j, 0, 1}], wp]];
cl[e_] := Collect[Expand[SUNN^4 Expand[e]], cv, Chop[Re[#], 10^-30] &]/SUNN^4; mx[e_] := Max[Append[Abs[Flatten[Last /@ CoefficientRules[Expand[SUNN^4 Expand[e]], cv]]], 0]];
tst = Environment["TESTCTL"]; old = If[StringQ[tst], Get[Environment["CT1F"]], None]; res = <||>; bad = 0;
Do[Module[{w = w2[ch, p], q = pw[ch, p], pole}, pole = mx[w[[2]] + q[[1]]]/Max[1, mx[q[[1]]]]; bad = Max[bad, pole, mx[w[[1]]]]; res[{ch, p}] = {pole, cl[w[[3]] + q[[2]]]};
   Print[ch, " ", p, ": eps^-2 ", N[mx[w[[1]]], 2], ", (w2_-1 + P w1)/P w1 ", N[pole, 2], ", W0(3, 5, 0, 0) = ", N[res[{ch, p}][[2]] /. {SUNN -> 3, Nf -> 5, cm1 -> 0, cm2 -> 0}, 12]];
   If[old =!= None, Module[{f = Select[FileNames["in_*_" <> ch <> "_" <> p <> ".m", tst], StringSplit[FileBaseName[#], "_"][[4]] === ch &], z}, z = Get[First[f]]["w2"];
     Print["    against the line script: omega_2 ", InputForm[N[mx /@ (z[[3 ;; 4]] - w[[2 ;; 3]]), 3]], ", P w1 ", InputForm[N[mx /@ (N[old[ch][p]["Pw1"][[1 ;; 2]], 50] - q), 3]], "; sizes ", N[mx /@ w[[2 ;; 3]], 3], N[mx /@ q, 3]]]]],
  {ch, Select[{"qq", "qqbar", "qp", "qpb", "qg", "gq", "gg"}, KeyExistsQ[K, #] &]}, {p, zprj[setN]}];
If[bad < 10^-15, Put[res, odir <> "as2_" <> setN <> ".m"]; Print["pole check PASS ", N[bad, 2], "  ", Round[AbsoluteTime[] - t0], " s"], Print["FAIL: poles ", N[bad, 3]]];
