(* extra_function_at_point.wls: The extra function at the point, by integration along the path. *)
(* 2026-12-25 07:55: H is expanded from its real factors (the exponential of the logarithms gave a zero imaginary part of
   limited accuracy in the stored numbers, because s t + s23 < 0); the stored coefficients are real.
   extra_function_at_point.wls (2026-12-25) = y114_ztop.wls with (1) a stop if a master of the row is not among the evaluated masters of a point file,
   (2) the order through which the product of the two boxes is exact.
   y114_ztop.wls <list of lam values> <s1> <t1> <y1> [panels = 4] (2026-12-25): Z = Y'(pair 1) - Y'(pair 2) = 2 Y1 - A of the top integral
   T = F12[1,1,1,1,1,1,1,1,1] at the point (s1, t1, y1).
   g = Y1(T)/H is known at the base point (Kfam/F12_y1top_base.m, y113_ytop.wls), H = s23^(-1-eps) (s - s23)^(-1-eps)/((s t + s23)(1 + s + t - s23)).
   On the straight segment P(lam) = base + lam (target - base):  dg/dlam = (1/H) Sum_j beta_j(lam) Y1(M_j),
   beta_j = ds row_s + dt row_t + ds23 row_s23 of kf/F12_hd/K_ampE_L<pt>.txt (derivative_of_extra_function.sh; AMP[0,0,1] = d/ds23, 2 = d/dt, 3 = d/ds),
   Y1 of the lower masters by the rule of y105_assemble.wls from the masters at P(lam_k) (Kfam/F12_ev517_<pt_k>.m, integrals_f12_on_path.sh; the tags
   are read from logs_x01/y26/seg_<pt>_<k>.txt).  Interpolatory quadrature on equal panels of [0, 1] (the nodes of the list, sorted).
   The response values "hp" of the point files go through the same linear map: the lowest order at which they do not vanish is the
   first order of the result that is not exact.
   Output Kfam/F12_ztop_<pt>.m: <|"ser" -> <|order -> coefficient of Z|>, "exactTo"|>, read by sum_todd_at_point.wls. *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[];
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
lamF = args[[1]]; {s1, t1, y1} = ToExpression /@ args[[2 ;; 4]]; nPan = If[Length[args] >= 5, ToExpression[args[[5]]], 4];
wp = 100; sB = 3; tB = -1/2; yB = 1/3; dS = s1 - sB; dT = t1 - tB; dY = y1 - yB;
pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];
lams = ToExpression /@ Select[StringSplit[Import[odir <> lamF, "Text"], "\n"], StringLength[#] > 0 &]; nAll = Length[lams];
If[lams =!= Sort[lams] || ! AllTrue[lams, 0 < # < 1 &], Print["FAIL: the list of lam values is not sorted or leaves (0, 1)"]; Exit[1]];
ms = Get[odir <> "Kfam/F12_sl_disc.m"]["Masters"];
topM = F12[1, 1, 1, 1, 1, 1, 1, 1, 1]; bbM = F12[1, 1, 1, 1, 1, 1, 1, 1, 0];
cut[e_, top_] := With[{x = Expand[e]}, If[x === 0, 0, Sum[eps^oo Coefficient[x, eps, oo], {oo, Exponent[x, eps, Min], top}]]];
lowO[e_] := If[e === 0, Infinity, Exponent[Expand[e], eps, Min]];
coefV[e_, o_] := If[e === 0, 0, Coefficient[e, eps, o]];
exSer[x_, top_] := Normal[Series[x, {eps, 0, top}]];   (* exact arguments only *)
(* rows on the segment *)
raw = ReadList[odir <> "kf/F12_hd/K_ampE_L" <> pt <> ".txt", Hold[Expression]];
rowV[v_] := Association[Cases[raw, HoldPattern[Set[CO[AMP[0, 0, v], m_], e_]] :> (m -> e), Infinity]];
{rY, rT, rS} = rowV /@ {1, 2, 3};
beta = Merge[{Map[dY # &, rY], Map[dT # &, rT], Map[dS # &, rS]}, Total];
hLs = (-1 - eps) Log[yy] + (-1 - eps) Log[ss - yy] - Log[ss tt + yy] - Log[1 + ss + tt - yy]; seg = {ss -> sB + lam dS, tt -> tB + lam dT, yy -> yB + lam dY};
hFn = yy^(-1 - eps) (ss - yy)^(-1 - eps)/((ss tt + yy) (1 + ss + tt - yy));
With[{df = Together[(beta[topM] /. d -> 4 - 2 eps) - D[hLs /. seg, lam]]}, stamp["rows: ", Length[beta], " masters; coefficient of the top integral minus d Log H / d lam: ", InputForm[df]];
  If[df =!= 0, Print["FAIL: homogeneous term"]; Exit[1]]];
hasCut[iv_, cuts_] := AnyTrue[cuts, (iv[[#[[1]]]] > 0 && iv[[#[[2]]]] > 0) &];
tauP = {5, 6, 7, 8, 1, 2, 3, 4, 9};
catOf[m_] := Module[{iv = List @@ m, h1, p2, h2},
   h1 = hasCut[iv, {{5, 8}, {5, 9}}]; p2 = iv[[6]] > 0 && iv[[8]] > 0; h2 = hasCut[iv, {{1, 4}, {1, 9}}];
   Which[! h1, 0, ! (p2 && h2), 1, iv[[tauP]] === iv && iv[[3]] == 0 && iv[[7]] == 0, 1/2, m === bbM, "prod", True, $Failed]];
lower = DeleteCases[Keys[beta], topM]; cats = Association[Table[m -> catOf[m], {m, lower}]];
If[MemberQ[Values[cats], $Failed], Print["FAIL: a master without a rule"]; Exit[1]];
posOf[m_] := With[{p = Position[ms, m]}, If[p === {}, None, p[[1, 1]]]];
used = Select[lower, cats[#] =!= 0 &]; facM = {F12[1, 1, 1, 1, 1, 0, 0, 1, 0], F12[0, 1, 0, 1, 1, 1, 1, 1, 0], F12[0, 1, 0, 1, 1, 0, 0, 1, 0]};
With[{miss = Select[Join[DeleteCases[used, bbM], If[MemberQ[used, bbM], facM, {}]], posOf[#] === None &]}, If[miss =!= {}, Print["FAIL: not stored masters: ", InputForm[miss]]; Exit[1]]];
stamp["rule: value 0: ", Count[cats, 0], ", A: ", Count[cats, 1], ", A/2: ", Count[cats, 1/2], ", product: ", Count[cats, "prod"]];
(* masters of a point file: Im of the values and of the response, as Laurent polynomials *)
imSer[e_, key_, p_] := Module[{rl = Cases[Normal[e[key]], ({p, o_} -> v_) :> (o -> Im[SetPrecision[v, wp]])]}, Total[(eps^#[[1]] #[[2]]) & /@ rl]];
divS[num_, den_, top_] := Module[{lo = lowO[den], cf0, dinv = {}, nI = 14},
   cf0 = Table[Coefficient[den, eps, lo + q], {q, 0, nI}];
   Do[AppendTo[dinv, If[q == 0, 1/cf0[[1]], -Sum[cf0[[i1 + 1]] dinv[[q - i1 + 1]], {i1, 1, q}]/cf0[[1]]]], {q, 0, nI}];
   cut[num Sum[eps^(q - lo) dinv[[q + 1]], {q, 0, nI}], top]];
exW = 1;   (* everything is carried through eps^1; the exactness of the result is read from the response *)
omegaAt[lv_, file_] := Module[{e = Get[file], pnt = seg /. lam -> lv, hinv, val, rsp, y1v, bser, need, exP = 99, fa},
   need = posOf /@ Join[DeleteCases[used, bbM], If[MemberQ[used, bbM], facM, {}]];
   If[! SubsetQ[e["S"], need], Print["FAIL: masters of the row that are not in ", file, ": ", Complement[need, e["S"]]]; Exit[1]];
   If[MemberQ[used, bbM], fa = imSer[e, "h", posOf[#]] & /@ facM;
    exP = Min[e["exactI"][posOf[facM[[1]]]] + lowO[fa[[2]]] - lowO[fa[[3]]], e["exactI"][posOf[facM[[2]]]] + lowO[fa[[1]]] - lowO[fa[[3]]],
       e["exactI"][posOf[facM[[3]]]] + lowO[fa[[1]]] + lowO[fa[[2]]] - 2 lowO[fa[[3]]]] + lowO[exSer[beta[bbM] /. {lam -> lv, d -> 4 - 2 eps}, 10]]];
   bser = Association[Table[m -> exSer[beta[m] /. {lam -> lv, d -> 4 - 2 eps}, 10], {m, used}]];
   val[key_] := Sum[With[{m = used[[j]]}, If[m === bbM,
        If[key === "h", divS[imSer[e, "h", posOf[facM[[1]]]] imSer[e, "h", posOf[facM[[2]]]], imSer[e, "h", posOf[facM[[3]]]], exW + 4], 0],
        cats[m] imSer[e, key, posOf[m]]] bser[m]], {j, Length[used]}];
   hinv = N[exSer[1/hFn /. pnt, 10], wp];
   {cut[hinv val["h"], exW], cut[hinv val["hp"], exW], Min[Lookup[e["exactI"], posOf /@ DeleteCases[used, bbM]]], exP}];
ptOf[k_] := Module[{f = odir <> "logs_x01/y26/seg_" <> pt <> "_" <> ToString[k] <> ".txt", w},
   If[! FileExistsQ[f], Print["FAIL: no tag file for node ", k]; Exit[1]];
   w = StringSplit[First[StringSplit[Import[f, "Text"], "\n"]]];
   If[ToExpression[w[[1]]] =!= lams[[k]], Print["FAIL: node ", k, ": lam of the tag file differs"]; Exit[1]]; w[[5]]];
om = Table[With[{f = odir <> "Kfam/F12_ev517_" <> ptOf[k] <> ".m"}, If[! FileExistsQ[f], Print["FAIL: no masters for node ", k, " ", f]; Exit[1]]; omegaAt[lams[[k]], f]], {k, nAll}];
stamp["integrand at ", nAll, " nodes; lowest order eps^", Min[lowO /@ om[[All, 1]]], "; lowest order of the response eps^", Min[lowO /@ om[[All, 2]]], "; lowest complete order of the masters used ", Min[om[[All, 3]]], "; product term exact through eps^", Min[om[[All, 4]]]];
(* panels *)
quad[ksel_, col_] := Sum[Module[{ks = Select[ksel, (q - 1)/nPan < lams[[#]] < q/nPan &], uu, nn, w},
     nn = Length[ks]; If[nn < 4, Print["FAIL: panel ", q, " has ", nn, " nodes"]; Exit[1]];
     uu = (lams[[ks]] - (q - 1)/nPan) nPan;
     w = LinearSolve[Table[uu[[k]]^j, {j, 0, nn - 1}, {k, nn}], Table[1/(j + 1), {j, 0, nn - 1}]]/nPan;
     Sum[w[[k]] om[[ks[[k]], col]], {k, nn}]], {q, nPan}];
iAll = quad[Range[nAll], 1]; iHalf = quad[Range[1, nAll, 2], 1]; iRsp = quad[Range[nAll], 2];
rspLow = With[{os = Select[Range[lowO[iRsp] /. Infinity -> 99, exW], Abs[coefV[iRsp, #]] > 10^-30 &]}, If[os === {}, exW + 1, First[os]]];
stamp["integral over the segment per order: ", InputForm[Table[{o, N[coefV[iAll, o], 25]}, {o, lowO[iAll], exW}]], "; difference to every second node: ",
  InputForm[Table[{o, N[Abs[coefV[iAll - iHalf, o]], 3]}, {o, lowO[iAll], exW}]], "; response first non-zero at eps^", rspLow];
bs = Get[odir <> "Kfam/F12_y1top_base.m"]; If[bs["point"] =!= {sB, tB, yB}, Print["FAIL: base file at another point"]; Exit[1]];
exG = Min[bs["exactTo"], rspLow - 1, exW, Min[om[[All, 4]]]];
gB = Total[(eps^#[[1]] SetPrecision[#[[2]], wp]) & /@ bs["g"]];
gT = cut[gB + iAll, exG];
hT = N[exSer[hFn /. {ss -> s1, tt -> t1, yy -> y1}, 12], wp];
y1T = cut[hT gT, exG];
eT = Get[odir <> "Kfam/F12_ev517_" <> pt <> ".m"]; aT = imSer[eT, "h", posOf[topM]];
zT = cut[2 y1T - aT, exG];
Print["g at the base point: ", InputForm[Table[{o, N[coefV[gB, o], 25]}, {o, lowO[gB], bs["exactTo"]}]]];
Print["Y1(T) at the point per order: ", InputForm[Table[{o, N[coefV[y1T, o], 25]}, {o, lowO[y1T], exG}]]];
Print["A(T) at the point per order: ", InputForm[Table[{o, N[coefV[aT, o], 25]}, {o, lowO[aT], exG}]]];
Print["Z(T) = 2 Y1 - A per order, exact through eps^", exG, ": ", InputForm[Table[{o, N[coefV[zT, o], 25]}, {o, Min[lowO[zT], -2], exG}]]];
If[! AllTrue[Table[coefV[zT, o], {o, Min[lowO[zT], -2], exG}], (NumberQ[#] && Head[#] =!= Complex) &], Print["FAIL: non-numeric or complex result"]; Exit[1]];
Put[<|"point" -> {s1, t1, y1}, "ser" -> Association[Table[o -> coefV[zT, o], {o, Min[lowO[zT], -2], exG}]], "exactTo" -> exG, "Y1T" -> Table[o -> coefV[y1T, o], {o, lowO[y1T], exG}],
   "g" -> Table[o -> coefV[gT, o], {o, lowO[gT], exG}], "nodeCheck" -> Table[o -> Abs[coefV[iAll - iHalf, o]], {o, lowO[iAll], exW}]|>, odir <> "Kfam/F12_ztop_" <> pt <> ".m"];
stamp["written Kfam/F12_ztop_", pt, ".m"];
