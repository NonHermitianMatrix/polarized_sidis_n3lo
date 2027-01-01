(* extra_function_at_point_more_digits.wls: The extra function at the point, for a run with more digits. *)
(* extra_function_at_point_more_digits.wls = y114c_ztop.wls with one more key in the output: "segExact", the order through which the integral over the
   segment (key "segI") is exact by itself, without the base value (used by y113c_ytop.wls).
   y114c_ztop.wls <s1> <t1> <y1> <btag> [base file = Kfam/F12_y1top_base.m] (2026-12-26): Z = 2 Y1 - A of the top integral
   T = F12[1,1,1,1,1,1,1,1,1] at the point, as extra_function_at_point.wls, but the integrand on the segment is taken at the collocation nodes
   of ONE transport of F12 to the point (solve_f12_on_path_more_digits.wls, parts A1, A2, R: Kfam/F12_nodes517_<pt>.<btag>.<part>.wxf) in place of
   the masters at 64 separate points of the segment:
     g(target) = g(base) + Sum_pieces (x1 - x0) Sum_j wE_j [(1/H) Sum_m beta_m Y1(M_m)](lam_j),
   lam_j = x0 + (x1 - x0) tau_j the Chebyshev nodes of the piece and wE the weights of the integral over tau (both of the transport).
   The quadrature has the accuracy of the transport itself; it is measured by the difference between nn nodes (A1) and 3 nn/4
   nodes (A2).  The order through which the result is exact comes from the response (R), as before.
   The rows are exact in (lam, d); their eps series at the nodes are made by division of the coefficient lists (no Series on
   numbers).  1/H = y (s - y) (s t + y) (1 + s + t - y) Exp[eps (Log[y] + Log[s - y])].
   Gate: the end values of the transport of the imaginary part must equal Im of the stored masters of the same tag (they differ
   if a branch surface of F12 is crossed on the segment; this case is not treated here).
   Output Kfam/F12_ztop_<pt>.<btag>.m, read by sum_todd_more_digits.wls.  A tag is required: the file without tag is that of y114b. *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[];
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
{s1, t1, y1} = ToExpression /@ args[[1 ;; 3]];
If[Length[args] < 4 || args[[4]] === "none", Print["FAIL: a boundary tag is required"]; Exit[1]];
btag = "." <> args[[4]]; baseF = If[Length[args] >= 5, args[[5]], "Kfam/F12_y1top_base.m"];
sB = 3; tB = -1/2; yB = 1/3; dS = s1 - sB; dT = t1 - tB; dY = y1 - yB;
pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];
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
(* node values *)
nfile[kx_] := odir <> "Kfam/F12_nodes517_" <> pt <> btag <> "." <> kx <> ".wxf";
Do[If[! FileExistsQ[nfile[kx]], Print["FAIL: no node file ", nfile[kx]]; Exit[1]], {kx, {"A1", "A2", "R"}}];
{dA1, dA2, dR} = Import[nfile[#], "WXF"] & /@ {"A1", "A2", "R"};
If[! AllTrue[{dA1, dA2, dR}, AssociationQ[#] && #["point"] === {s1, t1, y1} &], Print["FAIL: node files unreadable or at another point"]; Exit[1]];
wp = dA1["digits"]; oTop = 10; exW = 1;   (* everything is carried through eps^1; the exactness of the result is read from the response *)
stamp["node files: boundary ", dA1["boundary"], ", digits ", wp, ", nodes per piece ", {dA1["nodes"], dA2["nodes"], dR["nodes"]}, ", pieces ", Length[dA1["pieces"]], ", real zeros on the segment ", dA1["realZeros"]];
need = posOf /@ Join[DeleteCases[used, bbM], If[MemberQ[used, bbM], facM, {}]];
If[! SubsetQ[dA1["S"], need], Print["FAIL: masters of the row that are not in the node files: ", Complement[need, dA1["S"]]]; Exit[1]];
divS[num_, den_, top_] := Module[{lo = lowO[den], cf0, dinv = {}, nI = 14},
   cf0 = Table[Coefficient[den, eps, lo + q], {q, 0, nI}];
   Do[AppendTo[dinv, If[q == 0, 1/cf0[[1]], -Sum[cf0[[i1 + 1]] dinv[[q - i1 + 1]], {i1, 1, q}]/cf0[[1]]]], {q, 0, nI}];
   cut[num Sum[eps^(q - lo) dinv[[q + 1]], {q, 0, nI}], top]];
(* rows: coefficient lists in eps of numerator and denominator, polynomials in lam *)
rowC = Association[Table[m -> Module[{ev = Together[beta[m] /. d -> 4 - 2 eps], nu, de, vn, vd},
     If[ev === 0, None,
      nu = CoefficientList[Expand[Numerator[ev]], eps]; de = CoefficientList[Expand[Denominator[ev]], eps];
      vn = LengthWhile[nu, # === 0 &]; vd = LengthWhile[de, # === 0 &];
      <|"lo" -> vn - vd, "n" -> Drop[nu, vn], "d" -> Drop[de, vd]|>]], {m, used}]];
bAt[m_, lv_] := With[{en = rowC[m]}, If[en === None, 0, Module[{kk = oTop - en["lo"], nv, dv, cf = {}},
     nv = N[PadRight[en["n"], kk + 1] /. lam -> lv, wp + 30]; dv = N[PadRight[en["d"], kk + 1] /. lam -> lv, wp + 30];
     Do[AppendTo[cf, (nv[[q1 + 1]] - Sum[dv[[r1 + 1]] cf[[q1 - r1 + 1]], {r1, 1, q1}])/dv[[1]]], {q1, 0, kk}];
     Sum[eps^(en["lo"] + q1) cf[[q1 + 1]], {q1, 0, kk}]]]];
hinvAt[lv_] := Module[{sv = sB + lv dS, tv = tB + lv dT, yv = yB + lv dY, lg},
   lg = Log[yv] + Log[sv - yv];
   yv (sv - yv) (sv tv + yv) (1 + sv + tv - yv) Sum[eps^q1 lg^q1/q1!, {q1, 0, oTop}]];
(* the series of the imaginary part of master p at node j1 of a piece; leading orders that vanish at all nodes are left out *)
keysOf[pc_] := Association[Table[p -> Module[{ks = SortBy[Select[Keys[pc["G"]], #[[1]] === p &], Last], mx},
      mx = Max[Append[Flatten[Abs[pc["G"][#]] & /@ ks], 0]];
      If[mx == 0, {}, Drop[ks, LengthWhile[ks, Max[Abs[pc["G"][#]]] <= 10^-60 mx &]]]], {p, need}]];
aSer[pc_, ks_, p_, j1_] := Total[(eps^#[[2]] pc["G"][#][[j1]]) & /@ ks[p]];
exPl = {};
omAt[pc_, ks_, j1_, lv_, kind_] := Module[{val, fa},
   If[kind === "A" && MemberQ[used, bbM], fa = aSer[pc, ks, posOf[#], j1] & /@ facM;
    AppendTo[exPl, Min[dA1["exactI"][posOf[facM[[1]]]] + lowO[fa[[2]]] - lowO[fa[[3]]], dA1["exactI"][posOf[facM[[2]]]] + lowO[fa[[1]]] - lowO[fa[[3]]],
        dA1["exactI"][posOf[facM[[3]]]] + lowO[fa[[1]]] + lowO[fa[[2]]] - 2 lowO[fa[[3]]]] + rowC[bbM]["lo"]]];
   val = Sum[With[{m = used[[i1]]}, If[m === bbM,
        If[kind === "A", divS[fa[[1]] fa[[2]], fa[[3]], exW + 4], 0],
        cats[m] aSer[pc, ks, posOf[m], j1]] bAt[m, lv]], {i1, Length[used]}];
   cut[hinvAt[lv] val, exW]];
integ[dd_, kind_] := Sum[With[{pc = dd["pieces"][[q1]]}, Module[{mN = pc["m"], tH, lams, ks},
     tH = N[(1 + Cos[Pi (2 Range[mN] - 1)/(2 mN)])/2, wp + 40];
     If[! TrueQ[Max[Abs[tH - pc["tau"]]] < 10^(20 - wp)], Print["FAIL: the nodes of piece ", q1, " are not the expected ones"]; Exit[1]];
     lams = pc["x0"] + (pc["x1"] - pc["x0"]) tH; ks = keysOf[pc];
     (pc["x1"] - pc["x0"]) Sum[pc["wE"][[j1]] omAt[pc, ks, j1, lams[[j1]], kind], {j1, mN}]]], {q1, Length[dd["pieces"]]}];
iA1 = integ[dA1, "A"]; exPm = Min[Append[exPl, 99]]; stamp["integral at ", dA1["nodes"], " nodes per piece"];
iA2 = integ[dA2, "A"]; iRsp = integ[dR, "R"]; stamp["integral at ", dA2["nodes"], " nodes per piece and response"];
imMax = Max[Append[Table[Abs[Im[coefV[iA1, o]]], {o, lowO[iA1], exW}], 0]];
reP[e_] := If[e === 0, 0, Sum[eps^oo Re[coefV[e, oo]], {oo, lowO[e], exW}]];
iA1 = reP[iA1]; iA2 = reP[iA2];
rspLow = With[{os = Select[Range[lowO[iRsp] /. Infinity -> 99, exW], Abs[coefV[iRsp, #]] > 10^-30 &]}, If[os === {}, exW + 1, First[os]]];
stamp["integral over the segment per order: ", InputForm[Table[{o, N[coefV[iA1, o], 45]}, {o, lowO[iA1], exW}]], "; difference to 3/4 of the nodes: ",
  InputForm[Table[{o, N[Abs[coefV[iA1 - iA2, o]], 3]}, {o, lowO[iA1], exW}]], "; largest imaginary part ", N[imMax, 3], "; response first non-zero at eps^", rspLow,
  "; lowest complete order of the masters used ", Min[Lookup[dA1["exactI"], posOf /@ DeleteCases[used, bbM]]], "; product term exact through eps^", exPm];
(* end values against the stored masters of the same tag *)
eT = Get[odir <> "Kfam/F12_ev517_" <> pt <> btag <> ".m"];
With[{kq = Select[Keys[eT["h"]], MemberQ[need, #[[1]]] && #[[2]] <= exW &]},
  With[{dv = Max[Table[Abs[Lookup[dA1["end"], Key[kx], 0] - Im[SetPrecision[eT["h"][kx], wp]]], {kx, kq}]], sc = Max[Abs[Values[eT["h"]]]]},
   stamp["end values of the transport of the imaginary part against Im of the stored masters (", Length[kq], " values): largest difference ", N[dv, 3], ", largest master value ", N[sc, 3]];
   If[! TrueQ[dv < 10^-20 sc], Print["FAIL: the imaginary parts differ: a branch surface is crossed on the segment"]; Exit[1]]]];
bs = Get[odir <> baseF]; If[bs["point"] =!= {sB, tB, yB}, Print["FAIL: base file at another point"]; Exit[1]];
exG = Min[bs["exactTo"], rspLow - 1, exW, exPm];
gB = Total[(eps^#[[1]] SetPrecision[#[[2]], wp]) & /@ bs["g"]];
gT = cut[gB + iA1, exG];
hT = N[exSer[hFn /. {ss -> s1, tt -> t1, yy -> y1}, 12], wp];
y1T = cut[hT gT, exG];
aT = Total[Cases[Normal[eT["h"]], ({posOf[topM], o_} -> v_) :> eps^o Im[SetPrecision[v, wp]]]];
zT = cut[2 y1T - aT, exG];
Print["base file ", baseF, "; g at the base point: ", InputForm[Table[{o, N[coefV[gB, o], 45]}, {o, lowO[gB], bs["exactTo"]}]]];
Print["Y1(T) at the point per order: ", InputForm[Table[{o, N[coefV[y1T, o], 45]}, {o, lowO[y1T], exG}]]];
Print["A(T) at the point per order: ", InputForm[Table[{o, N[coefV[aT, o], 45]}, {o, lowO[aT], exG}]]];
Print["Z(T) = 2 Y1 - A per order, exact through eps^", exG, ": ", InputForm[Table[{o, N[coefV[zT, o], 45]}, {o, Min[lowO[zT], -2], exG}]]];
If[! AllTrue[Table[coefV[zT, o], {o, Min[lowO[zT], -2], exG}], (NumberQ[#] && Head[#] =!= Complex) &], Print["FAIL: non-numeric or complex result"]; Exit[1]];
Put[<|"point" -> {s1, t1, y1}, "ser" -> Association[Table[o -> coefV[zT, o], {o, Min[lowO[zT], -2], exG}]], "exactTo" -> exG, "Y1T" -> Table[o -> coefV[y1T, o], {o, lowO[y1T], exG}],
   "g" -> Table[o -> coefV[gT, o], {o, lowO[gT], exG}], "segI" -> Table[o -> coefV[iA1, o], {o, lowO[iA1], exW}], "nodeCheck" -> Table[o -> Abs[coefV[iA1 - iA2, o]], {o, lowO[iA1], exW}],
   "base" -> baseF, "boundary" -> dA1["boundary"], "segExact" -> Min[rspLow - 1, exW, exPm]|>, odir <> "Kfam/F12_ztop_" <> pt <> btag <> ".m"];
stamp["written Kfam/F12_ztop_", pt, btag, ".m"];
