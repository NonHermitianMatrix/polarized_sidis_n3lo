(* y113c_ytop.wls <node list> <tag prefix> <ya> <outer file> <output file> (2026-12-26) = y113b_ytop.wls with the interval [ya, 1/3] taken
   from the transport itself: g(1/3) = g(ya) - I, I = integral of dg/dlam over the segment from the base point to (3, -1/2, ya)
   (key "segI" of the file Kfam/F12_ztop_<that point>.<btag>.m of y114d_ztop.wls: collocation nodes of one transport, pieces refined
   towards s23 = 0).  The interpolatory quadrature of y113b on [1/50, 1/3] converged slowly because of the factors Log^p[s23]/s23^2
   (Bernstein parameter 1.65 with respect to s23 = 0: about 1e-14 at 64 nodes).  All nodes of the list lie in (0, ya) (class parts,
   y112c_node.sh).  Output: the base file named in the 5th argument.  Former header follows. *)
(* 2026-12-25 07:55: H at the base point from its real factors; the per-class print skips the classes without a source (the run
   of 07:51 printed Table::iterb there; the stored g is not touched by it).
   y113b_ytop.wls (2026-12-25) = y113_ytop.wls with (1) the order through which the product of the two boxes is exact, (2) a stop if a class
   of that product falls outside the classes of the family, (3) the loss of orders of the residue terms counted with the power of the
   logarithm: a term s23^(kap eps - 1) Log^pw integrates to (kap eps)^-(pw + 1).
   y113_ytop.wls <node list> <tag prefix> <n1> <ya> (2026-12-25): Y1 = Y'(pair 1) of the top integral T = F12[1,1,1,1,1,1,1,1,1] at the base
   point (s, t, s23) = (3, -1/2, 1/3).
   In the system with pair 1 cut:  d/ds23 Y1(T) = (d/ds23 Log H) Y1(T) + S,  S = Sum_j b_j Y1(M_j)  (rows of y104_der.sh, s23 free:
   kf/F12_hd/K_ampE_base_y.txt),  H = s23^(-1-eps) (s - s23)^(-1-eps) / ((s t + s23)(1 + s + t - s23)).
   Y1 of the lower masters by the rule of y105_assemble.wls (0, A, A/2, product for the product of two boxes), class by class:
   the masters per class lam and power pw of Log[s23] come from the node files Kfam/F12_slnb_tr200.m.<prefix><k> (y112_transport.wls),
   M = Sum_lam s23^(lam eps) Sum_pw Log[s23]^pw fcl[lam][pw].
   Y1(T) = H g,  g = Sum_lam (formal antiderivative of (S/H)_lam): term by term in s23^(kap eps + n) Log^pw, kap = lam + 1, no constant
   (the class -1 part of Y1(T) has no term s23^(-1-eps): no region at that power).
   Nodes 1..n1 lie in [0, ya]: psi = s23^3 (s - s23)^(1+eps) (s t + s23)(1 + s + t - s23) sigma is a polynomial there (interpolation),
   integrated exactly against s23^(kap eps - 2) Log^pw.  The other nodes lie in [ya, 1/3]: interpolatory quadrature of the integrand.
   Output Kfam/F12_y1top_base.m. *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000; t0 = AbsoluteTime[];
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
nodesF = args[[1]]; px = args[[2]]; ya = ToExpression[args[[3]]]; outerF = args[[4]]; outF = args[[5]];
wp = 120; sB = 3; tB = -1/2; yB = 1/3;
ys = ToExpression /@ Select[StringSplit[Import[odir <> nodesF, "Text"], "\n"], StringLength[#] > 0 &]; nAll = Length[ys];
n1 = nAll; If[! AllTrue[ys, 0 < # < ya &], Print["FAIL: nodes outside (0, ya)"]; Exit[1]];
zo = Get[odir <> outerF]; If[! AssociationQ[zo] || zo["point"] =!= {sB, tB, ya} || ! KeyExistsQ[zo, "segExact"], Print["FAIL: the outer file is not a y114d file at (3, -1/2, ya)"]; Exit[1]];
ms = Get[odir <> "Kfam/F12_sl_disc.m"]["Masters"];
topM = F12[1, 1, 1, 1, 1, 1, 1, 1, 1]; bbM = F12[1, 1, 1, 1, 1, 1, 1, 1, 0];
(* Laurent polynomials in eps with numbers as coefficients *)
cut[e_, top_] := With[{x = Expand[e]}, If[x === 0, 0, Sum[eps^oo Coefficient[x, eps, oo], {oo, Exponent[x, eps, Min], top}]]];
imP[e_] := If[e === 0, 0, With[{x = Expand[e]}, Sum[eps^oo Im[Coefficient[x, eps, oo]], {oo, Exponent[x, eps, Min], Exponent[x, eps, Max]}]]];
setP[e_] := e /. {v_Real :> SetPrecision[v, wp], v_Complex :> SetPrecision[v, wp]};
lowO[e_] := If[e === 0, Infinity, Exponent[Expand[e], eps, Min]];
exSer[x_, top_] := Normal[Series[x, {eps, 0, top}]];   (* exact arguments only *)
(* rows *)
rowY = Association[Cases[ReadList[odir <> "kf/F12_hd/K_ampE_base_y.txt", Hold[Expression]], HoldPattern[Set[CO[AMP[0, 0, 1], m_], e_]] :> (m -> e), Infinity]];
If[! KeyExistsQ[rowY, topM], Print["FAIL: no row entry on the top integral"]; Exit[1]];
hL = (-1 - eps) Log[s23] + (-1 - eps) Log[sB - s23] - Log[sB tB + s23] - Log[1 + sB + tB - s23];
With[{df = Together[(rowY[topM] /. d -> 4 - 2 eps) - D[hL, s23]]}, stamp["rows: ", Length[rowY], " masters; coefficient of the top integral minus d Log H / d s23: ", InputForm[df]];
  If[df =!= 0, Print["FAIL: homogeneous term"]; Exit[1]]];
(* rule *)
hasCut[iv_, cuts_] := AnyTrue[cuts, (iv[[#[[1]]]] > 0 && iv[[#[[2]]]] > 0) &];
tauP = {5, 6, 7, 8, 1, 2, 3, 4, 9};
catOf[m_] := Module[{iv = List @@ m, h1, p2, h2},
   h1 = hasCut[iv, {{5, 8}, {5, 9}}]; p2 = iv[[6]] > 0 && iv[[8]] > 0; h2 = hasCut[iv, {{1, 4}, {1, 9}}];
   Which[! h1, 0, ! (p2 && h2), 1, iv[[tauP]] === iv && iv[[3]] == 0 && iv[[7]] == 0, 1/2, m === bbM, "prod", True, $Failed]];
lower = DeleteCases[Keys[rowY], topM]; cats = Association[Table[m -> catOf[m], {m, lower}]];
stamp["rule: value 0: ", Count[cats, 0], ", A: ", Count[cats, 1], ", A/2: ", InputForm[Keys[Select[cats, # === 1/2 &]]], ", product: ", InputForm[Keys[Select[cats, # === "prod" &]]], ", none: ", InputForm[Keys[Select[cats, # === $Failed &]]]];
If[MemberQ[Values[cats], $Failed], Print["FAIL: a master without a rule"]; Exit[1]];
posOf[m_] := With[{p = Position[ms, m]}, If[p === {}, None, p[[1, 1]]]];
used = Select[lower, cats[#] =!= 0 &]; facM = {F12[1, 1, 1, 1, 1, 0, 0, 1, 0], F12[0, 1, 0, 1, 1, 1, 1, 1, 0], F12[0, 1, 0, 1, 1, 0, 0, 1, 0]};
With[{miss = Select[Join[DeleteCases[used, bbM], If[MemberQ[used, bbM], facM, {}]], posOf[#] === None &]}, If[miss =!= {}, Print["FAIL: not stored masters: ", InputForm[miss]]; Exit[1]]];
(* node data *)
lamsAll = None; eTop = None;
node[k_] := Module[{trf = Get[odir <> "Kfam/F12_slnb_tr200.m." <> px <> ToString[k]], r0, fc, pr, eE, y1v = ys[[k]], y1c, bser, exS, exP, sig, cls, prodV = None, psi, pref},
   r0 = trf["res"][y1v]; fc = r0["fcl"]; pr = r0["pRow"]; eE = trf["kmax"] + trf["shift"];
   If[! AssociationQ[fc], Print["FAIL: no class parts in the file of node ", k]; Exit[1]];
   If[lamsAll === None, lamsAll = Keys[fc]; eTop = eE];
   cls[m_] := Association[Table[lam -> Map[setP[imP[#[[posOf[m]]]]] &, fc[lam]], {lam, Keys[fc]}]];   (* lam -> pw -> series *)
   bser = Association[Table[m -> exSer[rowY[m] /. {s23 -> y1v, d -> 4 - 2 eps}, 12], {m, used}]];
   exP = 99;
   If[MemberQ[used, bbM], Module[{ca = cls[facM[[1]]], cb = cls[facM[[2]]], cc = cls[facM[[3]]], lA, lB, lC},
     lA = Min[Map[lowO, Values /@ Values[ca], {2}]]; lB = Min[Map[lowO, Values /@ Values[cb], {2}]]; lC = lowO[cc[-1][0]];
     exP = Min[eE - pr[[posOf[facM[[1]]]]] + lB - lC, eE - pr[[posOf[facM[[2]]]]] + lA - lC, eE - pr[[posOf[facM[[3]]]]] + lA + lB - 2 lC]]];
   exS = Min[1, Min[Table[If[m === bbM, exP, eE - pr[[posOf[m]]]] + lowO[bser[m]], {m, used}]]];
   If[MemberQ[used, bbM], Module[{ca = cls[facM[[1]]], cb = cls[facM[[2]]], cc = cls[facM[[3]]], c0, lo, cf0, nI, dinv, cinv},
     If[AnyTrue[Flatten[Table[If[lam == -1 && pw == 0, 0, cc[lam][pw]], {lam, Keys[cc]}, {pw, Keys[cc[lam]]}]], # =!= 0 && Max[Abs[CoefficientList[# eps^20, eps]]] > 10^-40 &],
      Print["FAIL: the product of the two bubbles is not a pure class -1 term"]; Exit[1]];
     c0 = cc[-1][0]; lo = lowO[c0]; cf0 = Table[Coefficient[c0, eps, lo + q], {q, 0, 12}]; nI = 12;
     dinv = {}; Do[AppendTo[dinv, If[q == 0, 1/cf0[[1]], -Sum[cf0[[i1 + 1]] dinv[[q - i1 + 1]], {i1, 1, q}]/cf0[[1]]]], {q, 0, nI}];
     cinv = Sum[eps^(q - lo) dinv[[q + 1]], {q, 0, nI}];
     Do[If[! MemberQ[Keys[fc], mu + nu + 1] && AnyTrue[Flatten[Outer[Times, Values[ca[mu]], Values[cb[nu]]]], # =!= 0 &],
        Print["FAIL: the product of the two boxes has the class ", mu + nu + 1]; Exit[1]], {mu, Keys[ca]}, {nu, Keys[cb]}];
     prodV = Association[Table[lam -> Module[{acc = <||>},
          Do[If[mu + nu + 1 == lam, Do[With[{v = cut[ca[mu][p1] cb[nu][q1] cinv, exS + 2]}, If[v =!= 0, acc[p1 + q1] = Lookup[acc, p1 + q1, 0] + v]],
              {p1, Keys[ca[mu]]}, {q1, Keys[cb[nu]]}]], {mu, Keys[ca]}, {nu, Keys[cb]}]; acc], {lam, Keys[fc]}]]]];
   (* sigma per class and log power *)
   sig = Association[Table[lam -> Module[{acc = <||>},
        Do[With[{c1 = If[m === bbM, prodV[lam], Map[cats[m] # &, cls[m][lam]]]},
          KeyValueMap[Function[{pw, v}, If[v =!= 0, acc[pw] = Lookup[acc, pw, 0] + cut[bser[m] v, exS]]], c1]], {m, used}]; acc], {lam, Keys[fc]}]];
   pref = y1v^3 (sB - y1v) (sB tB + y1v) (1 + sB + tB - y1v) N[exSer[Exp[eps Log[sB - y1v]], 12], wp];
   psi = Map[Function[a, Map[cut[pref #, exS] &, a]], sig];
   <|"y" -> y1v, "psi" -> psi, "exS" -> exS, "E" -> eE|>];
stamp["reading ", nAll, " node files"];
nd = Table[node[k], {k, nAll}];
exS = Min[nd[[All, "exS"]]]; stamp["sources exact through eps^", exS, " (per node ", InputForm[Tally[nd[[All, "exS"]]]], "); classes ", lamsAll,
  "; powers of Log[s23] with a non-zero source per class ", InputForm[Table[lam -> Union[Flatten[Table[Keys[Select[x["psi"][lam], # =!= 0 &]], {x, nd}]]], {lam, lamsAll}]]];
pwsOf[lam_] := Union[Flatten[Table[Keys[x["psi"][lam]], {x, nd}]]];
psiV[k_, lam_, pw_] := cut[Lookup[nd[[k]]["psi"][lam], pw, 0], exS];
loAll = Min[Table[lowO[psiV[k, lam, pw]], {k, nAll}, {lam, lamsAll}, {pw, pwsOf[lam]}]]; stamp["lowest order of the sources eps^", loAll];
coefV[e_, o_] := If[e === 0, 0, Coefficient[e, eps, o]];
(* interval 1: polynomial in u = s23/ya through the nodes kset; formal integral of s23^(kap eps - 2) Log^pw psi *)
int1[kset_] := Module[{uu = ys[[kset]]/ya, V, nn = Length[kset], res = <||>, diag = {}, loss = 0},
   V = N[Table[uu[[k]]^j, {k, nn}, {j, 0, nn - 1}], 400];
   Do[Module[{kap = lam + 1, tot = 0},
      Do[Module[{cn, cpoly, la = Log[ya]},
         cn = Table[LinearSolve[V, Table[coefV[psiV[kset[[k]], lam, pw], o], {k, nn}]], {o, loAll, exS}];   (* [order, n + 1] *)
         cpoly = Table[Sum[eps^(loAll + io - 1) cn[[io, j + 1]], {io, Length[cn]}], {j, 0, nn - 1}];
         AppendTo[diag, {lam, pw, "largest |c_n|", N[Max[Abs[Flatten[cn]]], 3], "c_0", N[Max[Abs[cn[[All, 1]]]], 3], "c_1", N[Max[Abs[cn[[All, 2]]]], 3], "last three", N[Max[Abs[Flatten[cn[[All, -3 ;;]]]]], 3]}];
         If[kap != 0 && Max[Abs[cn[[All, 2]]]] > 10^-40 Max[Abs[Flatten[cn]]], loss = Max[loss, pw + 1]];
         Do[If[! (j == 1 && kap == 0),
           tot += Sum[cpoly[[j + 1]] (-1)^(pw - q1) (pw!/q1!) la^q1 If[j == 1, (kap eps)^-(pw - q1 + 1), N[exSer[(j - 1 + kap eps)^-(pw - q1 + 1), 14], wp]], {q1, 0, pw}]], {j, 0, nn - 1}]], {pw, pwsOf[lam]}];
      res[lam] = Expand[N[exSer[Exp[kap eps Log[ya]], 14], wp] tot/ya]], {lam, lamsAll}];
   {res, diag, loss}];
(* interval 2: interpolatory weights for the nodes kset on [ya, yB] *)
int2[kset_] := Module[{uu = (ys[[kset]] - ya)/(yB - ya), nn = Length[kset], w},
   w = (yB - ya) LinearSolve[Table[uu[[k]]^j, {j, 0, nn - 1}, {k, nn}], Table[1/(j + 1), {j, 0, nn - 1}]];
   Sum[w[[k]] Sum[Module[{yk = ys[[kset[[k]]]], kap = lam + 1},
       Sum[cut[N[exSer[Exp[kap eps Log[yk]], 14] Log[yk]^pw/yk^2, wp] psiV[kset[[k]], lam, pw], exS], {pw, pwsOf[lam]}]], {lam, lamsAll}], {k, nn}]];
{w1, dg1, loss1} = int1[Range[n1]]; stamp["interval [0, ", ya, "]: ", n1, " nodes"]; Scan[Print["   ", InputForm[#]] &, dg1];
{w1h, dg1h, loss1h} = int1[Range[1, n1, 2]]; stamp["   the same with every second node"];
w2 = -Total[(eps^#[[1]] SetPrecision[#[[2]], wp]) & /@ zo["segI"]]; w2h = w2;
stamp["interval [", ya, ", ", yB, "]: minus the integral over the segment of ", outerF, ", exact through eps^", zo["segExact"], "; its node check per order ", InputForm[N[zo["nodeCheck"], 3]]];
exG = Min[exS - loss1, zo["segExact"]]; Print["orders lost to the residue terms: ", loss1, "; g exact through eps^", exG];
gT = cut[Total[Values[w1]] + w2, exG]; gTh = cut[Total[Values[w1h]] + w2h, exG];
Print["per class, interval 1 (orders up to eps^", exG, "): ", InputForm[Table[lam -> If[w1[lam] === 0, {}, Table[{o, N[coefV[w1[lam], o], 12]}, {o, lowO[w1[lam]], exG}]], {lam, lamsAll}]]];
Print["terms of interval 1 below the lowest order of the sum that must cancel: orders ", {Min[lowO /@ Values[w1]], lowO[gT]}];
hB = N[exSer[yB^(-1 - eps) (sB - yB)^(-1 - eps)/((sB tB + yB) (1 + sB + tB - yB)), 14], wp];
y1T = cut[hB gT, exG]; y1Th = cut[hB gTh, exG];
Print["g = Y1(T)/H at the base point per order: ", InputForm[Table[{o, N[coefV[gT, o], 30]}, {o, lowO[gT], exG}]]];
Print["Y1(T) at the base point per order: ", InputForm[Table[{o, N[coefV[y1T, o], 30]}, {o, lowO[y1T], exG}]]];
Print["difference to the run with every second node, per order: ", InputForm[Table[{o, N[Abs[coefV[y1T - y1Th, o]], 3]}, {o, lowO[y1T], exG}]]];
With[{p = posOf[topM]}, Print["position of the top integral in the master list: ", p]];
Put[<|"point" -> {sB, tB, yB}, "g" -> Table[o -> coefV[gT, o], {o, lowO[gT], exG}], "Y1T" -> Table[o -> coefV[y1T, o], {o, lowO[y1T], exG}], "exactTo" -> exG, "exactSources" -> exS,
   "perClass1" -> w1, "interval2" -> w2, "outer" -> outerF, "nodeCheckOuter" -> zo["nodeCheck"], "nodes" -> {nodesF, px, nAll, ya}, "nodeCheck" -> Table[o -> Abs[coefV[y1T - y1Th, o]], {o, lowO[y1T], exG}]|>, odir <> outF];
stamp["done"];
