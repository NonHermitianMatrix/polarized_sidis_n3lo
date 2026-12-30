(* x110b_bdry_reg (2026-12-06; step 4 production, notes items 57, 74(b), 165, 167(h,i), 168): threshold constants c, exact, order by order in eps.
   As x110_bdry_reg.wls, with:
   - region data from x110b_regspec.m (all classes per master, numerator trees); a region row (m, lam, k) is used only if k is the minimal
     integer power of master m at exponent lam in the census (x107, regions_S.txt), so that no other region contributes at that order;
   - the homogeneous threshold rows of x108 (condC, item 165): coefficients that the region census says vanish (exponent absent, or power below
     the minimum), with their Jordan (log) partners; Jordan partners of the region rows (a single region has no logs);
   - the right-hand sides are expanded far enough for the row normalization.
   h_g(y) = Sum_j U_j (y-y_b)^j |y-y_b|^(eps J) c,  j U_j - eps (Rb U_j - U_j J) = eps Sum_(i<j) A_i U_(j-1-i);  M = Ty g.
   Region row:  [Sum_i T_i[m] U_(k-i)]_lam c_lam = R_m(eps) |s'|^(lam eps) s'^k,  R_m = sin(pi a_m) K_m/(sin(2 pi eps) K_sun).
   usage: x110b_bdry_reg.wls <fam> <K> [pinch] [chk]   -> Kfam/<fam>_sl_c110.m *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; K = ToExpression[args[[2]]];
usePinch = MemberQ[args, "pinch"]; doChk = MemberQ[args, "chk"];
Get[odir <> "gpl_int.m"]; Get[odir <> "x109b_regionLP.m"]; Get[odir <> "x110b_regspec.m"];
e = Get[odir <> "Kfam/" <> fam <> "_sl_eformv.m"]; A = e["A"]; sub = e["sub"]; R = e["R"]; S = e["S"]; n = Length[A];
b0 = Get[odir <> "Kfam/" <> fam <> "_sl_b0.m"]; dsc = Get[odir <> "Kfam/" <> fam <> "_sl_disc.m"];
blocks = Get[odir <> "Kfam/" <> fam <> "_sl_blocks.m"]["Blocks"]; ms = b0["Masters"][[S]]; fl = Get[odir <> "allch_e/families.m"][fam];
Ty = Together[DiagonalMatrix[1/b0["c"][[S]]] . (e["Tdiag"][[S, S]] /. s23 -> sub) . e["Tglob"]];
lines = StringSplit /@ Join @@ (Import[odir <> "allch_e/" <> #, "Lines"] & /@ {"regions_all1.txt", "regions_new2.txt"});
blk = Association[Cases[lines, {"BLK", fam, b_, _, ex_} :> (ToExpression[b] -> Union[Round[ToExpression /@ StringSplit[ex, ","]]])]];
popB = Flatten[Cases[lines, {"POP", fam, p_} :> ToExpression /@ StringSplit[p, ","]]];
popEx = DeleteCases[Union[Flatten[Lookup[blk, popB, {}]]], 0];
regS = Association[Cases[StringSplit /@ Import[odir <> "allch_e/regions_S.txt", "Lines"], {"REG", fam, i_, pr_, fl___} :>
     (ToExpression[i] -> {Association[(Rule @@ Round[ToExpression[StringSplit[#, ":"]]]) & /@ StringSplit[pr, ","]], {fl} === {"NUM"}})]];
idxFull = dsc["Idx"][[S]];
blkOf = Table[FirstPosition[blocks, l_List /; MemberQ[l, idxFull[[i]]], {0}, {1}][[1]], {i, n}];
Em = Table[If[KeyExistsQ[regS, i], Keys[regS[i][[1]]], Lookup[blk, blkOf[[i]], None]], {i, n}];
nMin = Table[If[KeyExistsQ[regS, i] && ! regS[i][[2]], regS[i][[1]], <||>], {i, n}];
If[R === None, rho[_] := 1, s0 = Limit[sub, y -> Infinity]; k0 = Sqrt[R /. s23 -> s0]; rho[yv_] := k0 + yv ((sub /. y -> yv) - s0)];
pre[sv_] := Select[y /. Solve[Numerator[Together[sub - sv]] == 0, y], Im[N[#]] == 0 && N[rho[#]] > 0 &];
yb = First[pre[0]]; yp = First[pre[3/2]]; spv = D[sub, y] /. y -> yb;
If[! MemberQ[{Integer, Rational}, Head[yb]], Print["threshold point not rational"]; Exit[2]];
Rb = Together[(y - yb) A] /. y -> yb; evR = Round[Eigenvalues[N[Rb, 30]]];
lams = Select[popEx, MemberQ[evR, #] &];
Bl = Association[Table[l -> Transpose[NullSpace[MatrixPower[Rb - l IdentityMatrix[n], Count[evR, l]]]], {l, lams}]];
Jl = Association[Table[l -> LinearSolve[Transpose[Bl[l]] . Bl[l], Transpose[Bl[l]] . Rb . Bl[l]], {l, lams}]];
dl = Length[First[Bl[#]]] & /@ lams; d = Total[dl]; off = Association[Thread[lams -> Most[Prepend[Accumulate[dl], 0]]]];
stamp[fam, ": ", n, " masters; populated ", Thread[lams -> dl], " (d = ", d, "); semisimple ", Table[Jl[l] === l IdentityMatrix[Length[Jl[l]]], {l, lams}],
  "; y_b = ", InputForm[yb], ", s23'(y_b) = ", InputForm[spv]];
(* exact region specs; a row (m, lam, k) only at the census minimum k *)
specL = {}; refused = {};
Do[If[KeyExistsQ[regS, m], Module[{sps = Quiet[regionSpecs[fl, List @@ ms[[m]]]]},
    If[sps === {}, AppendTo[refused, {m, Union[whyNone]}]];
    Do[With[{lam = If[sp["cls"] === "-1", -1, -2]}, With[{k = Round[(sp["aexp"] - lam eps) /. eps -> 0]},
        Which[! MemberQ[lams, lam] || ! KeyExistsQ[regS[m][[1]], lam], Null,
         regS[m][[1]][lam] =!= k, AppendTo[refused, {m, "class " <> sp["cls"] <> " at k = " <> ToString[k] <> ", census minimum " <> ToString[regS[m][[1]][lam]]}],
         True, AppendTo[specL, Append[sp, {"m" -> m, "lam" -> lam, "k" -> k}]]]]], {sp, sps}]]], {m, n}];
stamp["exact region rows: ", Length[specL], " (masters ", Length[Union[#["m"] & /@ specL]], " of ", Length[regS], " with census data): ",
  InputForm[{#["m"], #["cls"], #["k"], Length[#["terms"]]} & /@ specL]];
Print["   refused: ", InputForm[refused]];
If[doChk, Do[With[{num = Quiet[regionLP[fl, List @@ ms[[sp["m"]]], -3/10]], sv = specNum[sp, -3/10]},
    Print["   spec check m = ", sp["m"], " ", sp["cls"], ": exact spec ", N[sv, 12], "; x109 ", InputForm[N[Select[num, #[[1]] === StringTake[sp["cls"], 2] &][[All, 3]], 12]]]], {sp, specL}]];
(* Laurent data of Ty at y_b and Frobenius U_j as eps-series *)
val[x_] := If[x === 0, Infinity, With[{t = Together[x /. y -> yb + z]}, Exponent[Numerator[t], z, Min] - Exponent[Denominator[t], z, Min]]];
kc = Max[2, Max[Append[#["k"] & /@ specL, 0]]];
p = Max[0, -Min[Map[val, Ty, {2}]]]; jmax = p + kc;
Ti = Association[Table[i -> Map[SeriesCoefficient[# /. y -> yb + z, {z, 0, i}] &, Ty, {2}], {i, -p, kc}]];
Areg = Together[A - Rb/(y - yb)];
Ai = Table[Map[SeriesCoefficient[# /. y -> yb + z, {z, 0, i}] &, Areg, {2}], {i, 0, jmax}];
Ke = K + 6;
Useries = Association[Table[l -> Module[{U = Table[Table[If[j == 0 && m == 0, Bl[l], 0 Bl[l]], {m, 0, Ke}], {j, 0, jmax}]},
      Do[Do[U[[j + 1, m + 1]] = (Rb . U[[j + 1, m]] - U[[j + 1, m]] . Jl[l] + Sum[Ai[[i + 1]] . U[[j - i, m]], {i, 0, j - 1}])/j, {m, 1, Ke}], {j, 1, jmax}];
      Table[Sum[eps^m U[[j + 1, m + 1]], {m, 0, Ke}], {j, 0, jmax}]], {l, lams}]];
rowOf[m_, l_, k_] := Module[{rv = ConstantArray[0, d]},
   rv[[off[l] + Range[Length[Jl[l]]]]] = Together[Sum[If[k - i >= 0 && k - i <= jmax, Ti[i][[m]] . Useries[l][[k - i + 1]], 0], {i, -p, k}]]; rv];
jordan[rv_, l_] := Rest[NestList[Together[# . SparseArray[Band[{1, 1}] -> Table[Jl[q] - If[q === l, l, 0] IdentityMatrix[Length[Jl[q]]], {q, lams}]]] &, rv,
     Length[Jl[l]] - 1]];   (* log partners: rv . (J - lam)^j, j >= 1 *)
stamp["Laurent order of T at y_b ", p, "; Frobenius to j = ", jmax];
(* rows: {label, row vector (eps-series), rhs spec or 0} *)
allRows = {};
Do[Module[{rv = rowOf[sp["m"], sp["lam"], sp["k"]]}, AppendTo[allRows, {{"region", sp["m"], sp["cls"], sp["k"]}, rv, sp}];
   Do[AppendTo[allRows, {{"region-log", sp["m"], sp["k"]}, q, 0}], {q, jordan[rv, sp["lam"]]}]], {sp, specL}];
nReg = Length[allRows];
Do[If[ListQ[Em[[m]]] && (! MemberQ[Em[[m]], l] || KeyExistsQ[nMin[[m]], l]),
   Do[Module[{rv = rowOf[m, l, k]}, Do[AppendTo[allRows, {{"zero", m, l, k}, q, 0}], {q, Prepend[jordan[rv, l], rv]}]],
    {k, -p, If[MemberQ[Em[[m]], l], Min[kc, nMin[[m]][l] - 1], kc]}]], {m, n}, {l, lams}];
allRows = Select[allRows, AnyTrue[#[[2]], Function[c, c =!= 0]] &];
stamp["rows: region ", Count[allRows, {{"region", __}, __}], ", region-log ", Count[allRows, {{"region-log", __}, __}], ", zero (census) ", Count[allRows, {{"zero", __}, __}]];
(* pinch rows (x103 machinery), only where the pinch conditions are verified (option) *)
If[usePinch, Module[{forms, M0, odd, M, fb, fp, nf, Bc, Jc, step, Pw, evp, posEv, Wp, regL, NL, Ec},
   forms = Select[Union[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[A]]], ! FreeQ[#, y] &];
   forms = (Expand[#/Coefficient[#, y, Exponent[#, y]]] &) /@ forms; nf = Length[forms];
   resM[pp_] := Map[Function[a, Module[{na = Numerator[a], da = Denominator[a], kk, Q, g, inv, jk},
        kk = 0; While[PolynomialRemainder[da, pp^(kk + 1), y] === 0, kk++];
        Which[kk == 0, 0, kk > 1, $Failed, True, Q = PolynomialQuotient[da, pp, y]; {g, {inv, jk}} = PolynomialExtendedGCD[Q D[pp, y], pp, y];
         Together[PolynomialRemainder[Together[na inv/g], pp, y]]]]], Together[A], {2}];
   M0 = resM /@ forms; odd = Select[Range[nf], ! FreeQ[M0[[#]], y] &];
   {forms, M} = Transpose[Join[Table[{forms[[f]], M0[[f]]}, {f, Complement[Range[nf], odd]}],
       Flatten[Table[Function[r, {y - r, Map[Expand, M0[[f]] /. y -> r, {2}]}] /@ ToRadicals[y /. Solve[forms[[f]] == 0, y]], {f, odd}], 1]]];
   nf = Length[forms];
   fb = SelectFirst[Range[nf], (forms[[#]] /. y -> yb) == 0 &]; fp = SelectFirst[Range[nf], Simplify[(forms[[#]] /. y -> yp) == 0] &];
   Bc = Join @@ Table[Transpose[Bl[l]], {l, lams}] // Transpose; Jc = SparseArray[Band[{1, 1}] -> Table[Jl[l], {l, lams}]] // Normal;
   step[P_] := Merge[Join[Flatten[Table[KeyValueMap[Function[{w, m}, With[{mm = Expand[M[[f]] . m]}, If[AllTrue[Flatten[mm], # === 0 &], Nothing, Prepend[w, f] -> mm]]], P],
         {f, DeleteCases[Range[nf], fb]}]], KeyValueMap[Function[{w, m}, With[{mm = Rb . m - m . Jc}, If[AllTrue[Flatten[mm], # === 0 &], Nothing, Prepend[w, 0] -> mm]]], P]], Total];
   Pw = NestList[step, <|{} -> Bc|>, K];
   evp = Round[Re[Eigenvalues[N[M[[fp]], 40]]]]; posEv = Select[Union[evp], # > 0 &];
   Wp = Flatten[Table[NullSpace[Transpose[Expand[MatrixPower[M[[fp]] - l IdentityMatrix[n], Count[evp, l]]]]], {l, posEv}], 1];
   regL[w_List] := regL[w] = Which[w === {}, <|{} -> 1|>, First[w] =!= fp, <|w -> 1|>, AllTrue[w, # === fp &], <||>,
      True, Module[{kk = LengthWhile[w, # === fp &], u}, u = Drop[w, kk];
       Merge[Table[(-1/kk) # & /@ regL[Join[ConstantArray[fp, kk - 1], Take[u, q], {fp}, Drop[u, q]]], {q, 1, Length[u]}], Total]]];
   NL = Table[Merge[Flatten[KeyValueMap[Function[{w, m}, With[{wm = Expand[Wp . m]}, KeyValueMap[#1 -> #2 wm &, regL[w]]]], Pw[[k + 1]]]], Total], {k, 0, K}];
   Ec = MatrixExp[eps Jc Log[Abs[yp - yb]]];
   With[{Nser = Sum[eps^k Total[KeyValueMap[If[#1 === {}, 1, IW[#1]] #2 &, NL[[k + 1]]]], {k, 0, K}] . Ec},
    Do[AppendTo[allRows, {{"pinch", a0}, Nser[[a0]], 0}], {a0, Length[Wp]}]];
   pinchData = <|"forms" -> forms, "fb" -> fb, "fp" -> fp|>;
   stamp["pinch rows added: ", Length[Wp]]]];
(* normalization: every row starts at eps^0; rhs expanded far enough *)
nr = Length[allRows];
ordList[ex_, kmin_, kmax_] := Table[Together[SeriesCoefficient[ex, {eps, 0, j}]], {j, kmin, kmax}];
lowOrd[ex_] := If[ex === 0, Infinity, Module[{s = Series[ex, {eps, 0, Ke - 2}]}, If[Head[s] === SeriesData, s[[4]]/s[[6]], 0]]];
rOrd = Table[Min[lowOrd /@ allRows[[i, 2]]], {i, nr}];
rhsS = Table[If[allRows[[i, 3]] === 0, 0, specRhs[allRows[[i, 3]], allRows[[i, 3]]["lam"], allRows[[i, 3]]["k"], spv, K + Max[0, rOrd[[i]]] + 1]], {i, nr}];
stamp["right-hand sides expanded"];
rhsOrd = Table[lowOrd[rhsS[[i]]], {i, nr}];
kmin = Min[Append[rhsOrd - rOrd, 0]];
Lc = Table[Transpose[Table[ordList[allRows[[i, 2, c]] eps^-rOrd[[i]], 0, K - kmin], {c, d}]], {i, nr}];   (* Lc[[i, j+1]] = row i at eps^j *)
rc = Table[If[rhsS[[i]] === 0, ConstantArray[0, K - kmin + 1], ordList[rhsS[[i]] eps^-rOrd[[i]], kmin, K]], {i, nr}];
L0 = Lc[[All, 1]];
If[! FreeQ[L0, IW | G1], Print["leading matrix not rational"]; Exit[1]];
rk0 = MatrixRank[L0]; stamp["rows ", nr, "; leading matrix rank ", rk0, " of d = ", d, "; kmin = ", kmin];
If[rk0 < d, Module[{nn = NullSpace[L0]},
   Print["rank deficient: ", Length[nn], " free directions remain"];
   Do[Print["   null direction ", InputForm[v], " (per lambda: ", Table[l -> AnyTrue[v[[off[l] + Range[Length[Jl[l]]]]], # =!= 0 &], {l, lams}], ")"];
    Print["      populates (m, master, lam, k, census, refused?): ", InputForm[Select[Flatten[Table[{m, ms[[m]], l, k, Lookup[regS, m, {None}][[1]],
          MemberQ[refused[[All, 1]], m]}, {m, n}, {l, lams}, {k, 0, 1}], 2], Together[rowOf[#[[1]], #[[3]], #[[4]]] . v] =!= 0 &]]], {v, nn}];
   Exit[3]]];
sel = {}; Do[If[MatrixRank[L0[[Append[sel, i]]]] > Length[sel], AppendTo[sel, i]], {i, Join[Select[Range[nr], rhsS[[#]] === 0 &], Select[Range[nr], rhsS[[#]] =!= 0 &]]}];
sel = Take[sel, d]; L0i = Inverse[L0[[sel]]];
cs = {};
Do[With[{rhsk = Table[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 1, k - kmin}], {i, sel}]},
   AppendTo[cs, Expand[L0i . rhsk]]], {k, kmin, K}];
stamp["solved orders ", kmin, " .. ", K, "; rows used ", InputForm[allRows[[sel, 1]]]];
(* numerical values: G1 by gplNum, IW by the word ODE (pinch rows) *)
g1s = Union[Cases[{cs, rc}, G1[_], Infinity]];
g1v = Association[Table[g -> gplNum[<|g[[1]] -> 1|>], {g, g1s}]];
stamp["GPL values: ", Length[g1s], " words"];
iws = Union[Cases[{cs, Lc}, IW[_], Infinity]];
If[iws =!= {}, Module[{forms = pinchData["forms"], nf, allw, L, idx, lk, rk, sg, dlf, rhsF, vend},
   nf = Length[forms]; allw = Union[Flatten[Table[Drop[w, j], {w, iws /. IW[w_] :> w}, {j, 0, Length[w] - 1}], 1]];
   L = Length[allw]; idx = Association[Thread[allw -> Range[L]]];
   lk = Table[First[w] + 1, {w, allw}]; rk = Table[If[Length[w] == 1, 1, idx[Rest[w]] + 1], {w, allw}];
   sg = Sign[N[yp - yb]];
   dlf = Function[Evaluate[tt], Evaluate[Prepend[Table[sg D[Log[forms[[f]]], y] /. y -> yb + sg tt, {f, nf}], 1/tt]]];
   rhsF[t_?NumericQ, vv_?VectorQ] := dlf[t][[lk]] Prepend[vv, 1][[rk]];
   vend = NDSolveValue[{vv'[yy] == rhsF[yy, vv[yy]], vv[10^-25] == ConstantArray[0, L]}, vv[N[sg (yp - yb), 60] - 10^-22], {yy, 10^-25, N[sg (yp - yb), 60] - 10^-22},
     WorkingPrecision -> 30, PrecisionGoal -> 20, AccuracyGoal -> 25, MaxSteps -> 10^6, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   iwv = Association[Table[IW[allw[[k]]] -> vend[[k]], {k, L}]]], iwv = <||>];
numV[x_] := N[x /. g1v /. iwv, 20];
csN = numV /@ cs;
res = Table[Max[Abs[Table[numV[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 0, k - kmin}]], {i, nr}]]], {k, kmin, K}];
stamp["consistency of all ", nr, " rows, per order (max |residual|): ", N[res, 3]];
Do[Print["c at eps^", kmin + k - 1, ": ", InputForm[N[csN[[k]], 12]]], {k, Length[cs]}];
Put[<|"c" -> cs, "kmin" -> kmin, "lams" -> lams, "Bl" -> Bl, "Jl" -> Jl, "rows" -> allRows[[All, 1]], "sel" -> sel, "G1" -> g1v, "IW" -> iwv,
   "yb" -> yb, "yp" -> yp, "sub" -> sub, "S" -> S, "Masters" -> e["Masters"]|>, odir <> "Kfam/" <> fam <> "_sl_c110.m"];
stamp["done"];
