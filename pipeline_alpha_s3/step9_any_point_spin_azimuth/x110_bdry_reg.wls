(* x110_bdry_reg (2026-12-06; step 4 production, notes items 57, 74(b), 165, 167(h,i)): threshold constants c of the discontinuity
   subsystem, exact, order by order in eps, from REGION rows (and pinch rows where verified).
   Representation (as x106/x108): h_g(y) = Sum_j U_j(eps) (y - y_b)^j |y - y_b|^(eps J) c,  U_0 = B (populated generalized eigenspaces of the
   residue Rb, exponents from the census -- x103 had {-2,-3,-4} hard-coded and dropped the two-particle block -1),
     j U_j - eps (Rb U_j - U_j J) = eps Sum_(i<j) A_i U_(j-1-i)   (Frobenius, solved as eps-series);  M = Ty g,  Ty = Sum_i T_i (y - y_b)^i.
   Region row (m, lam, k):  [Sum_i T_i[m] . U_(k-i)]_lam . c_lam = R_m(eps) |s'|^(lam eps) s'^k,   R_m = sin(pi a_m) K_m/(sin(2 pi eps) K_sun),
     K_m exact (x110_regspec.m: Gamma factors x one-fold Euler integral -> GPLs G1[w] = G(w;1), gpl_int.m).
   Pinch rows (option "pinch"): the x103 conditions W+ Q_reg(y_p) B |y_p - y_b|^(eps J) c = 0 (words IW at y_p), only for families whose pinch
     conditions are consistent with the region rows (x109 census).
   Solve: rows normalized to start at eps^0; c = Sum_(k >= kmin) eps^k c_k, L_0 c_k = r_k - Sum_(j>=1) L_j c_(k-j) with an exact left inverse of L_0
   (rank d required); all surplus rows are checks (numerical residuals per order).
   usage: x110_bdry_reg.wls <fam> <K> [pinch]   -> Kfam/<fam>_sl_c110.m *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; K = ToExpression[args[[2]]]; usePinch = MemberQ[args, "pinch"];
Get[odir <> "gpl_int.m"]; Get[odir <> "x109b_regionLP.m"]; Get[odir <> "x110_regspec.m"];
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
If[R === None, rho[_] := 1, s0 = Limit[sub, y -> Infinity]; k0 = Sqrt[R /. s23 -> s0]; rho[yv_] := k0 + yv ((sub /. y -> yv) - s0)];
pre[sv_] := Select[y /. Solve[Numerator[Together[sub - sv]] == 0, y], Im[N[#]] == 0 && N[rho[#]] > 0 &];
yb = First[pre[0]]; yp = First[pre[3/2]]; spv = D[sub, y] /. y -> yb;
If[! MemberQ[{Integer, Rational}, Head[yb]], Print["threshold point not rational"]; Exit[2]];
Rb = Together[(y - yb) A] /. y -> yb; evR = Round[Eigenvalues[N[Rb, 30]]];
lams = Select[popEx, MemberQ[evR, #] &];
Bl = Association[Table[l -> Transpose[NullSpace[MatrixPower[Rb - l IdentityMatrix[n], Count[evR, l]]]], {l, lams}]];
Jl = Association[Table[l -> LinearSolve[Transpose[Bl[l]] . Bl[l], Transpose[Bl[l]] . Rb . Bl[l]], {l, lams}]];
dl = Length[First[Bl[#]]] & /@ lams; d = Total[dl]; off = Association[Thread[lams -> Most[Prepend[Accumulate[dl], 0]]]];
stamp[fam, ": ", n, " masters; populated ", Thread[lams -> dl], " (d = ", d, "); y_b = ", InputForm[yb], ", s23'(y_b) = ", InputForm[spv]];
(* region specs for every master with region data *)
specs = Association[Table[If[KeyExistsQ[regS, m], With[{sp = Quiet[regionSpec[fl, List @@ ms[[m]]]]},
      If[AssociationQ[sp], With[{lam = Switch[sp["cls"], "-1", -1, _, -2]}, With[{k = Round[(sp["aexp"] - lam eps) /. eps -> 0]},
          If[MemberQ[lams, lam] && KeyExistsQ[regS[m][[1]], lam], m -> Append[sp, {"lam" -> lam, "k" -> k}], Nothing]]], Nothing]], Nothing], {m, n}]];
stamp["exact region specs: ", Length[specs], " masters ", InputForm[KeyValueMap[{#1, #2["cls"], #2["lam"], #2["k"], #2["euler"] =!= None} &, specs]]];
(* check of the specs against the numerical evaluator x109 at eps = -3/10 *)
Do[With[{num = Quiet[regionLP[fl, List @@ ms[[m]], -3/10]], sv = specNum[specs[m], -3/10]},
   With[{r = SelectFirst[num, (#[[1]] === specs[m]["cls"] || (#[[1]] === "-2" && specs[m]["cls"] === "-2n" && Abs[#[[2]] + 2 (-3/10)] < 10^-9)) &, None]},
    Print["   spec check m = ", m, " ", specs[m]["cls"], ": exact-spec value ", N[sv, 12], If[r === None, "  (x109: none)", "  x109 " <> ToString[N[r[[3]], 12]]]]]], {m, Keys[specs]}];
(* Laurent data of Ty at y_b (rows of the region masters only) and Frobenius U_j as eps-series *)
val[x_] := If[x === 0, Infinity, With[{t = Together[x /. y -> yb + z]}, Exponent[Numerator[t], z, Min] - Exponent[Denominator[t], z, Min]]];
rowsM = Keys[specs]; kmax = Max[Append[Values[#["k"] & /@ specs], 0]];
p = Max[0, -Min[Map[val, Ty[[rowsM]], {2}]]]; jmax = p + kmax;
Ti = Association[Table[i -> Map[SeriesCoefficient[# /. y -> yb + z, {z, 0, i}] &, Ty[[rowsM]], {2}], {i, -p, kmax}]];
Areg = Together[A - Rb/(y - yb)];
Ai = Table[Map[SeriesCoefficient[# /. y -> yb + z, {z, 0, i}] &, Areg, {2}], {i, 0, jmax}];
Ke = K + 6;   (* eps orders kept in the U series (poles of T in eps) *)
Useries = Association[Table[l -> Module[{U = Table[Table[If[j == 0 && m == 0, Bl[l], 0 Bl[l]], {m, 0, Ke}], {j, 0, jmax}]},
      Do[Do[U[[j + 1, m + 1]] = (Rb . U[[j + 1, m]] - U[[j + 1, m]] . Jl[l] + Sum[Ai[[i + 1]] . U[[j - i, m]], {i, 0, j - 1}])/j, {m, 1, Ke}], {j, 1, jmax}];
      Table[Sum[eps^m U[[j + 1, m + 1]], {m, 0, Ke}], {j, 0, jmax}]], {l, lams}]];
stamp["Laurent order of T at y_b ", p, "; Frobenius to j = ", jmax];
(* region rows: list of {label, row vector (length d, eps-series), rhs (eps-series)} *)
regRows = Table[Module[{sp = specs[m], l, k, im, rv = ConstantArray[0, d], ser},
    l = sp["lam"]; k = sp["k"]; im = First[Flatten[Position[rowsM, m]]];
    rv[[off[l] + Range[Length[Jl[l]]]]] = Sum[If[k - i >= 0 && k - i <= jmax, Ti[i][[im]] . Useries[l][[k - i + 1]], 0], {i, -p, k}];
    {{"region", m, l, k}, rv, specRhs[sp, l, k, spv, K]}], {m, rowsM}];
stamp["region rows built: ", Length[regRows]];
(* eps-coefficient lists; every row normalized to start at eps^0 in its row vector *)
ordList[ex_, kmin_, kmax_] := Table[Together[SeriesCoefficient[ex, {eps, 0, j}]], {j, kmin, kmax}];
lowOrd[ex_] := Module[{s = Series[ex, {eps, 0, Ke - 2}]}, If[Head[s] === SeriesData, s[[4]]/s[[6]], If[ex === 0, Infinity, 0]]];
allRows = regRows;
(* pinch rows (x103 machinery) *)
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
   pinchData = <|"forms" -> forms, "fb" -> fb, "fp" -> fp, "yb" -> yb, "yp" -> yp|>;
   stamp["pinch rows added: ", Length[Wp]]]];
(* normalization and order-by-order solve *)
nr = Length[allRows];
rOrd = Table[Min[lowOrd /@ allRows[[i, 2]]], {i, nr}];
rhsOrd = Table[If[allRows[[i, 3]] === 0, Infinity, lowOrd[allRows[[i, 3]]]], {i, nr}];
kmin = Min[Append[rhsOrd - rOrd, 0]];
Lc = Table[Table[ordList[allRows[[i, 2, c]] eps^-rOrd[[i]], 0, K - kmin], {c, d}] // Transpose, {i, nr}];   (* Lc[[i, j+1]] = row i at eps^j *)
rc = Table[If[allRows[[i, 3]] === 0, ConstantArray[0, K - kmin + 1], ordList[allRows[[i, 3]] eps^-rOrd[[i]], kmin, K]], {i, nr}];
L0 = Lc[[All, 1]];
If[! FreeQ[L0, IW | G1], Print["leading matrix not rational"]; Exit[1]];
rk0 = MatrixRank[L0]; stamp["rows ", nr, "; leading matrix rank ", rk0, " of d = ", d, "; kmin = ", kmin];
If[rk0 < d, Print["rank deficient: free directions remain (more region classes needed)"];
  Print["null directions ", InputForm[NullSpace[L0]]]; Exit[3]];
sel = {}; Do[If[MatrixRank[L0[[Append[sel, i]]]] > Length[sel], AppendTo[sel, i]], {i, Join[Select[Range[nr], allRows[[#, 3]] === 0 &], Select[Range[nr], allRows[[#, 3]] =!= 0 &]]}];
sel = Take[sel, d]; L0i = Inverse[L0[[sel]]];
cs = {};
Do[With[{rhsk = Table[rc[[i, k - kmin + 1]] - Sum[Lc[[i, j + 1]] . cs[[k - j - kmin + 1]], {j, 1, k - kmin}], {i, nr}]},
   AppendTo[cs, Expand[L0i . rhsk[[sel]]]]], {k, kmin, K}];
stamp["solved orders ", kmin, " .. ", K, "; rows used ", InputForm[allRows[[sel, 1]]]];
(* numerical values: GPLs G1 by gplNum, IW by the word ODE (pinch) *)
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
Do[Print["c(eps = ", ee, ") truncated: ", InputForm[N[Sum[ee^(kmin + k - 1) csN[[k]], {k, Length[cs]}], 12]]], {ee, {-1/20, -1/40}}];
Put[<|"c" -> cs, "kmin" -> kmin, "lams" -> lams, "Bl" -> Bl, "Jl" -> Jl, "rows" -> allRows[[All, 1]], "sel" -> sel, "G1" -> g1v, "IW" -> iwv,
   "specs" -> specs, "yb" -> yb, "yp" -> yp, "sub" -> sub, "S" -> S, "Masters" -> e["Masters"]|>, odir <> "Kfam/" <> fam <> "_sl_c110.m"];
stamp["done"];
