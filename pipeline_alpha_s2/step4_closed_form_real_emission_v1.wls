(* n10_simplify (2026-12-04): closed form of the real emission of one target (hat, spin pair) of one sector:
     each of OrdPole, OrdFin (fixed s23) and Vh[n], Vs[n] (endpoint, n = -1, 0, 1) as  Sum_Phi Phi x (single rational function),
     Phi = products of the few logarithms / dilogarithms / constants of the sector tables (and Lam for the part odd in Lam).
   Structure used: every integrand coefficient is Sum KK(Q,s,t) x s23^k sigma^a Delta'^b x (colour) x (D-monomial); the KK are combined first
   (three variables), all s23- and eps-dependence sits in small universal factors u, G built from the tables.
   Usage: WolframKernel -script step4_closed_form_real_emission_v1.wls <channel> <sector> <hat> <j> <i> *)
$HistoryLength = 0;
Get["/u/scratch/r/rushil/detector_test/nlo2/library_real_emission_evaluation.wl"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
{ch, sec} = args[[1 ;; 2]]; hat = ToExpression[args[[3]]]; pr = ToExpression /@ args[[4 ;; 5]];
mydir = "/u/scratch/r/rushil/detector_test/nlo2/";
tag[{j_, i_}] := If[j == i, ToString[j], ToString[j] <> "_" <> ToString[i]];
name = ch <> "_" <> sec <> "_F" <> ToString[hat] <> "_" <> tag[pr];
out = mydir <> "real_s/"; If[! DirectoryQ[out], CreateDirectory[out]];
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
tables = Get[mydir <> "real_e/" <> ch <> "_" <> sec <> "_tables.m"];
{basis, taub, hbk, sbk, rho, rhoS} = tables /@ {"basis", "taub", "hbk", "sbk", "rho", "rhoS"};
If[! FreeQ[{hbk, sbk, rhoS, rho}, Lam], Print["Lam outside the fixed-s23 table"]; Abort[]];
lam2 = (s + t)^2 + 4 Q^2 s23;
W = {{0, 1/2, 1/2}, {2 Q^2/(Q^2 + s), Q^2/(Q^2 + s), Q^2/(Q^2 + s)}};
dec2 = mydir <> "dec2/" <> ch <> "_" <> sec <> "/";
file2[a_, {j_, i_}] := dec2 <> "e_" <> ToString[a] <> "_" <> ToString[j] <> "_" <> ToString[i] <> ".m";
rules = Merge[Table[If[FileExistsQ[file2[a, pr]] && W[[hat, a]] =!= 0, Map[Function[asc, (W[[hat, a]] # &) /@ asc], Get[file2[a, pr]]], <||>], {a, 3}], Merge[#, Total] &];
If[Length[rules] == 0, Print["no integrand for this target"]; Quit[]];
(* 14-exponent key -> {{k, es, ed}, {a, b3, b1}, kinematic constant of transverseK^n, colour/charge monomial} *)
red14s[ex_] := Module[{k = ex[[1]] - ex[[2]], n = ex[[8]] - ex[[9]]}, If[OddQ[n], Print["odd power of transverseK"]; Abort[]];
   {If[Length[ex] >= 15 && ex[[15]] != 0, {k, n/2 - ex[[3]], n/2 - ex[[4]], -ex[[15]]}, {k, n/2 - ex[[3]], n/2 - ex[[4]]}], If[Length[ex] >= 16 && ex[[16]] != 0, {ex[[5]], ex[[6]], ex[[7]], ex[[16]]}, {ex[[5]], ex[[6]], ex[[7]]}],
    (-1)^(n/2) (Q^2 + s)^(-n), SUNN^(ex[[10]] - ex[[11]]) chargeRatio^ex[[12]] eq^ex[[13]] eqp^ex[[14]]}];
EO = Q^4 + Q^2 s - 2 Q^2 s23 + Q^2 t - s t;      (* denominator of the outgoing-gluon linear polarisation vector *)
gfix[{k_, es_, ed_}] := s23^k (Q^2 + s - s23 + t)^es (Q^2 s23 + s t)^ed;
gfix[{k_, es_, ed_, ee_}] := s23^k (Q^2 + s - s23 + t)^es (Q^2 s23 + s t)^ed EO^ee;
toT[x_] := Which[Head[x] === SeriesData, If[x[[6]] =!= 1, Print["fractional series"]; Abort[]]; {x[[4]], x[[5]], x[[3]]}, True, Print["not a series: ", Short[x]]; Abort[]];
gserT[key_] := gserT[key] = toT[Series[gfix[key], {s23, 0, 2}] + O[s23]^3];
(* bp: power of 1/(D + 1), from the rank-4 transverse angular average of two linearly polarised gluons *)
dser[{a_, b3_, b1_, bp_ : 0}] := dser[{a, b3, b1, bp}] = With[{sr = Series[(4 - 2 eps)^a (1 - 2 eps)^-b3 (3 - 2 eps)^-b1 (5 - 2 eps)^-bp, {eps, 0, 2}] + O[eps]^3}, Table[SeriesCoefficient[sr, l], {l, 0, 2}]];
(* ---- step 1: the coefficients KK[{m, key3, colour}] = {eps^0, eps^1, eps^2}, rational in Q, s, t ---- *)
flat = Flatten[KeyValueMap[Function[{m, asc}, KeyValueMap[Function[{ex, cf}, With[{r = red14s[ex]}, {{m, r[[1]], r[[4]]}, r[[2]], cf r[[3]]}]], asc]], rules], 1];
groups = GatherBy[flat, #[[{1, 2}]] &];
stamp["terms ", Length[flat], ", groups ", Length[groups], ", leaves ", LeafCount[flat]];
LaunchKernels[With[{c = Environment["SLURM_CPUS_PER_TASK"]}, If[StringQ[c], ToExpression[c], 8]]];
Kp = ParallelMap[Function[g, {g[[1, 1]], g[[1, 2]], Together[Total[g[[All, 3]]]]}], groups, Method -> "CoarsestGrained"];
KK = DeleteCases[Association[(#[[1, 1]] -> Table[Together[Sum[dser[x[[2]]][[l]] x[[3]], {x, #}]], {l, 3}]) & /@ GatherBy[Kp, First]], {0, 0, 0}];
If[! FreeQ[KK, s23 | Lam | eps | D], Print["unexpected symbol in KK"]; Abort[]];
Kkeys = SortBy[Keys[KK], {#[[2]] &, ToString[#[[1]]] &}]; cols = Union[Kkeys[[All, 3]]]; mUsed = Union[Kkeys[[All, 1]]];
stamp["KK: ", Length[KK], " coefficients, leaves ", LeafCount[KK], "; colour structures ", cols, "; monomials ", Length[mUsed]];
(* ---- step 2: decomposition of the tables by transcendental functions ---- *)
patt = _LG | _LI | cPi | cE | cL2 | cZ3;
prep[x_] := x /. p : (_PolyGamma | _Zeta) :> FunctionExpand[p] /. {Pi -> cPi, EulerGamma -> cE, Log[n_Integer?Positive] /; IntegerQ[Log[2, n]] :> Log[2, n] cL2, Zeta[3] -> cZ3} /.
   {Log[y_] /; ! NumericQ[y] :> LG[Factor[Together[y]]], PolyLog[n_, y_] :> LI[n, Factor[Together[y]]]};
ratQ[x_] := Complement[Union[Cases[{x}, _Symbol, Infinity]], {Q, s, t, s23, Lam}] === {} && Complement[Union[Cases[{x}, h_[___] :> h, Infinity]], {Plus, Times, Power, List, Rational}] === {};
tdec[x_] := Module[{e = Expand[prep[x], patt], terms, res},
   terms = If[Head[e] === Plus, List @@ e, {e}];
   terms = Map[Function[term, Module[{fs = If[Head[term] === Times, List @@ term, {term}], mono},
        mono = Select[fs, ! FreeQ[#, patt] &];
        If[! AllTrue[mono, MatchQ[#, patt | Power[patt, _Integer?Positive]] &], Print["non-polynomial dependence on the functions: ", InputForm[Short[mono, 3]]]; Abort[]];
        {Times @@ mono, Times @@ Select[fs, FreeQ[#, patt] &]}]], terms];
   res = DeleteCases[Association[(#[[1, 1]] -> Together[Total[#[[All, 2]]]]) & /@ GatherBy[terms, First]], 0];
   If[! ratQ[Values[res]], Print["non-rational coefficient: ", InputForm[Short[Values[res], 3]]]; Abort[]];
   res];
lamSplit[x_] := Module[{e, o}, If[FreeQ[x, Lam], Return[{x, 0}]];
   e = Together[(x + (x /. Lam -> -Lam))/2]; o = Together[(x - (x /. Lam -> -Lam))/(2 Lam)];
   {e, o} = {e, o} /. Power[Lam, n_?EvenQ] :> lam2^(n/2);
   If[! FreeQ[{e, o}, Lam], Print["odd power of Lam left"]; Abort[]];
   Together /@ {e, o}];
(* fixed s23: u[m] = Sum_b rho[m][b] tau_b, as <|{Phi, parity in Lam} -> rational|> *)
uTab[m_, which_] := Module[{d = tdec[Total[KeyValueMap[#2 taub[#1][[which]] &, rho[m]]]]},
   Association[Flatten[KeyValueMap[Function[{phi, c}, With[{eo = lamSplit[c]}, {If[eo[[1]] =!= 0, {phi, 0} -> eo[[1]], Nothing], If[eo[[2]] =!= 0, {phi, 1} -> eo[[2]], Nothing]}]], d]]]];
(* endpoint: tables decomposed coefficient by coefficient *)
src = <|"Vh" -> hbk, "Vs" -> sbk|>;
dtab = Association[Flatten[Table[{X, b, n} -> With[{tr = src[X][b][n]}, {tr[[1]], tr[[2]], tdec /@ tr[[3]]}], {X, {"Vh", "Vs"}}, {b, basis}, {n, -1, 1}]]];
phis = Association[Flatten[Table[{X, n} -> Union[Flatten[Table[Keys /@ dtab[{X, b, n}][[3]], {b, basis}]]], {X, {"Vh", "Vs"}}, {n, -1, 1}]]];
stamp["functions at the endpoint: ", Length /@ phis];
key3of = GroupBy[Kkeys, First -> (#[[2]] &), Union];
doM[m_] := Module[{Et, uP = uTab[m, 1], uF = uTab[m, 2]},
   Et = Association[Flatten[Table[{X, n, phi} -> Module[{tr = addT[KeyValueMap[Function[{b, rs}, With[{d = dtab[{X, b, n}]}, mulT[rs, {d[[1]], d[[2]], (Lookup[#, Key[phi], 0] &) /@ d[[3]]}]]], rhoS[m]]]},
        {tr[[1]], tr[[2]], Together /@ tr[[3]]}], {X, {"Vh", "Vs"}}, {n, -1, 1}, {phi, phis[{X, n}]}]]];
   m -> <|"uP" -> uP, "uF" -> uF, "G" -> Association[Table[k3 -> Association[Flatten[Table[{X, n} -> DeleteCases[Association[Table[phi -> Together[res1T[gserT[k3], Et[{X, n, phi}]]], {phi, phis[{X, n}]}]], 0],
          {X, {"Vh", "Vs"}}, {n, -1, 1}]]], {k3, key3of[m]}]]|>];
DistributeDefinitions[doM, uTab, tdec, lamSplit, prep, ratQ, patt, lam2, taub, rho, rhoS, dtab, phis, key3of, gserT, gfix, EO, toT, mulT, addT, res1T];
mt = Association[ParallelMap[doM, mUsed, Method -> "FinestGrained"]];
fkeys = Union @@ Flatten[Table[{Keys[mt[m]["uP"]], Keys[mt[m]["uF"]]}, {m, mUsed}], 1];
stamp["universal factors done; functions at fixed s23: ", InputForm[fkeys /. {LG -> Log, LI -> PolyLog}]];
(* ---- step 3: one rational function per (piece, function, colour structure) ---- *)
(* the terms of a task are built inside the sub-kernel from KK and the universal factors (distributed once); shipping the
   term lists themselves from the main kernel is prohibitively slow when the universal factors are large (common-denominator channel) *)
termsOf[tk_] := With[{n = tk[[2]], fk = tk[[3]], col = tk[[4]]}, DeleteCases[Switch[tk[[1]],
     "OrdPole", Table[If[kk[[3]] === col, gfix[kk[[2]]] KK[kk][[1]] Lookup[mt[kk[[1]]]["uP"], Key[fk], 0], 0], {kk, Kkeys}],
     "OrdFin", Table[If[kk[[3]] === col, gfix[kk[[2]]] (KK[kk][[1]] Lookup[mt[kk[[1]]]["uF"], Key[fk], 0] + KK[kk][[2]] Lookup[mt[kk[[1]]]["uP"], Key[fk], 0]), 0], {kk, Kkeys}],
     _, Table[If[kk[[3]] === col, Sum[If[-1 <= n - l <= 1, KK[kk][[l + 1]] Lookup[mt[kk[[1]]]["G"][kk[[2]]][{tk[[1]], n - l}], Key[fk[[1]]], 0], 0], {l, 0, 2}], 0], {kk, Kkeys}]], 0]];
tkeys = Join[
   Flatten[Table[{"OrdPole", 0, fk, col}, {fk, fkeys}, {col, cols}], 1],
   Flatten[Table[{"OrdFin", 0, fk, col}, {fk, fkeys}, {col, cols}], 1],
   Flatten[Table[{X, n, {phi, 0}, col}, {X, {"Vh", "Vs"}}, {n, -1, 1}, {phi, Union @@ Table[phis[{X, n - l}], {l, Max[0, n - 1], Min[2, n + 1]}]}, {col, cols}], 3]];
treeTog[l_] := If[Length[l] <= 8, Together[Total[l]], treeTog[(Together[Total[#]] &) /@ Partition[l, UpTo[8]]]];
stamp["tasks ", Length[tkeys], "; leaves of KK ", LeafCount[KK], ", of the universal factors ", LeafCount[mt]];
(* (the coefficient table is called KK because K is a System symbol, which DistributeDefinitions does not send) *)
DistributeDefinitions[termsOf, treeTog, KK, Kkeys, mt, gfix, EO];
If[! AllTrue[ParallelEvaluate[AssociationQ[KK] && AssociationQ[mt] && Length[Kkeys] > 0], TrueQ], Print["tables not present in the sub-kernels"]; Abort[]];
stamp["distributed"];
done = ParallelMap[Function[tk, With[{l = termsOf[tk]}, {tk -> If[l === {}, 0, treeTog[l]], Length[l]}]], tkeys, Method -> "FinestGrained"];
If[! FreeQ[done, _Part | _Missing | KK | mt], Print["unevaluated table entry in a task"]; Abort[]];
stamp["rational functions formed: ", Count[done[[All, 2]], _?Positive], "; terms ", Total[done[[All, 2]]]];
done = done[[All, 1]];
done = Select[done, #[[2]] =!= 0 &];
back = {LG -> Log, LI -> PolyLog, cPi -> Pi, cE -> EulerGamma, cL2 -> Log[2], cZ3 -> Zeta[3]};
piece[nm_, n_] := Association[Cases[done, ({nm, n, fk_, col_} -> v_) :> ({fk[[1]] /. back, fk[[2]], col} -> v)]];
res = <|"OrdPole" -> piece["OrdPole", 0], "OrdFin" -> piece["OrdFin", 0], "Vh" -> Table[piece["Vh", n], {n, -1, 1}], "Vs" -> Table[piece["Vs", n], {n, -1, 1}]|>;
Put[res, out <> name <> ".m"];
stamp["written ", name, ": entries ", Length[done], ", leaves ", LeafCount[res], "; largest ", Max[LeafCount /@ done[[All, 2]]]];
(* ---- check against the unsimplified factorised form at one point ---- *)
val[asc_] := Total[KeyValueMap[#1[[1]] Lam^#1[[2]] #1[[3]] #2 &, asc]];
pt = {Q -> 13/11, s -> 3, t -> -17/7, s23 -> 2/5, SUNN -> 3, chargeRatio -> 3/7, eq -> 7/11, eqp -> 3/5};
rl = MapAt[N[#, 100] &, Join[{Lam -> Sqrt[lam2 /. pt]}, pt], {All, 2}];
ref = evalReal[tables, Get[mydir <> "real_e/" <> name <> ".m"], rl];
mine = <|"OrdPole" -> val[res["OrdPole"]], "OrdFin" -> val[res["OrdFin"]], "Vh" -> val /@ res["Vh"], "Vs" -> val /@ res["Vs"]|> /. rl;
dev[a_, b_] := If[Max[Abs[Flatten[{b}]]] == 0, Max[Abs[Flatten[{a}]]], Max[Abs[Flatten[{a - b}]]]/Max[Abs[Flatten[{b}]]]];
stamp["CHECK ", name, ": relative deviations ", N[Table[k -> dev[mine[k], ref[k]], {k, Keys[ref]}], 3], "; precision ", Precision[mine]];
