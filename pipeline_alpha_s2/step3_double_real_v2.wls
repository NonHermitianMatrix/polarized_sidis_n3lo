(* n08_real (2026-12-04): SYMBOLIC double-real part of one sector, projected on the F1/F2 photon weights (components LL, XX, YY):
   for each target {hat, j} (diagonal spin entry j = U, X, Y, H):
     OrdPole, OrdFin : Ordinary = OrdPole/eps + OrdFin at fixed s23                              (lib_ang)
     Vh[n], Vs[n], n = -1, 0, 1 : coefficients of s23^(-1-eps), s23^(-1-2 eps) without the factor pE (lib_end)
   then a numerical comparison with the S12 record at two points.
   Usage: WolframKernel -script n08_real.wls <channel> <sector> *)
$HistoryLength = 0;
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"]; $FeynCalcStartupMessages = False; Get["FeynCalc`"];
Get["/u/scratch/r/rushil/detector_test/nlo2/library_angular_integrals.wl"]; Get["/u/scratch/r/rushil/detector_test/nlo2/library_endpoint_s23_to_0.wl"]; Get["/u/scratch/r/rushil/detector_test/nlo2/library_real_emission_evaluation.wl"];
{ch, sec} = Take[$CommandLine, -2];
base = "/u/scratch/r/rushil/sidis_full/polarized_SIDIS/" <> ch <> "/";
dec = "/u/scratch/r/rushil/detector_test/nlo2/dec/" <> ch <> "_" <> sec <> "/";
out = "/u/scratch/r/rushil/detector_test/nlo2/real_e/"; If[! DirectoryQ[out], CreateDirectory[out]];
s05 = Get[base <> "s05_result/s05_result.wl"]; trs = s05["TransverseSubstitution"]; Clear[s05];
kT2 = Together[(transverseK /. trs)^2];                                                 (* transverseK^2 *)
Print["transverseK^2 = ", InputForm[kT2]];
W = {{0, 1/2, 1/2}, {2 Q^2/(Q^2 + s), Q^2/(Q^2 + s), Q^2/(Q^2 + s)}};                   (* F1, F2 weights of LL, XX, YY *)
(* spin entries are pairs {outgoing j, incoming i}; diagonal for quark channels, also {2,1} / {1,2} for an observed / incoming gluon *)
file[a_, {j_, i_}] := dec <> "e_" <> ToString[a] <> "_" <> ToString[j] <> "_" <> ToString[i] <> ".m";
pairs = Select[Tuples[Range[4], 2], Function[pr, AnyTrue[Range[3], FileExistsQ[file[#, pr]] &]]];
tag[{j_, i_}] := If[j == i, ToString[j], ToString[j] <> "_" <> ToString[i]];
targets = Flatten[Table[{hat, pr}, {hat, 2}, {pr, pairs}], 1];
Print["spin pairs with an integrand: ", pairs];
(* second-level decomposition: every coefficient c_m = Sum (function of Q, s, t) x monomial in the remaining symbols, so that the
   expansions in eps and in s23 are done once per monomial and never on a large expression *)
dec2 = "/u/scratch/r/rushil/detector_test/nlo2/dec2/" <> ch <> "_" <> sec <> "/"; If[! DirectoryQ[dec2], CreateDirectory[dec2, CreateIntermediateDirectories -> True]];
file2[a_, {j_, i_}] := dec2 <> "e_" <> ToString[a] <> "_" <> ToString[j] <> "_" <> ToString[i] <> ".m";
(* ieo: inverse of EO = Q^4 + Q^2 s - 2 Q^2 s23 + Q^2 t - s t, the denominator of the outgoing-gluon linear polarisation vector *)
EO = Q^4 + Q^2 s - 2 Q^2 s23 + Q^2 t - s t;
v2 = {s23, is23, isig, idel, D, id3, id1, transverseK, itk, SUNN, isun, chargeRatio, eq, eqp, ieo, idp};
neg = _Integer?Negative;
rep2 = {Power[s23, n : neg] :> is23^(-n), Power[transverseK, n : neg] :> itk^(-n), Power[SUNN, n : neg] :> isun^(-n),
   Power[-3 + D, n : neg] :> id3^(-n), Power[-1 + D, n : neg] :> id1^(-n), Power[1 + D, n : neg] :> idp^(-n),
   Power[Q^2 + s - s23 + t, n : neg] :> isig^(-n), Power[-Q^2 - s + s23 - t, n : neg] :> (-1)^n isig^(-n),
   Power[Q^2 s23 + s t, n : neg] :> idel^(-n), Power[-Q^2 s23 - s t, n : neg] :> (-1)^n idel^(-n),
   Power[Q^4 + Q^2 s - 2 Q^2 s23 + Q^2 t - s t, n : neg] :> ieo^(-n), Power[-Q^4 - Q^2 s + 2 Q^2 s23 - Q^2 t + s t, n : neg] :> (-1)^n ieo^(-n)};
varQ2[f_] := MatchQ[f, (v_Symbol /; MemberQ[v2, v]) | Power[v_Symbol /; MemberQ[v2, v], _Integer?Positive]];
decTwo[c_] := Module[{e = c /. rep2, col, terms, bad},
   bad = Union[Cases[{e}, Power[b_, neg] /; ! FreeQ[b, s23 | D | transverseK | SUNN | chargeRatio | eq | eqp] :> b, Infinity]];
   If[bad =!= {}, Print["unmatched denominators ", InputForm[bad]]; Abort[]];
   col = Expand[e, Alternatives @@ v2];
   terms = If[Head[col] === Plus, List @@ col, {col}];
   terms = Map[Function[term, Module[{fs = If[Head[term] === Times, List @@ term, {term}], mono},
        mono = Select[fs, ! FreeQ[#, Alternatives @@ v2] &];
        If[! AllTrue[mono, varQ2], Print["nonmonomial factor ", InputForm[Short[mono, 3]]]; Abort[]];
        {Exponent[Times @@ mono, v2], Times @@ Select[fs, FreeQ[#, Alternatives @@ v2] &]}]], terms];
   Association[(#[[1, 1]] -> Total[#[[All, 2]]]) & /@ GatherBy[terms, First]]];
back2 = {is23 -> 1/s23, isig -> 1/(Q^2 + s - s23 + t), idel -> 1/(Q^2 s23 + s t), id3 -> 1/(D - 3), id1 -> 1/(D - 1), itk -> 1/transverseK, isun -> 1/SUNN, ieo -> 1/EO, idp -> 1/(D + 1)};
chk = {Q -> 13/11, s -> 7/3, t -> -5/3, s23 -> 2/7, D -> 37/9, SUNN -> 3, chargeRatio -> 3/7, transverseK -> 5/19, eq -> 7/11, eqp -> 3/5};
makeTwo[{a_, j_}] := If[FileExistsQ[file[a, j]] && ! FileExistsQ[file2[a, j]], Module[{rules = Get[file[a, j]], two, m1},
    two = Map[decTwo, rules]; m1 = First[Keys[rules]];
    If[((Total[KeyValueMap[#2 Times @@ (v2^#1) &, two[m1]]] /. back2 /. chk) - (rules[m1] /. chk)) =!= 0, Print["second-level decomposition differs at the check point ", {a, j}]; Abort[]];
    Put[two, file2[a, j] <> ".tmp"]; RenameFile[file2[a, j] <> ".tmp", file2[a, j]]; {a, j, Total[Length /@ Values[two]]}], {a, j, "present"}];
loadT[{hat_, j_}] := Merge[Table[If[FileExistsQ[file2[a, j]] && W[[hat, a]] =!= 0, Map[Function[asc, (W[[hat, a]] # &) /@ asc], Get[file2[a, j]]], <||>], {a, 3}], Merge[#, Total] &];
(* a 14-exponent key -> {{k, es, ed}: s23^k sigma^es Delta'^ed, {a, b3, b1}: D^a (D-3)^-b3 (D-1)^-b1, colour/charge monomial with the constant of transverseK^n} *)
red14[ex_] := Module[{k = ex[[1]] - ex[[2]], n = ex[[8]] - ex[[9]]}, If[OddQ[n], Print["odd power of transverseK"]; Abort[]];
   {If[Length[ex] >= 15 && ex[[15]] != 0, {k, n/2 - ex[[3]], n/2 - ex[[4]], -ex[[15]]}, {k, n/2 - ex[[3]], n/2 - ex[[4]]}], If[Length[ex] >= 16 && ex[[16]] != 0, {ex[[5]], ex[[6]], ex[[7]], ex[[16]]}, {ex[[5]], ex[[6]], ex[[7]]}],
    (-1)^(n/2) (Q^2 + s)^(-n) SUNN^(ex[[10]] - ex[[11]]) chargeRatio^ex[[12]] eq^ex[[13]] eqp^ex[[14]]}];
gfix[{k_, es_, ed_}] := s23^k (Q^2 + s - s23 + t)^es (Q^2 s23 + s t)^ed;
gfix[{k_, es_, ed_, ee_}] := s23^k (Q^2 + s - s23 + t)^es (Q^2 s23 + s t)^ed EO^ee;
gser[key_] := gser[key] = Series[gfix[key], {s23, 0, 2}] + O[s23]^3;
(* bp: power of 1/(D + 1), from the rank-4 transverse angular average of two linearly polarised gluons *)
dser[{a_, b3_, b1_, bp_ : 0}] := dser[{a, b3, b1, bp}] = With[{sr = Series[(4 - 2 eps)^a (1 - 2 eps)^-b3 (3 - 2 eps)^-b1 (5 - 2 eps)^-bp, {eps, 0, 2}] + O[eps]^3}, Table[SeriesCoefficient[sr, l], {l, 0, 2}]];
monos = If[FileExistsQ[dec <> "monomials.m"], Get[dec <> "monomials.m"],
   Union @@ (Get /@ FileNames["monomials_*.m", dec])];
reds = AssociationMap[monoRed, monos];
jmin = Min[Cases[Values[reds], ms[_, p_, _, _] :> -p, Infinity], 0];
jmax = Max[Cases[Values[reds], ms[_, p_, _, _] :> -p, Infinity], 2]; kmax = Max[Cases[Values[reds], ms[_, _, _, k_] :> k, Infinity], 2];
Print["single-massive index range: U power ", {jmin, jmax}, ", massive power up to ", kmax];
buildIBP[jmin, jmax, kmax];
LaunchKernels[4];
With[{jm = jmin, jx = jmax, kx = kmax}, ParallelEvaluate[$HistoryLength = 0; PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"]; $FeynCalcStartupMessages = False; Get["FeynCalc`"];
   Get["/u/scratch/r/rushil/detector_test/nlo2/library_angular_integrals.wl"]; Get["/u/scratch/r/rushil/detector_test/nlo2/library_endpoint_s23_to_0.wl"]; Get["/u/scratch/r/rushil/detector_test/nlo2/library_real_emission_evaluation.wl"]; buildIBP[jm, jx, kx];]];
If[Factor[kT2 + (Q^2 + s - s23 + t) (Q^2 s23 + s t)/(Q^2 + s)^2] =!= 0, Print["unexpected transverse momentum"]; Abort[]];
DistributeDefinitions[file, file2, dec, dec2, v2, EO, neg, rep2, varQ2, decTwo, back2, chk, makeTwo];
Print["second-level decomposition {a, j, terms}: ", ParallelMap[makeTwo, Flatten[Table[{a, pr}, {a, 3}, {pr, pairs}], 1], Method -> "FinestGrained"]];
If[! AllTrue[Flatten[Table[{a, pr}, {a, 3}, {pr, pairs}], 1], ! FileExistsQ[file @@ #] || FileExistsQ[file2 @@ #] &], Print["second-level decomposition incomplete"]; Abort[]];
basis = Union[Cases[Values[reds], _vn | _ms, Infinity]];
(* valuations at s23 = 0 (generic numbers for the other symbols) -> depth of the hard expansion needed per basis element *)
num = {Q -> 13/11, s -> 3, t -> -17/7};
valu[x_] := Module[{y = Together[x /. num]}, If[y === 0, Infinity, Exponent[Numerator[y], s23, Min] - Exponent[Denominator[y], s23, Min]]];
lowc = Merge[Map[Function[asc, Min[(#[[1]] - #[[2]]) & /@ Keys[asc]]], loadT /@ targets, {2}], Min];
need = AssociationMap[Function[b, Max[0, Max[Table[If[KeyExistsQ[lowc, m] && ! FreeQ[reds[m], b], -1 - lowc[m] - valu[Coefficient[reds[m], b]], -Infinity], {m, monos}]]]], basis];
Print["sector ", sec, ": monomials ", Length[monos], ", basis ", Length[basis], "; lowest s23 power of the coefficients ", Min[lowc], "; hard depth needed ", Tally[Values[need]]];
If[Max[Values[need]] > ordB, Print["expansion depth beyond the library truncation"]; Abort[]];
(* universal tables per basis angular integral b: fixed s23 {pole, finite}; endpoint hard / soft series in s23 for eps^-1,0,1.
   Series are kept as triples {nmin, nmax, coefficients} (terms s23^nmin ..., known below s23^nmax); only sums and the s23^-1 coefficient
   of products are ever formed, so no arithmetic is done on large series. *)
t0 = AbsoluteTime[];
taub = Association[ParallelMap[Function[b, b -> Module[{sr = Series[prefE (b /. {vn[a_, p_, bb_, q_] :> vnOrd[a, p, bb, q], ms[u_, p_, c_, k_] :> msOrd[u, p, c, k]}), {eps, 0, 0}] + O[eps]},
       If[sr[[4]] < -1, Print["double pole at fixed s23 in ", b]; Abort[]]; {SeriesCoefficient[sr, -1], SeriesCoefficient[sr, 0]}]], basis, Method -> "FinestGrained"]];
Print["fixed-s23 table in ", Round[AbsoluteTime[] - t0], " s; leaves ", Total[LeafCount /@ Values[taub]]];
toT[x_] := Which[Head[x] === SeriesData, If[x[[6]] =!= 1, Print["fractional series"]; Abort[]]; {x[[4]], x[[5]], x[[3]]}, True, Print["not a series: ", Short[x]]; Abort[]];
I01hS = Normal[Series[I01hExp, {eps, 0, 1}]];
split[sd_] := Module[{cf = (Normal[Series[# /. I01h -> I01hS, {eps, 0, 1}]] &) /@ sd[[3]]},
   If[sd[[6]] =!= 1, Print["fractional series"]; Abort[]];
   Association[Table[k -> {sd[[4]], sd[[5]], (Coefficient[#, eps, k] &) /@ cf}, {k, -1, 1}]]];
DistributeDefinitions[need, split, I01hS];
hbk = Association[ParallelMap[Function[b, b -> split[Series[b /. {vn[a_, p_, bb_, q_] :> hardVN[a, p, bb, q], ms[u_, p_, c_, k_] :> hardMs[u, p, c, k, {}, need[b]]}, {s23, 0, need[b]}] + O[s23]^(need[b] + 1)]], basis, Method -> "FinestGrained"]];
sbk = Association[ParallelMap[Function[b, b -> split[Series[b /. {vn[a_, p_, bb_, q_] :> softVN[a, p, bb, q], _ms -> 0}, {s23, 0, 2}] + O[s23]^3]], basis, Method -> "FinestGrained"]];
Print["endpoint tables at ", Round[AbsoluteTime[] - t0], " s; leaves hard ", Total[LeafCount /@ Values[hbk]], " soft ", Total[LeafCount /@ Values[sbk]]];
(* reduction coefficients rho[m][b] (small rational functions) and their series *)
rho = Map[Function[r, Association[(# -> Coefficient[r, #]) & /@ Select[basis, ! FreeQ[r, #] &]]], reds];
(* series of rho only to the depth that can reach the coefficient of s23^-1: order -1 - (lowest power of c_m) - (lowest power of the table) *)
tmin = AssociationMap[Function[b, Min[Join[(hbk[b][#][[1]] &) /@ {-1, 0, 1}, (sbk[b][#][[1]] &) /@ {-1, 0, 1}]]], basis];
DistributeDefinitions[rho, tmin, lowc, toT];
rhoS = Association[ParallelMap[Function[m, m -> Association[KeyValueMap[Function[{b, r}, With[{d = Max[0, If[KeyExistsQ[lowc, m], -1 - lowc[m] - tmin[b], 0]]},
        b -> toT[Series[r, {s23, 0, d}] + O[s23]^(d + 1)]]], rho[m]]]], monos, Method -> "FinestGrained"]];
Print["reduction series at ", Round[AbsoluteTime[] - t0], " s"];
gserT[key_] := gserT[key] = toT[gser[key]];
If[! FreeQ[{taub, hbk, sbk}, _Missing], Print["table entry outside the library range"]; Abort[]];
tables = <|"basis" -> basis, "taub" -> taub, "hbk" -> hbk, "sbk" -> sbk, "rho" -> rho, "rhoS" -> rhoS|>;
Put[tables, out <> ch <> "_" <> sec <> "_tables.m"];
doTarget[tg_] := Module[{rules = loadT[tg], ck, cs, res, t1 = AbsoluteTime[]},
   If[Length[rules] == 0, Return[tg -> None]];
   (* per angular monomial: coefficients of eps^0,1,2 at fixed s23 (ck) and their Laurent series at s23 = 0 (cs), term by term *)
   ck = Map[Function[asc, Total[KeyValueMap[Function[{ex, cf}, With[{r = red14[ex]}, cf r[[3]] gfix[r[[1]]] dser[r[[2]]]]], asc]]], rules];
   cs = Map[Function[asc, Table[addT[KeyValueMap[Function[{ex, cf}, With[{r = red14[ex], g = gserT[red14[ex][[1]]]}, {g[[1]], g[[2]], cf r[[3]] dser[r[[2]]][[l]] g[[3]]}]], asc]], {l, 3}]], rules];
   res = <|"ck" -> ck, "cs" -> cs|>;
   Put[res, out <> ch <> "_" <> sec <> "_F" <> ToString[tg[[1]]] <> "_" <> tag[tg[[2]]] <> ".m"];
   Print["target ", tg, " done in ", Round[AbsoluteTime[] - t1], " s; leaves ", LeafCount /@ Values[res]];
   tg -> res];
DistributeDefinitions[doTarget, loadT, tag, file2, dec2, W, red14, gfix, EO, gser, gserT, dser, toT, out, ch, sec];
results = Association[ParallelMap[doTarget, targets, Method -> "FinestGrained"]];
Print["all targets at ", Round[AbsoluteTime[] - t0], " s"];
(* numerical comparison with S12, projected with the same weights *)
s12 = Get[base <> "s12_result/s12_result.wl"];
comps = Select[s12["Components"], #["Sector"] === sec && #["Kind"] === "ExtendedResponse" &]; Clear[s12];
refc[a_, {j_, i_}] := SelectFirst[comps, #["Index"] === {a, j, i} &];
pts = {{{Q -> 13/11, s -> 3, t -> -17/7, s23 -> 2/5, SUNN -> 3, chargeRatio -> 3/7, eq -> 7/11, eqp -> 3/5}, 1, 4/7}, {{Q -> 3/2, s -> 2, t -> -13/5, s23 -> 1/3, SUNN -> 3, chargeRatio -> 3/7, eq -> 7/11, eqp -> 3/5}, -1, 3/5}};
Bv = 1/2; lau[x_, lo_] := Table[Coefficient[x, eps, n], {n, lo, 0}];
dev[a_, b_] := If[Max[Abs[b]] == 0, Max[Abs[a]], Max[Abs[a - b]]/Max[Abs[b]]];
worst = 0;
Do[If[results[tg] =!= None, Do[Module[{pt = pp[[1]], sg = pp[[2]], om = pp[[3]], r = results[tg], lamv, pe, Vh, Vs, mine, ref, d},
     lamv = Sqrt[(s + t)^2 + 4 Q^2 s23] /. pt;
     r = evalReal[tables, r, MapAt[N[#, 100] &, Join[{Lam -> lamv}, pt], {All, 2}]];
     pe = Normal[Series[pE, {eps, 0, 2}]];
     Vh = Normal[Series[pe Sum[eps^n (r["Vh"][[n + 2]] /. pt), {n, -1, 1}], {eps, 0, 1}]];
     Vs = Normal[Series[pe Sum[eps^n (r["Vs"][[n + 2]] /. pt), {n, -1, 1}], {eps, 0, 1}]];
     mine = {{r["OrdPole"], r["OrdFin"]},
       lau[Expand[Normal[Series[-Vh Bv^-eps/eps - Vs Bv^(-2 eps)/(2 eps), {eps, 0, 0}]]], -2],
       lau[Expand[Normal[Series[Vh Bv^-eps + Vs Bv^(-2 eps), {eps, 0, 0}]]], -1],
       lau[Expand[Normal[Series[-eps (Vh Bv^-eps + 2 Vs Bv^(-2 eps)), {eps, 0, 0}]]], 0]};
     ref = Sum[If[W[[tg[[1]], a]] === 0 || MissingQ[refc[a, tg[[2]]]], 0, (W[[tg[[1]], a]] /. pt) With[{c = refc[a, tg[[2]]]},
          {lau[Expand[Normal[Series[c["Ordinary"] /. trs /. pt, {eps, 0, 0}]]], -1], lau[Expand[c["Branches"][sg]["Delta"] /. trs /. pt /. {omega -> om, B -> Bv}], -2],
           lau[Expand[c["Branches"][sg]["L0"] /. trs /. pt /. {omega -> om, B -> Bv}], -1], lau[Expand[c["Branches"][sg]["L1"] /. trs /. pt /. {omega -> om, B -> Bv}], 0]}]], {a, 3}];
     d = MapThread[dev, {N[mine, 30], N[ref, 30]}]; worst = Max[worst, Max[d]];
     Print["target ", tg, " branch ", sg, "  deviations {Ordinary, Delta, L0, L1} ", N[d, 3]]], {pp, pts}]], {tg, targets}];
Print["SECTOR ", sec, ": max relative deviation ", N[worst, 3]];
