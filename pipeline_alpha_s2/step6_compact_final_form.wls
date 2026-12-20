(* n12_compact (2026-12-04): final form of the closed-form hats of one channel.
   Input  hats_new/<ch>_hat.m (n11): each entry is a sum of pieces (real, one loop, counterterms, scheme, measure term).
   Output hats_final/<ch>_hat.m: each entry = Sum over function monomials Phi of  Phi x (R_even + Lam R_odd),
          R rational in Q, s, t, s23, one rational function per monomial.
   Steps for one entry:
     (1) every logarithm is split into logarithms of positive irreducible factors (signs fixed in the physical region
         Q > 0, s > s23 > 0, s23 - Q^2 - s < t < -Q^2 s23/s), so that equivalent logarithms and scheme constants merge;
         the two logarithms odd in Lam are kept as LP1 = Log[(Lam + s + t)/(Lam - s - t)], LP2 = Log[(2Q^2 + s + t + Lam)/(2Q^2 + s + t - Lam)],
         using (Lam + s + t)(Lam - s - t) = 4 Q^2 s23 and (2Q^2 + s + t)^2 - Lam^2 = 4 Q^2 (Q^2 + s - s23 + t);
     (2) decomposition by monomials in the functions, constants (Pi, EulerGamma, Log 2, Zeta 3, I) and couplings / colour / flavour symbols;
     (3) one rational function per monomial, split into the parts even and odd in Lam.
   The imaginary unit must drop out.  Then comparison with the reference hats on the three branches.
   Usage: WolframKernel -script step6_compact_final_form.wls <channel> *)
$HistoryLength = 0;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ch = args[[1]];
base = "/u/scratch/r/rushil/sidis_full/polarized_SIDIS/" <> ch <> "/"; mydir = "/u/scratch/r/rushil/detector_test/nlo2/";
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
hatfile = mydir <> "hats_new/" <> ch <> "_hat.m"; outdir = mydir <> "hats_final/"; tmpdir = outdir <> "tmp_" <> ch <> "/";
If[! DirectoryQ[tmpdir], CreateDirectory[tmpdir, CreateIntermediateDirectories -> True]];
hat = Get[hatfile]; If[! AssociationQ[hat], Print["cannot load ", hatfile]; Abort[]];
dists = {"Delta", "L0", "L1", "Regular"};
entries = Flatten[Table[{h, d, pr}, {h, {"F1", "F2"}}, {d, dists}, {pr, Keys[hat[h][d]]}], 2];
stamp["channel ", ch, ": entries ", Length[entries], ", leaves ", LeafCount[hat]];
lam2 = (s + t)^2 + 4 Q^2 s23; sig = Q^2 + s - s23 + t;
(* physical points on both branches of sign(s + t), for the signs of the factors inside logarithms *)
signPts = {{Q -> 13/11, s -> 3, t -> -17/7, s23 -> 2/5}, {Q -> 3/2, s -> 2, t -> -13/5, s23 -> 1/3}, {Q -> 7/5, s -> 5/2, t -> -11/4, s23 -> 3/7}, {Q -> 6/5, s -> 4, t -> -2, s23 -> 1/2}};
If[! AllTrue[signPts, (s > s23 > 0 && s23 - Q^2 - s < t < -Q^2 s23/s) /. # &], Print["unphysical sign point"]; Abort[]];
signRules = (Join[#, {Lam -> Sqrt[lam2 /. #], mu -> 7/5, mu2 -> 7/5, B -> 1/2, cPi -> Pi}] &) /@ signPts;
sgn[f_] := sgn[f] = Module[{v = Union[(Sign[N[f /. #, 30]] &) /@ signRules]},
    If[Length[v] =!= 1 || ! MemberQ[{1, -1}, First[v]], Print["logarithm factor without a definite sign: ", InputForm[f]]; Abort[]]; First[v]];
logNum[c_] := Total[(#[[2]] If[#[[1]] === 2, cL2, LG[#[[1]]]]) & /@ DeleteCases[FactorInteger[c], {1, _}]];
lamLog[f_] := Which[
   FreeQ[f, Lam], LG[f],
   Expand[f - Lam] === 0, LG[lam2]/2,
   Expand[f - (Lam + s + t)] === 0, (LP1 + 2 cL2 + 2 LG[Q] + LG[s23])/2,
   Expand[f - (Lam - s - t)] === 0, (-LP1 + 2 cL2 + 2 LG[Q] + LG[s23])/2,
   Expand[f - (2 Q^2 + s + t + Lam)] === 0, (LP2 + 2 cL2 + 2 LG[Q] + LG[sig])/2,
   Expand[f - (2 Q^2 + s + t - Lam)] === 0, (-LP2 + 2 cL2 + 2 LG[Q] + LG[sig])/2,
   True, LG[f]];
logSplit[arg_] := logSplit[arg] = Module[{fl = FactorList[Together[arg]], c, sg = 1, tot},
    c = fl[[1, 1]]^fl[[1, 2]]; If[! (IntegerQ[c] || Head[c] === Rational), Print["non-rational constant in a logarithm: ", InputForm[arg]]; Abort[]];
    If[c < 0, sg = -sg; c = -c]; tot = logNum[c];
    (* FactorList returns numeric denominators as separate factors with negative exponent *)
    Do[Module[{f = fe[[1]], e = fe[[2]]}, If[sgn[f] < 0, f = Expand[-f]; If[OddQ[e], sg = -sg]];
      tot += e If[IntegerQ[f] || Head[f] === Rational, logNum[f], lamLog[f]]], {fe, Rest[fl]}];
    tot + If[sg < 0, cI cPi, 0]];
prep[x_] := x /. p : (_PolyGamma | _Zeta) :> FunctionExpand[p] /. Complex[a_, b_] :> a + b cI /. {Pi -> cPi, EulerGamma -> cE, Zeta[3] -> cZ3} /.
   {Log[y_] :> logSplit[y], PolyLog[n_, y_] :> LI[n, Factor[Together[y]]]};
fpatt = _LG | _LI | cE | cL2 | cZ3 | cI | LP1 | LP2 | _otherChargeMoment | alphaS | eq | eqp | eq2 | chargeSum | Nf | SUNN | cPi;
ratQ[x_] := Complement[Union[Cases[{x}, _Symbol, Infinity]], {Q, s, t, s23, Lam}] === {} && Complement[Union[Cases[{x}, h_[___] :> h, Infinity]], {Plus, Times, Power, List, Rational}] === {};
treeTog[l_] := If[Length[l] <= 8, Together[Total[l]], treeTog[(Together[Total[#]] &) /@ Partition[l, UpTo[8]]]];
lamSplit[x_] := Module[{e, o}, If[FreeQ[x, Lam], Return[{x, 0}]];
   e = Together[(x + (x /. Lam -> -Lam))/2]; o = Together[(x - (x /. Lam -> -Lam))/(2 Lam)];
   {e, o} = {e, o} /. Power[Lam, n_?EvenQ] :> lam2^(n/2);
   If[! FreeQ[{e, o}, Lam], Print["odd power of Lam left"]; Abort[]];
   Together /@ {e, o}];
compact[x_] := Module[{e, terms, res, out},
   e = Expand[prep[x], fpatt]; e = Expand[e /. Power[cI, n_Integer] :> (-1)^Quotient[n, 2] cI^Mod[n, 2], fpatt];
   terms = If[Head[e] === Plus, List @@ e, {e}];
   terms = Map[Function[term, Module[{fs = If[Head[term] === Times, List @@ term, {term}], mono},
        mono = Select[fs, ! FreeQ[#, fpatt] &];
        If[! AllTrue[mono, MatchQ[#, fpatt | Power[fpatt, _Integer]] &], Print["non-monomial dependence on the functions: ", InputForm[Short[mono, 3]]]; Abort[]];
        {Times @@ mono, Times @@ Select[fs, FreeQ[#, fpatt] &]}]], terms];
   res = DeleteCases[Association[(#[[1, 1]] -> treeTog[#[[All, 2]]]) & /@ GatherBy[terms, First]], 0];
   If[! ratQ[Values[res]], Print["non-rational coefficient: ", InputForm[Short[Select[Values[res], ! ratQ[#] &], 3]]]; Abort[]];
   out = Association[Flatten[KeyValueMap[Function[{mono, r}, With[{eo = lamSplit[r]}, {If[eo[[1]] =!= 0, {mono, 0} -> eo[[1]], Nothing], If[eo[[2]] =!= 0, {mono, 1} -> eo[[2]], Nothing]}]], res]]];
   If[! FreeQ[Keys[out], cI], Print["imaginary part left: ", InputForm[Select[Keys[out], ! FreeQ[#, cI] &]]]; Abort[]];
   out];
efile[{h_, d_, pr_}] := tmpdir <> h <> "_" <> d <> "_" <> ToString[pr[[1]]] <> "_" <> ToString[pr[[2]]] <> ".m";
doEntry[en_] := Module[{x = hatS[en[[1]]][en[[2]]][en[[3]]], r, t1 = AbsoluteTime[]},
   r = compact[x]; Put[r, efile[en]];
   {en, LeafCount[x], Length[r], LeafCount[r], Round[AbsoluteTime[] - t1]}];
LaunchKernels[With[{c = Environment["SLURM_CPUS_PER_TASK"]}, If[StringQ[c], ToExpression[c], 8]]];
DistributeDefinitions[hatfile, tmpdir, lam2, sig, signRules, sgn, logNum, lamLog, logSplit, prep, fpatt, ratQ, treeTog, lamSplit, compact, efile, doEntry];
ParallelEvaluate[$HistoryLength = 0; hatS = Get[hatfile];];
If[! AllTrue[ParallelEvaluate[AssociationQ[hatS]], TrueQ], Print["hat not loaded in the sub-kernels"]; Abort[]];
info = ParallelMap[doEntry, entries, Method -> "FinestGrained"];
Do[Print[r[[1]], ": leaves ", r[[2]], " -> ", r[[4]], " in ", r[[3]], " monomials  (", r[[5]], " s)"], {r, info}];
final = Association[Table[h -> Association[Table[d -> Association[Table[pr -> Get[efile[{h, d, pr}]], {pr, Keys[hat[h][d]]}]], {d, dists}]], {h, {"F1", "F2"}}]];
monos = Union[Flatten[Table[Keys[final[h][d][pr]][[All, 1]], {h, {"F1", "F2"}}, {d, dists}, {pr, Keys[hat[h][d]]}]]];
funcs = Union[Cases[monos, _LG | _LI | cE | cL2 | cZ3 | cPi | LP1 | LP2, Infinity]];
back = {LG -> Log, LI -> PolyLog, cPi -> Pi, cE -> EulerGamma, cL2 -> Log[2], cZ3 -> Zeta[3], LP1 -> Log[(Lam + s + t)/(Lam - s - t)], LP2 -> Log[(2 Q^2 + s + t + Lam)/(2 Q^2 + s + t - Lam)]};
stamp["functions and constants (", Length[funcs], "): ", InputForm[funcs /. {LG -> Log, LI -> PolyLog}]];
stamp["distinct monomials ", Length[monos], "; total leaves ", LeafCount[hat], " -> ", LeafCount[final]];
Put[<|"Channel" -> ch, "Form" -> "entry = Sum over keys {monomial, p} of monomial Lam^p value; LG = Log, LI = PolyLog, cPi = Pi, cE = EulerGamma, cL2 = Log[2], cZ3 = Zeta[3]",
   "Lam" -> Sqrt[lam2], "LP1" -> Log[(Lam + s + t)/(Lam - s - t)], "LP2" -> Log[(2 Q^2 + s + t + Lam)/(2 Q^2 + s + t - Lam)],
   "SpinPairs" -> hat["SpinPairs"], "F1" -> final["F1"], "F2" -> final["F2"]|>, outdir <> ch <> "_hat.m"];
(* ---- comparison with the reference hats: the two branches and the limit t -> -s ---- *)
val[asc_] := Total[KeyValueMap[(#1[[1]] /. back) Lam^#1[[2]] #2 &, asc]];
ref = <|"F1" -> Get[base <> "s15_result/s15_F1_hat.wl"], "F2" -> Get[base <> "s15_result/s15_F2_hat.wl"]|>;
gen = {SUNN -> 3, Nf -> 5, mu2 -> 7/5, mu -> 7/5, B -> 1/2, eq -> 7/11, eqp -> 3/5, eq2 -> (7/11)^2, chargeSum -> (7/11)^2, alphaS -> 3/10, otherChargeMoment[1] -> 1/7, otherChargeMoment[2] -> 5/11};
dev[a_, b_] := If[Abs[b] == 0, Abs[a], Abs[a - b]/Abs[b]];
pts = {{{Q -> 13/11, s -> 3, t -> -17/7, s23 -> 2/5}, 1, 4/7, 100}, {{Q -> 3/2, s -> 2, t -> -13/5, s23 -> 1/3}, -1, 3/5, 100}, {{Q -> 13/11, s -> 3, t -> -3 + 10^-40, s23 -> 2/5}, 0, 0, 400}};
worst = Association[Table[sg -> Association[Table[d -> 0, {d, dists}]], {sg, {1, -1, 0}}]];
Do[Module[{pt = Join[pp[[1]], gen], sg = pp[[2]], kin, rl, mine, refd},
   kin = Join[If[sg === 0, pt /. (t -> _) -> (t -> -3), pt], {omega -> pp[[3]]}];
   rl = MapAt[N[#, pp[[4]]] &, Join[{Lam -> Sqrt[lam2 /. pt]}, pt], {All, 2}];
   Do[mine = val[final[en[[1]]][en[[2]]][en[[3]]]] /. rl; refd = N[ref[en[[1]]]["NLO"][sg][en[[2]]][[en[[3, 1]], en[[3, 2]]]] /. kin, 30];
    If[! NumericQ[mine] || ! NumericQ[refd], Print["non-numeric value: ", Union[Cases[{mine, refd}, _Symbol?(! NumericQ[#] &), Infinity]]]; Abort[]];
    If[Abs[Im[mine]] > 10^-30, Print["imaginary part ", en]; Abort[]];
    worst[sg][en[[2]]] = Max[worst[sg][en[[2]]], dev[Re[mine], refd]];
    If[dev[Re[mine], refd] > 10^-20, Print[en, " branch ", sg, ": mine ", N[Re[mine], 15], "  ref ", N[refd, 15]]], {en, entries}]], {pp, pts}];
stamp["RESULT ", ch, " (final form): max relative deviations per branch ", N[worst, 3]];
