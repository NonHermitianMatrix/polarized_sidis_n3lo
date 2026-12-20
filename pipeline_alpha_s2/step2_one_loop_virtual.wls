(* n07_virtual (2026-12-04): the one-loop virtual with SYMBOLIC kinematics, no IBP and no masters (Step 6 of the disk-residue section,
   d10_virtual made symbolic).  Each S07 integrand is decomposed into loop monomials l^2a (l.p)^b (l.q)^c (l.k1)^d over a subset of
   its propagators; each monomial is reduced once by Gram projection + transverse averaging to scalar bubbles / triangles / one-mass boxes;
   the scalar integrals are closed forms on the physical branch s > 0, t < 0, u = -(Q^2+s+t) < 0, q^2 = -Q^2 < 0.
   Output: pre[key] (before adding the Hermitian conjugate, S13 convention incl. mu), Laurent series to eps^0.
   Usage: WolframKernel -script n07_virtual.wls <channel> *)
$HistoryLength = 0;
ch = Last[$CommandLine]; base = "/u/scratch/r/rushil/sidis_full/polarized_SIDIS/" <> ch <> "/";
s07 = Get[base <> "s07_result/s07_result.wl"]; s13 = Get[base <> "s13_result/s13_result.wl"]; trs = s07["TransverseSubstitution"];
Gext = {{0, (Q^2 + s)/2, (Q^2 + s + t)/2}, {(Q^2 + s)/2, -Q^2, (-Q^2 - t)/2}, {(Q^2 + s + t)/2, (-Q^2 - t)/2, 0}};      (* p, q, k1 *)
dot[u_, w_] := u.Gext.w; bas = IdentityMatrix[3]; lin = {loopP, loopQ, loopK};
pc[r_] := loopSquare + 2 r.lin + dot[r, r];
offset[PropagatorDenominator[Momentum[x_, ___], 0]] := Module[{r = Expand[x - ell /. k2 -> p + q - k1]}, Coefficient[r, #] & /@ {p, q, k1}];
loopQ$ = loopSquare | loopP | loopQ | loopK;
zeroQ[x_] := Together[x] === 0;
red[num_, offs_] := red[num, offs] = Module[{n = Length[offs], r0, e, m, G, Gi, cv, vp, lp, nn, Lperp, poly, rules, res = 0},
    If[FreeQ[num, loopQ$], Return[num scal[offs]]];
    If[n <= 1 || AllTrue[Subsets[offs, {2}], zeroQ[dot[#[[1]] - #[[2]], #[[1]] - #[[2]]]] &], Return[0]];
    r0 = First[offs]; e = (# - r0) & /@ Rest[offs]; m = n - 1;
    G = Table[dot[e[[a]], e[[b]]], {a, m}, {b, m}]; If[zeroQ[Det[G]], Print["singular Gram ", offs]; Abort[]]; Gi = Together[Inverse[G]];
    cv = Table[Gi.Table[dot[e[[a]], bas[[j]]], {a, m}], {j, 3}];
    vp = Table[bas[[j]] - cv[[j]].e, {j, 3}];
    lp = Table[cv[[j]].Array[X, m] + Y[j], {j, 3}];
    nn = Expand[num /. {loopSquare -> L2 - 2 r0.lp + dot[r0, r0], loopP -> lp[[1]] - dot[r0, bas[[1]]], loopQ -> lp[[2]] - dot[r0, bas[[2]]], loopK -> lp[[3]] - dot[r0, bas[[3]]]}];
    Lperp = L2 - Array[X, m].Gi.Array[X, m];
    nn = Total[Module[{ex = #[[1]], c = #[[2]], idx, d}, idx = Flatten[Table[ConstantArray[j, ex[[j]]], {j, 3}]]; d = Length[idx];
         Which[OddQ[d], 0, d == 0, c, d == 2, c dot[vp[[idx[[1]]]], vp[[idx[[2]]]]] Lperp/(D - m),
          d == 4, c Lperp^2/((D - m) (D - m + 2)) Total[dot[vp[[#[[1]]]], vp[[#[[2]]]]] dot[vp[[#[[3]]]], vp[[#[[4]]]]] & /@ (idx[[#]] & /@ {{1, 2, 3, 4}, {1, 3, 2, 4}, {1, 4, 2, 3}})],
          True, Print["rank ", d]; Abort[]]] & /@ CoefficientRules[nn, {Y[1], Y[2], Y[3]}]];
    poly = Expand[nn /. {L2 -> PP[1], X[a_] :> (PP[a + 1] - PP[1] - G[[a, a]])/2}];
    rules = CoefficientRules[poly, Array[PP, n]];
    Do[Module[{k = rl[[1]], c = rl[[2]], keep, left},
      keep = Select[Range[n], k[[#]] == 0 &];
      If[Length[keep] == n, res += c scal[offs],
       left = Expand[Product[If[k[[i]] >= 2, pc[offs[[i]]]^(k[[i]] - 1), 1], {i, n}]];
       res += c red[left, offs[[keep]]]]], {rl, rules}];
    Collect[res, _scal, Together]];
(* integrand -> {loop exponents, propagator subset} -> coefficient *)
decomp[e_, offs_] := Module[{pcs = pc /@ offs, n = Length[offs], bases, rl, x, terms, vars},
   If[e === 0, Return[<||>]];
   bases = Union[Cases[{e}, Power[b_, nn_Integer?Negative] /; ! FreeQ[b, loopQ$] :> b, Infinity]];
   rl = Function[b, Module[{i = SelectFirst[Range[n], FreeQ[Together[b/pcs[[#]]], loopQ$] &], r},
        If[MissingQ[i], Print["unmatched loop denominator ", b]; Abort[]]; r = Together[b/pcs[[i]]];
        With[{bb = b, rr = r, ii = i}, Power[bb, nn_Integer?Negative] :> rr^nn ip[ii]^(-nn)]]] /@ bases;
   x = Expand[e /. rl, loopQ$ | _ip];
   If[! FreeQ[x, Power[b_, nn_Integer?Negative] /; ! FreeQ[b, loopQ$]], Print["loop denominator left"]; Abort[]];
   terms = If[Head[x] === Plus, List @@ x, {x}];
   vars = {loopSquare, loopP, loopQ, loopK};
   terms = Map[Function[tm, Module[{fs = If[Head[tm] === Times, List @@ tm, {tm}], mono},
        mono = Times @@ Select[fs, ! FreeQ[#, loopQ$ | _ip] &];
        If[! PolynomialQ[mono, Join[vars, Array[ip, n]]], Print["non-monomial loop factor ", mono]; Abort[]];
        {{Exponent[mono, vars], Exponent[mono, Array[ip, n]]}, Times @@ Select[fs, FreeQ[#, loopQ$ | _ip] &]}]], terms];
   Association[(#[[1, 1]] -> Total[#[[All, 2]]]) & /@ GatherBy[terms, First]]];
keys = Select[Keys[s13["Components"]], #[[1]] === "ExtendedResponse" && Length[#[[2]]] == 3 &][[All, 2]];
diag[dd_] := Module[{offs = offset /@ dd["LoopPropagators"]},
   Table[Module[{dc = decomp[dd["ExtendedResponse"][[Sequence @@ k]], offs]},
      Total[KeyValueMap[Function[{ky, co}, If[Max[ky[[2]]] > 1, Print["squared propagator"]; Abort[]];
          co red[Times @@ ({loopSquare, loopP, loopQ, loopK}^ky[[1]]), offs[[Flatten[Position[ky[[2]], 1]]]]]], dc]]], {k, keys}]];
LaunchKernels[8];
DistributeDefinitions[trs, Gext, dot, bas, lin, pc, offset, loopQ$, zeroQ, red, decomp, keys, diag];
t0 = AbsoluteTime[];
perdiag = ParallelMap[diag, s07["Diagrams"], Method -> "FinestGrained"];
Print["reduction done in ", Round[AbsoluteTime[] - t0], " s; distinct scalar integrals ", Length[Union[Cases[perdiag, _scal, Infinity]]]];
(* closed-form scalar integrals, int d^Dl/(i pi^(D/2)) prod 1/((l + r_i)^2 + i0) *)
cls[P_] := Which[zeroQ[P], 0, zeroQ[P - s], "s", zeroQ[P - t], "t", zeroQ[P + Q^2 + s + t], "u", zeroQ[P + Q^2], "m", True, Print["unknown invariant ", P]; Abort[]];
val = <|"s" -> s, "t" -> t, "u" -> -(Q^2 + s + t), "m" -> -Q^2|>;
Lg = <|"s" -> Log[s] - I Pi, "t" -> Log[-t], "u" -> Log[Q^2 + s + t], "m" -> Log[Q^2]|>; pw[x_] := Exp[-eps Lg[x]];
rG = Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps];
(* Li2(1 - m^2/x) at m^2 = -Q^2: real for x = t, u; for x = s the argument (s+Q^2)/s > 1 sits at x + i0 -> Re Li2 - i pi ln *)
Li2c = <|"s" -> Pi^2/3 - Log[(s + Q^2)/s]^2/2 - PolyLog[2, s/(s + Q^2)] - I Pi Log[(s + Q^2)/s], "t" -> PolyLog[2, (t + Q^2)/t], "u" -> PolyLog[2, (s + t)/(Q^2 + s + t)]|>;
scalVal[offs_] := Module[{n = Length[offs], Pm, nz},
   Pm[i_, j_] := cls[dot[offs[[i]] - offs[[j]], offs[[i]] - offs[[j]]]];
   Switch[n,
    2, If[Pm[1, 2] === 0, 0, Gamma[eps] Gamma[1 - eps]^2/Gamma[2 - 2 eps] pw[Pm[1, 2]]],
    3, nz = Select[{Pm[1, 2], Pm[1, 3], Pm[2, 3]}, # =!= 0 &];
    Switch[Length[nz], 0, 0,
     1, -Gamma[1 + eps] Gamma[1 - eps] Gamma[-eps]/Gamma[1 - 2 eps] pw[nz[[1]]]/(-eps (-val[nz[[1]]])),
     2, -Gamma[1 + eps] Gamma[1 - eps] Gamma[-eps]/Gamma[1 - 2 eps] (pw[nz[[1]]] - pw[nz[[2]]])/(-eps ((-val[nz[[1]]]) - (-val[nz[[2]]]))),
     _, Print["three-mass triangle ", offs]; Abort[]],
    4, Module[{prs = Subsets[Range[4], {2}], nzp, dg, sv, tv, mv},
     nzp = Select[prs, Pm @@ # =!= 0 &]; dg = Select[Subsets[nzp, {2}], Intersection @@ # === {} &];
     If[Length[nzp] != 3 || Length[dg] != 1, Print["box not one-mass ", offs]; Abort[]];
     {sv, tv} = Pm @@@ dg[[1]]; mv = Pm @@ First[Complement[nzp, dg[[1]]]];
     If[mv =!= "m", Print["box mass is not q^2 ", offs]; Abort[]];
     rG/(val[sv] val[tv]) (2/eps^2 (pw[sv] + pw[tv] - pw[mv]) - 2 Li2c[sv] - 2 Li2c[tv] - (Lg[sv] - Lg[tv])^2 - Pi^2/3)],
    _, 0]];
scals = Union[Cases[perdiag, _scal, Infinity]];
Print["scalar integrals: ", Tally[(# /. scal[o_] :> {Length[o], Sort[DeleteCases[Flatten[Table[cls[dot[o[[i]] - o[[j]], o[[i]] - o[[j]]]], {i, Length[o]}, {j, i + 1, Length[o]}]], 0]]}) & /@ scals]];
sv = Association[(# -> Series[I (4 Pi)^(-2 + eps) mu^(2 eps) scalVal[First[#]], {eps, 0, 2}]) & /@ scals];
tot = Total[perdiag];
DistributeDefinitions[sv, scals];
(* n07b (2026-12-04): the coefficient of every scalar integral is Sum kappa(Q,s,t) x (monomial in D and inverse linear factors of D).
   The monomials are expanded in eps once; no series of a large expression is taken (in n07 this was the slow step for the outgoing gluon). *)
dser[m_] := dser[m] = Series[m /. iD[b_] :> 1/b /. D -> 4 - 2 eps, {eps, 0, 2}];
dcoef[c_] := Module[{e, terms},
   e = c /. Power[b_, n_Integer?Negative] /; ! FreeQ[b, D] && FreeQ[b, Q | s | t] :> iD[b]^(-n);
   If[! FreeQ[e, Power[b_, n_?Negative] /; ! FreeQ[b, D]], Print["denominator mixing D and the invariants"]; Abort[]];
   e = Expand[e, D | _iD];
   terms = If[Head[e] === Plus, List @@ e, {e}];
   terms = Map[Function[term, With[{fs = If[Head[term] === Times, List @@ term, {term}]}, {Times @@ Select[fs, ! FreeQ[#, D | _iD] &], Times @@ Select[fs, FreeQ[#, D | _iD] &]}]], terms];
   Total[(dser[#[[1, 1]]] Total[#[[All, 2]]]) & /@ GatherBy[terms, First]]];
DistributeDefinitions[dser, dcoef];
pre = ParallelMap[Function[x, Module[{cf = Collect[x, _scal]},
     Normal[Total[(dcoef[Coefficient[cf, #]] sv[#] + O[eps]) & /@ Select[scals, ! FreeQ[cf, #] &]]]]], tot, Method -> "FinestGrained"];
Print["series done at ", Round[AbsoluteTime[] - t0], " s; leaf counts ", LeafCount /@ pre];
out = "/u/scratch/r/rushil/detector_test/nlo2/virt_" <> ch <> ".m";
Put[AssociationThread[keys, pre], out <> ".tmp"]; RenameFile[out <> ".tmp", out, OverwriteTarget -> True];
(* comparison with S13 (stored before the reference's own S16 correction of the V07 box branch, applied here) *)
v07 = PolyLog[2, a_] /; Simplify[a == (Q^2 + s)/Q^2] :> PolyLog[2, a] + 2 Pi I Log[a];
pts = {{Q -> 13/11, s -> 3, t -> -17/7, SUNN -> 3, mu -> 7/5}, {Q -> 3/2, s -> 2, t -> -13/5, SUNN -> 3, mu -> 7/5}};
cl[x_] := Table[Coefficient[x, eps, k], {k, -2, 0}];
res = Table[Module[{mine = N[cl[Expand[pre[[i]] /. trs /. pt]], 30],
     ref = N[cl[Expand[Normal[Series[s13["Components"][{"ExtendedResponse", keys[[i]]}]["PreHermitian"] /. v07 /. pt, {eps, 0, 0}]]]], 30]},
    {keys[[i]], If[Max[Abs[ref]] == 0, Max[Abs[mine]], Max[Abs[mine - ref]]/Max[Abs[ref]]]}], {pt, pts}, {i, Length[keys]}];
Do[Print[r[[1]], "  ", N[r[[2]], 3]], {r, Flatten[res, 1]}];
Print["components ", Length[keys], " x 2 points; max relative deviation ", N[Max[Flatten[res, 1][[All, 2]]], 3]];
