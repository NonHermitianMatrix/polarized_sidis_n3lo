(* eps_expansion_one_fold_endpoints.m = gpl_intb.m + intT fixed at the source (boundary finite part, below); eulerSeries by parts kept (then only k = 1 poles at 0, 1).
   gpl_intb.m (2026-12-06; notes item 170) = eps_expansion_one_fold.m with exact eulerSeries for endpoint powers a <= -2 or b <= -2.
   Bug in eps_expansion_one_fold.m: intT integrates c (x - s)^-k G(w;x), k >= 2, s = 0 or 1, by parts and sets the boundary term at the singular endpoint
   to 0; the finite part of (x - s)^(1-k) G(w;x) there (from the O((x-s)^(k-1)) terms of G) is lost.  Wrong from the first order at which the
   Hermite remainder is non-zero (F112 m13: (1-x)^(-2-3eps) (1-5x/7)^(2eps), order eps^1 off by -5).  k = 1 poles and poles off [0,1] are exact.
   Fix: lower the endpoint powers by exact identities of the eps-regulated integral (boundary terms vanish by analytic continuation),
   I[a, b, R] = Int x^(a + al eps) (1-x)^(b + be eps) R Prod (1 - x/s_t)^(g_t eps):
     b <= -2, a >= 0:   I[a,b,R] = ((a + al eps) I[a-1,b+1,R] + I[a,b+1,R'] + eps Sum_t g_t I[a,b+1,R/(x-s_t)])/(b + 1 + be eps)
     a <= -2, b >= 0:   I[a,b,R] = ((b + be eps) I[a+1,b-1,R] - I[a+1,b,R'] - eps Sum_t g_t I[a+1,b,R/(x-s_t)])/(a + 1 + al eps)
     a, b <= -1:        I[a,b,R] = I[a+1,b,R] + I[a,b+1,R]            (x + (1 - x) = 1)
   plus the boundary term where the integrand has no regulator: + R(0)/(b + 1 + be eps) if a = 0 and al = 0 (b rule),
   + R(1) Prod (1 - 1/s_t)^(g_t eps)/(a + 1 + al eps) if b = 0 and be = 0 (a rule);
   until a, b >= -1; then the eps_expansion_one_fold.m routine (eulerSeries0).  Needs odir. *)
ToExpression[StringReplace[Import[odir <> "eps_expansion_one_fold.m", "Text"], {"eulerSeries[" -> "eulerSeries0[", "intT[{\"pole\", c_, s_, k_}, w_] :=" -> "intTpk[{\"pole\", c_, s_, k_}, w_] :="}]];
(* gpl_intc: intT itself fixed.  Int c (x - s)^-k G(w;x), s = 0 or 1, k >= 2, w != {}: with a cutoff eta at the singular endpoint (power
   divergences and log eta dropped: the scheme of the shuffle-regularized words, G(1;1) = G(0;1) = 0) the boundary term of the integration by
   parts has the finite part  s = 1:  c (-1)^(1-k)/(1-k) [eta^(k-1) log^0] G(w; 1-eta);   s = 0:  -c/(1-k) [eta^(k-1) log^0] G(w; eta).
   Expansions from dG(a,w';x) = G(w';x) dx/(x - a): serAt1 (constants = regularized words GW[v] = G(v;1)), serAt0 (no constants). *)
intEta[ex_, P_] := Total[Function[r, With[{p = r[[1, 1]] - 1, j = r[[1, 2]], c = r[[2]]},
      If[p == -1, c LL^(j + 1)/(j + 1), If[p + 1 > P, 0, c eta^(p + 1) Sum[(-1)^i j!/(j - i)! LL^(j - i)/(p + 1)^(i + 1), {i, 0, j}]]]]] /@
    CoefficientRules[Expand[ex eta], {eta, LL}]];
serAt0[w_List, P_] := serAt0[w, P] = If[w === {}, 1, With[{f = serAt0[Rest[w], P], a = First[w]},
     If[a === 0, intEta[f/eta, P], intEta[-f Sum[eta^q/a^(q + 1), {q, 0, P}], P]]]];
serAt1[w_List, P_] := serAt1[w, P] = If[w === {}, 1, With[{f = serAt1[Rest[w], P], a = First[w]},
     Total[KeyValueMap[#2 GW[#1] &, regG[w]]] + If[a === 1, intEta[f/eta, P], intEta[-f Sum[eta^q/(1 - a)^(q + 1), {q, 0, P}], P]]]];
bdryFin[c_, s_, k_, w_] := With[{co = Expand[Coefficient[Expand[If[s === 1, serAt1[w, k - 1], serAt0[w, k - 1]]], eta, k - 1] /. LL -> 0] /. GW[{}] -> 1},
   With[{v = Expand[If[s === 1, c (-1)^(1 - k)/(1 - k), -c/(1 - k)] co]}, With[{gw = Union[Cases[{v}, GW[_], Infinity]]},
     Association[Join[{{} -> (v /. GW[_] -> 0)}, Table[g[[1]] -> Coefficient[v, g], {g, gw}]]]]]];
intT[{"pole", c_, s_, k_}, w_] := Merge[{intTpk[{"pole", c, s, k}, w], If[w =!= {} && (s === 0 || s === 1), bdryFin[c, s, k, w], <||>]}, Total];
expLb[L_, k_] := If[k == 0, <|{} -> 1|>, (1/k) # & /@ gmul[expLb[L, k - 1], L]];
esToEx[es_] := Sum[eps^(j - 3) Total[KeyValueMap[#2 esW[#1] &, es[[j]]]], {j, Length[es]}];
esFromEx[ex_, K_] := Module[{e = Expand[ex], ws}, ws = Union[Cases[{e}, esW[_], Infinity]];
   Table[gclean[Association[Table[w[[1]] -> Coefficient[Coefficient[e, eps, k], w], {w, ws}]]], {k, -2, K}]];
eulerSeries[a_Integer, al_, b_Integer, be_, R_, facs_List, K_Integer] := Which[
   a >= -1 && b >= -1, eulerSeries0[a, al, b, be, R, facs, K],
   b <= -2 && a >= 0, With[{dR = Together[D[R, x]]}, esFromEx[Normal[Series[1/(b + 1 + be eps), {eps, 0, K + 2}]] (
       If[a == 0 && al === 0, 0, (a + al eps) esToEx[eulerSeries[a - 1, al, b + 1, be, R, facs, K]]] +
       If[dR === 0, 0, esToEx[eulerSeries[a, al, b + 1, be, dR, facs, K]]] +
       eps Sum[f[[2]] esToEx[eulerSeries[a, al, b + 1, be, Together[R/(x - f[[1]])], facs, K]], {f, facs}] +
       If[a == 0 && al === 0, (R /. x -> 0) esW[{}], 0]), K]],
   a <= -2 && b >= 0, With[{dR = Together[D[R, x]]}, esFromEx[Normal[Series[1/(a + 1 + al eps), {eps, 0, K + 2}]] (
       If[b == 0 && be === 0, 0, (b + be eps) esToEx[eulerSeries[a + 1, al, b - 1, be, R, facs, K]]] -
       If[dR === 0, 0, esToEx[eulerSeries[a + 1, al, b, be, dR, facs, K]]] -
       eps Sum[f[[2]] esToEx[eulerSeries[a + 1, al, b, be, Together[R/(x - f[[1]])], facs, K]], {f, facs}] +
       If[b == 0 && be === 0, (R /. x -> 1) Sum[eps^j Total[KeyValueMap[#2 esW[#1] &, expLb[Merge[Table[{f[[1]]} -> f[[2]], {f, facs}], Total], j]]], {j, 0, K + 2}], 0]), K]],
   True, esFromEx[esToEx[eulerSeries[a + 1, al, b, be, R, facs, K]] + esToEx[eulerSeries[a, al, b + 1, be, R, facs, K]], K]];
