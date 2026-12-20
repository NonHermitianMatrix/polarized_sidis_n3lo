(* box_two_mass_hard_all_orders.m (2026-12-08, notes item 192): the massless two-mass-hard box at ONE point, all orders in eps, from its canonical DE.
   Labelling of x125: lines D1..D4, light-like legs E12 = E23 = 0, s = E13, tau = E24, M3 = E34, M4 = E14; Euclidean normalization
   (E = -P^2 - i0, Int d^dk/(i pi^(d/2)) Prod 1/(-D)), Box_E = Gamma(2+eps) Int_simplex (F_E - i0)^(-2-eps), F_E = s x1 x3 + tau x2 x4 + M3 x3 x4 + M4 x1 x4.
   Canonical g = {eps^2 s tau Box, eps^2 Sqrt[lam] T134, E^-eps B13, B24, B34, B14}/cG (x125b; bubble_box_canonical_matrix.m: dg/dv = eps b2Can[v] g).
   Boundary at s = 0 with tauS, M3S, M4S > 0 (hbStart) (Euclidean start): g = Ghat (s)^(eps A0) g0, A0 = Res_(s=0) (eigenvalues -1 on box, T, B13; 0 else):
     hard (s^0): box 0 (eps^2 s tau Box_hard = O(s)); T = Sqrt[lam0] (M3^-eps - M4^-eps)/(M3 - M4) (two-mass triangle); bubbles E^-eps.
     collinear (s^-eps), region x4 ~ s of the Feynman parameters (Cheng-Wu on x1, x2, x3 resp. x1, x3):
       T: eps Gamma(1+eps) Sqrt[lam0]/cG Int_0^1 (x(1-x))^-eps/(M3 + (M4 - M3) x);
       box: eps^2 tau Gamma(1+eps)/cG I_B,  I_B = Int_simplex (x1 x3)^(-1-eps)/(tau x2 + M3 x3 + M4 x1)
          = -1/(2 eps tau) Int_0^1 dw (w(1-w))^(-1-eps) F(z(w)),  F = 2F1(1,-2eps;1-2eps;z) = 1 - Sum (2eps)^n Li_n(z),  z = -((M4-tau) w + (M3-tau)(1-w))/tau
          (endpoint subtraction: F(0) B(-eps,1-eps) + F(1) B(1-eps,-eps) + convergent rest);  B13: 1.
   Path u in [0,1]: s = sT u (real), E = Es + u (ET - Es) - i kap_E u (1 - u) for tau, M3, M4 (lower half plane: Im F_E < 0 inside, so no
   singularity is crossed); Sqrt[lam] followed continuously (checked on a grid).  Ghat_k' = Areg Ghat_(k-1) + [A0, Ghat_(k-1)]/u. *)
hbStart = {3, 1, 6}; hbKap = {1, 0, 2};
hbLam = M3^2 - 2 M3 M4 + M4^2 - 2 M3 s - 2 M4 s + s^2;
hbCanSQ = Map[Together, b2Can /. Power[p_, h_] /; (h === 1/2 || h === -1/2) && Expand[p - hbLam] === 0 :> SQ^(2 h), {3}];
If[! FreeQ[hbCanSQ, Power[_, 1/2] | Power[_, -1/2]], Print["x146: radical left in b2Can"]; Exit[7]];
hbE[x_] := If[x > 0, x^-eps, (-x)^-eps Exp[I Pi eps]];          (* (x - i0)^-eps, x real *)
(* path data for target pT = {sT, tauT, M3T, M4T} *)
hbPath[pT_] := hbPath[pT] = Module[{st = hbStart, Eu, dEu, lamu, sqf, grid, A0, Au, cr},
   Eu = Join[{pT[[1]] u}, Table[st[[j]] + u (pT[[j + 1]] - st[[j]]) - I If[st[[j]] == pT[[j + 1]], 0, hbKap[[j]]] u (1 - u), {j, 3}]];
   dEu = D[Eu, u]; lamu = Expand[hbLam /. Thread[{s, tau, M3, M4} -> Eu]];
   (* continuous branch of Sqrt[lam] from +Sqrt[lam(0)]: the principal root times (-1)^(number of crossings of the negative axis below u) *)
   cr = Select[u /. NSolve[ComplexExpand[Im[lamu]] == 0 && 0 < u < 1, u, Reals], Re[lamu /. u -> #] < 0 &];
   sqf = If[cr === {}, Sqrt[lamu], Piecewise[Table[{(-1)^j Sqrt[lamu], If[j == Length[cr], u >= cr[[j]], u < cr[[j + 1]]]}, {j, 0, Length[cr]}]]];
   If[cr =!= {}, Print["x146: Sqrt[lam] continued through ", Length[cr], " crossing(s) of the negative axis at u = ", N[cr, 6], " (target ", pT, ")"]];
   grid = Table[N[lamu /. u -> k/2000, 30], {k, 0, 2000}];
   If[Min[Abs[grid]] < 10^-3, Print["x146: lam nearly vanishes on the path ", pT]; Return[$Failed, Module]];
   With[{lets = Join[Eu, {Eu[[2]] - Eu[[3]], Eu[[2]] - Eu[[4]], (Eu[[2]] - Eu[[3]]) (Eu[[2]] - Eu[[4]]) + Eu[[1]] Eu[[2]], Eu[[3]] - Eu[[4]]}]},
    Print["x146: path to ", pT, ": min |letter| on (0,1] ", N[Table[Min[Table[Abs[l /. u -> k/2000], {k, 1, 2000}]], {l, lets}], 3], ", min |lam| ", N[Min[Abs[grid]], 3]]];
   A0 = Map[Together[Limit[s #, s -> 0]] &, hbCanSQ[s] /. {tau -> st[[1]], M3 -> st[[2]], M4 -> st[[3]]} /. SQ -> Sqrt[hbLam /. {tau -> st[[1]], M3 -> st[[2]], M4 -> st[[3]]}], {2}];
   Au = Sum[dEu[[j]] (hbCanSQ[{s, tau, M3, M4}[[j]]] /. Thread[{s, tau, M3, M4} -> Eu]), {j, 4}];
   <|"A0" -> A0, "Au" -> (Au /. SQ -> sqf), "Au0" -> (Au /. SQ -> Sqrt[lamu]), "Eu" -> Eu,
     "R" -> Min[Select[Abs[Flatten[Table[u /. NSolve[l == 0, u], {l, Join[{lamu}, Numerator[Together[#]] & /@ Join[Eu, {Eu[[2]] - Eu[[3]], Eu[[2]] - Eu[[4]],
         (Eu[[2]] - Eu[[3]]) (Eu[[2]] - Eu[[4]]) + Eu[[1]] Eu[[2]], Eu[[3]] - Eu[[4]]}]]}]]], # > 10^-12 &]]|>];
(* boundary vectors at the start point (exact in eps where possible; eps-series numerically to wp digits, or at a fixed eps) *)
hbBnd[K_, wp_] := hbBnd[K, wp] = Module[{t = hbStart[[1]], m3 = hbStart[[2]], m4 = hbStart[[3]], sq0, cG, hard, JT, IB, zw, fn, rest, F0, F1},
   sq0 = Abs[m3 - m4]; cG = Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps];
   hard = {0, sq0 (m3^-eps - m4^-eps)/(m3 - m4), 0, t^-eps, m3^-eps, m4^-eps};
   JT = Sum[eps^m (-1)^m/m! NIntegrate[Log[x (1 - x)]^m/(m3 + (m4 - m3) x), {x, 0, 1}, WorkingPrecision -> wp + 10, PrecisionGoal -> wp], {m, 0, K + 2}];
   zw = -((m4 - t) w + (m3 - t) (1 - w))/t;
   fn[n_, ww_] := If[n == 0, 1, -2^n PolyLog[n, zw /. w -> ww]];
   rest = Sum[eps^(m + n) (-1)^m/m! NIntegrate[Log[w (1 - w)]^m/(w (1 - w)) (fn[n, w] - (1 - w) fn[n, 0] - w fn[n, 1]), {w, 0, 1},
        WorkingPrecision -> wp + 10, PrecisionGoal -> wp], {n, 1, K + 4}, {m, 0, K + 4 - n}];
   F0 = 1 + Sum[eps^n fn[n, 0], {n, 1, K + 4}]; F1 = 1 + Sum[eps^n fn[n, 1], {n, 1, K + 4}];
   IB = -1/(2 eps t) ((F0 + F1) Gamma[-eps] Gamma[1 - eps]/Gamma[1 - 2 eps] + rest);
   {Normal[Series[hard, {eps, 0, K + 2}]], Expand[Normal[Series[{eps^2 t Gamma[1 + eps]/cG IB, eps Gamma[1 + eps] sq0/cG JT, 1, 0, 0, 0}, {eps, 0, K + 2}]]]}];
hbBndFix[ev_, wp_] := Module[{t = hbStart[[1]], m3 = hbStart[[2]], m4 = hbStart[[3]], sq0, cG, zw, F, JT, IB},
   sq0 = Abs[m3 - m4]; cG = Gamma[1 + ev] Gamma[1 - ev]^2/Gamma[1 - 2 ev];
   zw = -((m4 - t) w + (m3 - t) (1 - w))/t; F[ww_] := Hypergeometric2F1[1, -2 ev, 1 - 2 ev, zw /. w -> ww];
   JT = NIntegrate[(x (1 - x))^-ev/(m3 + (m4 - m3) x), {x, 0, 1}, WorkingPrecision -> wp, PrecisionGoal -> wp - 10];
   IB = -1/(2 ev t) ((F[0] + F[1]) Gamma[-ev] Gamma[1 - ev]/Gamma[1 - 2 ev] +
       NIntegrate[(w (1 - w))^(-1 - ev) (F[w] - (1 - w) F[0] - w F[1]), {w, 0, 1}, WorkingPrecision -> wp, PrecisionGoal -> wp - 10]);
   {N[{0, sq0 (m3^-ev - m4^-ev)/(m3 - m4), 0, t^-ev, m3^-ev, m4^-ev}, wp], N[{ev^2 t Gamma[1 + ev]/cG IB, ev Gamma[1 + ev] sq0/cG JT, 1, 0, 0, 0}, wp]}];
(* fixed eps: g' = eps Au g from u0 *)
(* start at u0 = 10^-3 with the Frobenius series Ghat = Sum G_n u^n to order 12: G_n - (eps/n) [A0, G_n] = (eps/n) Sum_(m<n) R_m G_(n-1-m),
   Areg = Sum R_m u^m.  (A tiny u0 does not work at eps < -1: the s^-eps modes grow like u^-eps from the integration noise.) *)
hbFixed[pT_, ev_, wp_:30] := Module[{pd = hbPath[pT], bd = hbBndFix[ev, wp], u0 = 1/1000, nO = 12, g0, sol, sT = pT[[1]], Rs, Gn, syl},
   (* Taylor coefficients of Areg = Au - A0/u by the Cauchy formula on |u| = R/3 (Sqrt[lam] principal near u = 0, lam(0) > 0) *)
   Rs = With[{r = pd["R"]/3, np = 128}, Module[{vals = Table[With[{uu = r Exp[2 Pi I k/np]}, N[(pd["Au0"] - pd["A0"]/u) /. u -> uu, wp + 20]], {k, 0, np - 1}]},
      Table[Chop[Sum[vals[[k + 1]] Exp[-2 Pi I k m/np], {k, 0, np - 1}]/(np r^m), 10^-(wp + 5)], {m, 0, nO}]]];
   syl[n_, rhs_] := Partition[LinearSolve[Transpose[Flatten[Table[Flatten[With[{Em = ReplacePart[ConstantArray[0, {6, 6}], {i, j} -> 1]},
         Em - (ev/n) (pd["A0"] . Em - Em . pd["A0"])]], {i, 6}, {j, 6}], 1]], Flatten[rhs]], 6];
   Gn = {IdentityMatrix[6]};
   Do[AppendTo[Gn, syl[n, (ev/n) Sum[Rs[[m + 1]] . Gn[[n - m]], {m, 0, n - 1}]]], {n, 1, nO}];
   g0 = Sum[u0^n Gn[[n + 1]], {n, 0, nO}] . (bd[[1]] + If[sT > 0, (sT u0)^-ev, (-sT u0)^-ev Exp[I Pi ev]] bd[[2]]);
   sol = NDSolveValue[{gg'[u] == ev N[pd["Au"], wp] . gg[u], gg[u0] == N[g0, wp]}, gg[1], {u, u0, 1}, WorkingPrecision -> wp,
     PrecisionGoal -> wp - 10, AccuracyGoal -> wp - 10, MaxSteps -> 10^6];
   sol[[1]] (Gamma[1 + ev] Gamma[1 - ev]^2/Gamma[1 - 2 ev])/(ev^2 pT[[1]] pT[[2]])];
(* eps-expanded: Box_E Laurent polynomial eps^-2 .. eps^(K-2) *)
hbSeries[pT_, K_, wp_:60] := hbSeries[pT, K, wp] = Module[{pd = hbPath[pT], bd = hbBnd[K, 40], u0 = 10^-28, A0, Areg, eqs, ics, sol, vec, gb, cG, sT = pT[[1]]},
   A0 = N[pd["A0"], wp]; Areg = N[pd["Au"], wp] - A0/u;
   eqs = Table[Gk[k]'[u] == If[k == 1, Areg, Areg . Gk[k - 1][u] + (A0 . Gk[k - 1][u] - Gk[k - 1][u] . A0)/u], {k, K}];
   ics = Table[Gk[k][u0] == ConstantArray[0, {6, 6}], {k, K}];
   sol = NDSolveValue[Join[eqs, ics], Table[Gk[k][1], {k, K}], {u, u0, 1}, WorkingPrecision -> wp, PrecisionGoal -> 28, AccuracyGoal -> 28, MaxSteps -> 10^6];
   vec = Expand[Normal[Series[bd[[1]] + If[sT > 0, sT^-eps, (-sT)^-eps Exp[I Pi eps]] bd[[2]], {eps, 0, K + 2}]]];
   gb = Expand[vec[[1]] + Sum[eps^k (sol[[k]] . vec)[[1]], {k, K}]];
   cG = Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps];
   Expand[Normal[Series[Total[Table[eps^j Coefficient[gb, eps, j], {j, 0, K}]] cG/(eps^2 pT[[1]] pT[[2]]), {eps, 0, K - 2}]]]];
(* direct Feynman-parameter value (check; eps where the integral converges) *)
hbDirect[pT_, ev_] := With[{s1 = pT[[1]], ta = pT[[2]], m3 = pT[[3]], m4 = pT[[4]]},
   Gamma[2 + ev] NIntegrate[With[{x4 = 1 - x1 - x2 - x3}, Exp[(-2 - ev) Log[s1 x1 x3 + ta x2 x4 + m3 x3 x4 + m4 x1 x4 - I 10^-40]]],
     {x1, 0, 1}, {x2, 0, 1 - x1}, {x3, 0, 1 - x1 - x2}, WorkingPrecision -> 20, PrecisionGoal -> 6, MaxRecursion -> 40]];
