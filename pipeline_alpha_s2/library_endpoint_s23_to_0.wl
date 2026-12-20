(* library_endpoint_s23_to_0.wl (2026-12-04): endpoint s23 -> 0 of the double-real angular integrals, exact in eps, as series in s23.
   Needs library_angular_integrals.wl.  zeta = s23 gz, gz = sig/((s - s23)(s23 - t)).
   (i) massless-massless, same-side pair (X1,Y1) or (X2,Y2), j, k >= 1:  2F1(j,k;1-eps;1-zeta) by the connection formula
         = Gamma(1-eps) Gamma(1-eps-j-k)/(Gamma(1-eps-j) Gamma(1-eps-k)) 2F1(j,k;j+k+eps;zeta)                         [hard, s23^(-eps) overall]
         + zeta^(1-eps-j-k) Gamma(1-eps) Gamma(j+k-1+eps)/(Gamma(j) Gamma(k)) 2F1(1-eps-j,1-eps-k;2-eps-j-k;zeta)       [soft, s23^(-2 eps) overall]
       opposite-side pairs: 2F1(j,k;1-eps;zeta), hard only; j <= 0 or k <= 0: terminating, hard only.
   (ii) massive (d5, d6): hard only (the soft integrals are scaleless); Taylor expansion at fixed n around the collapsed
       geometry k1^ = p^, one-dimensional integrals in c = cos(theta), masters I00 and I01h = <1/(1 - beta0 c)>, beta0 = (s+t)/(2 AA). *)
ordB = 4; ordH = 3;
gz = sig/((s - s23) (s23 - t));
hardVN[a_, p_, b_, q_] := With[{j = -p, k = -q},
   Which[a != b, gpre[j, k] poly[j, k, 1 - eps, zeta, ordB],
    j <= 0 || k <= 0, gpre[j, k] poly[j, k, 1 - eps, 1 - zeta, Min[Select[{-j, -k}, # >= 0 &]]],
    True, 2 Pi Gamma[1 - 2 eps]/Gamma[1 - eps] 2^(-j - k) Gamma[1 - eps - j - k]/Gamma[2 - 2 eps - j - k] poly[j, k, j + k + eps, zeta, ordB]]];
softVN[a_, p_, b_, q_] := With[{j = -p, k = -q},
   If[a != b || j <= 0 || k <= 0, 0,
    gpre[j, k] Gamma[1 - eps] Gamma[j + k - 1 + eps]/(Gamma[j] Gamma[k]) gz^(1 - eps - j - k) s23^(1 - j - k) poly[1 - eps - j, 1 - eps - k, 2 - eps - j - k, zeta, ordB]]];
(* one-dimensional integrals  Int_-1^1 dc (1-c^2)^(-eps) R(c) *)
rho[r_] := Beta[r + 1/2, 1/2 - eps];                 (* Int dtheta2 sin^(-2 eps) cos^(2r) *)
mom[n_] := If[OddQ[n], 0, Beta[(n + 1)/2, 1 - eps]];
C0h = (s + t)/2; v22h = 1 - C0h^2/AA^2;
I0h[0] = 2 Pi/(1 - 2 eps); I0h[1] = I01h;
I0h[e_] := I0h[e] = Together[((2 - 2 eps - (e - 1)) I0h[e - 2] - (2 - 2 eps - 2 (e - 1)) I0h[e - 1])/((e - 1) v22h)];
intc[expr_, rl_] := Module[{ap = Apart[expr, cth], terms},
   terms = If[Head[ap] === Plus, List @@ ap, {ap}];
   Total[Function[tm, Module[{den = Cases[tm, Power[b_, n_Integer?Negative] /; ! FreeQ[b, cth] :> {b, -n}, {0, 1}], co, al, be, e},
       Which[den === {}, Total[(#[[2]] mom[#[[1, 1]]]) & /@ CoefficientRules[tm, {cth}]],
        Length[den] > 1, Print["intc: unexpected term ", tm]; Abort[],
        True, e = den[[1, 2]]; co = tm den[[1, 1]]^e; al = den[[1, 1]] /. cth -> 0; be = Coefficient[den[[1, 1]], cth];
        If[! FreeQ[co, cth], Print["intc: numerator depends on c ", tm]; Abort[]];
        If[Together[al^2 - be^2] === 0, co al^(-e) 2^(1 - 2 eps - e) Beta[1 - eps - e, 1 - eps],
         If[Together[(1 - be^2/al^2 - v22h) /. rl] =!= 0, Print["intc: unknown mass ", tm]; Abort[]];
         co al^(-e) (I0h[e] /. rl)/rho[0]]]]] /@ terms]];
hardMs[u_, p_, c_, k_, rl_, ord_ : ordH] := hardMs[u, p, c, k, rl, ord] = Module[{X1e, X2e, U, dc, f, fe, sr},
    X1e = 1 - (cchi cth + wq); X2e = 1 + (cchi cth + wq);
    U = {X1e, X2e, 1 - cth, 1 + cth}[[u]];
    dc = If[c == 5, Q^2 + s23 + Pk X2e - Pp (1 + cth), Q^2 + s23 + Pk X1e - Pp (1 - cth)];
    f = U^p dc^-k /. rl;
    fe = Together[(f + (f /. wq -> -wq))/2];
    fe = (Expand[Numerator[fe]]/Expand[Denominator[fe]]) /. wq -> Sqrt[w2];
    fe = fe /. {w2 -> 4 zeta (1 - zeta) nq2, cchi -> 1 - 2 zeta} /. rl;
    If[! FreeQ[fe, wq | w2 | _Sqrt], Print["hardMs: odd power left ", {u, p, c, k}]; Abort[]];
    sr = Series[fe, {s23, 0, ord}];
    Sum[s23^r Module[{cf = Together[SeriesCoefficient[sr, r]], cl},
        cl = CoefficientList[Numerator[cf], nq2];
        Sum[rho[i - 1] intc[(1 - cth^2)^(i - 1) cl[[i]]/Denominator[cf], rl], {i, Length[cl]}]], {r, 0, ord}] + O[s23]^(ord + 1)];
(* I01h through eps^1:  Int (1-c^2)^(-eps)/(1 - b c) dc = (1/b)(L - eps (2 Log[2] L + Li2(-2b/(1-b)) - Li2(2b/(1+b)))), b = beta0, valid for either sign of s + t *)
I01hExp = With[{b = C0h/AA}, Beta[1/2, 1/2 - eps]/b (Log[(1 + b)/(1 - b)] - eps (2 Log[2] Log[(1 + b)/(1 - b)] + PolyLog[2, -2 b/(1 - b)] - PolyLog[2, 2 b/(1 + b)]))];
pE = (1/8) 4^eps 2 Pi^(1/2 - eps)/Gamma[1/2 - eps];           (* prefE = pE s23^(-eps) *)
