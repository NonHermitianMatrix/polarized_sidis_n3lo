(* one_loop_cut_integrals.m: Cut one-loop integrals in closed form. *)
(* one_loop_cut_integrals.m (2026-12-14, notes item 242(h)): s23-cuts of the one-loop masters with the corner pair {0, P}, as lists of the
   coefficients of eps^-1 .. eps^n, at a numeric point kin = {s, t, s23} (Q2 = 1, t = (q-k)^2).  Cut M = (sin(pi eps)/pi) s23^-eps
   Gamma(eps) Gamma(1-eps)^2/Gamma(2-2eps) * C, C = <prod_X 1/D_X> over the D-dimensional sphere, D_X = a_X + b_X.n:
     bubble C = 1;
     triangle {0,X,P}: massless X: C = -(1-2eps)/(2 eps a); massive: C = Gamma(2-2eps)/Gamma(1-eps)^2/(a (1+Sqrt[z])) Int_0^1 (t(1-t))^-eps/(1-x t),
        z = b^2/a^2, x = 2 Sqrt[z]/(1+Sqrt[z]) (quadratic transformation of 2F1(1/2,1;3/2-eps;z), checked: scratchpad trichk.py);
     box {0,X,Y,P}: after orienting D_X, D_Y by the signs of a_X, a_Y and Feynman-combining (X at xi = 1, Y at xi = 0),
        C = sX sY (T1 + T2),  T1 = R(eps) Int_0^1 a b^(2eps-1) g^(-1-eps),  R = Gamma(3/2-eps) Gamma(1+eps)/Gamma(3/2),  g = a^2 - b^2,
        T2 = -(1/2-eps) Int_0^1 du (1-u)^eps E(u),  E(u) = Int_0^1 dxi a (a^2 - u g)^(-3/2)  (elementary)
        (1-z connection formula of 2F1(1/2-eps,-eps;3/2-eps;z) and the Euler integral of 2F1(1,3/2;2+eps;.); checked against the
        item-139 box: scratchpad cutchk3.py, cutchk4.py).  Massless corners (p, -k: X^2 = 0; p+q, q-k: (P-X)^2 = 0) make g vanish at
        the end of xi where they sit; there g^(-1-eps) is subtracted and integrated analytically. *)
cubeV = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}, {1, 1, 0}, {1, 0, -1}, {0, 1, -1}, {1, 1, -1}}; PvC = cubeV[[8]];
masslessC = {2, 4, 5, 7};
gramK[{s_, t_, s23_}] := {{0, (1 + s)/2, (1 + s - s23 + t)/2}, {(1 + s)/2, -1, -(1 + t)/2}, {(1 + s - s23 + t)/2, -(1 + t)/2, 0}};
cdat[i_, kin_] := Module[{g = gramK[kin], X = cubeV[[i]], X2, PX2, XP},
   X2 = X . g . X; PX2 = (PvC - X) . g . (PvC - X); XP = X . g . PvC; {(X2 + PX2 - kin[[3]])/2, XP^2 - kin[[3]] X2}];
bbC[i_, j_, kin_] := With[{g = gramK[kin]}, (cubeV[[i]] . g . PvC) (cubeV[[j]] . g . PvC) - kin[[3]] cubeV[[i]] . g . cubeV[[j]]];
cwp = 50; cpg = 25;
nint[f_, r_] := NIntegrate[f, r, WorkingPrecision -> cwp, PrecisionGoal -> cpg, MaxRecursion -> 40];
serL[e_, n_] := With[{se = Series[e, {eps, 0, n}]}, Table[SeriesCoefficient[se, k], {k, -1, n}]];
triCut[i_, kin_, n_] := Module[{a, b2, z, x, J},
   {a, b2} = cdat[i, kin];
   If[MemberQ[masslessC, i], Return[N[serL[-(1 - 2 eps)/(2 eps a), n], cwp]]];
   z = b2/a^2; x = 2 Sqrt[z]/(1 + Sqrt[z]);
   J = Table[nint[Log[tt (1 - tt)]^k/(1 - x tt), {tt, 0, 1}], {k, 0, n + 1}];
   N[serL[Gamma[2 - 2 eps]/Gamma[1 - eps]^2/(a (1 + Sqrt[z])) Sum[(-eps)^k/k! J[[k + 1]], {k, 0, n + 1}], n], cwp]];
boxCut[i_, j_, kin_, n_] := Module[{ax, b2x, ay, b2y, bb, sx, sy, a1, a0, B0, B1, B2, c2, c1, c0, e0, e1, rr, aF, b2F, S, lo, up, T1, E, T2, xi, u, ex, R},
   {ax, b2x} = cdat[i, kin]; {ay, b2y} = cdat[j, kin]; bb = bbC[i, j, kin];
   sx = Sign[ax]; sy = Sign[ay];
   a1 = sx ax - sy ay; a0 = sy ay; B0 = b2y; B1 = -2 b2y + 2 sx sy bb; B2 = b2x + b2y - 2 sx sy bb;
   aF[x_] := a1 x + a0; b2F[x_] := B2 x^2 + B1 x + B0;
   c2 = a1^2 - B2; c1 = 2 a1 a0 - B1; c0 = a0^2 - B0;                       (* g = c2 xi^2 + c1 xi + c0 *)
   e0 = Boole[MemberQ[masslessC, j]]; e1 = Boole[MemberQ[masslessC, i]];
   rr[x_] := Which[e0 == 1 && e1 == 1, -c2, e0 == 1, c2 x + c1, e1 == 1, c0 - c2 x, True, c2 x^2 + c1 x + c0];
   R = Gamma[3/2 - eps] Gamma[1 + eps]/Gamma[3/2];
   S[x_] := R aF[x] Exp[(eps - 1/2) Log[b2F[x]] - (1 + eps) Log[rr[x]]];
   (* lower half [0, 1/2] and upper half [1/2, 1] *)
   lo = If[e0 == 1,
     ex = Normal[Series[Exp[-eps Log[xi]] (Exp[-e1 (1 + eps) Log[1 - xi]] S[xi] - S[0]), {eps, 0, n + 1}]];
     Table[nint[Coefficient[ex, eps, k]/xi, {xi, 0, 1/2}], {k, 0, n + 1}] . eps^Range[0, n + 1] + S[0] (-1/eps) Exp[eps Log[2]],
     ex = Normal[Series[(1 - xi)^(-e1 (1 + eps)) S[xi], {eps, 0, n + 1}]];
     Table[nint[Coefficient[ex, eps, k], {xi, 0, 1/2}], {k, 0, n + 1}] . eps^Range[0, n + 1]];
   up = If[e1 == 1,
     ex = Normal[Series[Exp[-eps Log[1 - xi]] (xi^(-e0 (1 + eps)) S[xi] - S[1]), {eps, 0, n + 1}]];
     Table[nint[Coefficient[ex, eps, k]/(1 - xi), {xi, 1/2, 1}], {k, 0, n + 1}] . eps^Range[0, n + 1] + S[1] (-1/eps) Exp[eps Log[2]],
     ex = Normal[Series[xi^(-e0 (1 + eps)) S[xi], {eps, 0, n + 1}]];
     Table[nint[Coefficient[ex, eps, k], {xi, 1/2, 1}], {k, 0, n + 1}] . eps^Range[0, n + 1]];
   T1 = lo + up;
   E[uu_] := Module[{al = (1 - uu) a1^2 + uu B2, be = (1 - uu) 2 a1 a0 + uu B1, ga = (1 - uu) a0^2 + uu B0, De, F},
     De = 4 al ga - be^2; F[x_] := (a1 (-2 (be x + 2 ga)) + a0 2 (2 al x + be))/(De Sqrt[al x^2 + be x + ga]); F[1] - F[0]];
   T2 = -(1/2 - eps) Table[nint[Log[1 - u]^k/k! E[u], {u, 0, 1}], {k, 0, n + 1}] . eps^Range[0, n + 1];
   N[serL[sx sy (T1 + T2), n], cwp]];
(* cut of the master with corner set key (contains 1 and 8) *)
cutC[key_, kin_, n_] := Module[{xs = Complement[key, {1, 8}]},
   Switch[Length[xs], 0, Join[{0, 1}, ConstantArray[0, n]], 1, triCut[xs[[1]], kin, n], 2, boxCut[xs[[1]], xs[[2]], kin, n],
    _, Print["FAIL: cut master with more than four corners ", key]; Abort[]]];
