(* x217_mpl3.m (2026-12-23) = x217_mpl2.m with the matching point of gEval kept inside (0, 1): see the comment at rho. *)
(* x217_mpl2.m = x217_mpl.m + empty word = 1 in E(1), intRF per-word collection, leading letter 0 in gEval.
   x217_mpl.m (2026-12-14, notes item 242(k)): exact cut library in multiple polylogarithms.
   G[{a1,...,an}, x] = Int_0^x dt/(t - a1) G[{a2,...}, t], G[{}, x] = 1 (Goncharov; numerics: GeneralizedPolyLog, convention x217r).
   Line integral of the one-line cut formulas:
     lineInt[poles, al0, al1, lm, n] = Int_0^1 dt R(t) (1-t)^(al0 + al1 eps) Prod_r (1 - t/r)^(m_r eps)  through eps^n,
     R = Sum c_a/(t - a), poles = {{c_a, a}..} (a != 1), al0 in {0, -1}, lm = {{r, m_r}..} (r != 1).
     E = exp(eps Sum m_r G[{r},t]) = Sum over words w of eps^|w| (Prod m) G[w, t]  (no shuffles needed).
     al0 = 0:  Sum_a c_a G[a, w; 1] over the words of E (1-t)^(al1 eps).
     al0 = -1: c_a/((t-a)(1-t)) = c_a/(1-a) (1/(t-a) + 1/(1-t));  Int (1-t)^(-1+al1 eps) E = E(1)/(al1 eps) + Int dt/(1-t) [Ehat(t) - E(1) (1-t)^(al1 eps)],
       Ehat = E (1-t)^(al1 eps); the last integral is finite, its words G[1, w; 1] are shuffle-regularized with Lreg = G[{1},1], which cancels.
   Cut library (item 242(k)), oriented vectors (a -> sigma a, c_XY -> sigma_X sigma_Y c_XY), t_pm = 1/(1 - a -+ b):
     C_tri  = sigma (1-2eps) Int (1-t)^(-2eps) (W^2)^(-1+eps),   W^2 = (1 - t/t+)(1 - t/t-)   (massless corner: t- = 1)
     C_box  = sX sY (1-2eps) Int (1-t)^(-1-2eps) (W_Y^2)^eps / ((c - a_X)(t - t0)),  t0 = a_X/(a_X - c),  X massless. *)
expEw[lm_List, n_, x_] := Sum[eps^j Sum[(Times @@ lm[[w, 2]]) G[lm[[w, 1]], x], {w, Tuples[Range[Length[lm]], j]}], {j, 0, n}];
gReg[G[w_List, 1]] := Module[{k = LengthWhile[w, # === 1 &], rest},
   Which[k == 0, G[w, 1], k == Length[w], Lreg^k/k!,
    True, rest = Drop[w, k];
    Expand[(Lreg gReg[G[Rest[w], 1]] - Sum[gReg[G[Join[ConstantArray[1, k - 1], Insert[rest, 1, p]], 1]], {p, 2, Length[rest] + 1}])/k]]];
gReg[e_] := e /. g : G[_List, 1] :> gReg[g];
intPoles[poles_, F_, t_] := Expand[Total[(#[[1]] (F /. G[w_, t] :> G[Prepend[w, #[[2]]], 1])) & /@ poles]];
lineInt[poles_, al0_, al1_, lm_, n_] := Module[{t, Eh, E1, cs, ct},
   If[al0 === 0, Return[Expand[intPoles[poles, expEw[Join[lm, {{1, al1}}], n, t], t]]]];
   cs = {#[[1]]/(1 - #[[2]]), #[[2]]} & /@ poles; ct = Total[cs[[All, 1]]];
   Eh = expEw[Join[lm, {{1, al1}}], n, t];
   E1 = expEw[lm, n + 1, t] /. G[w_, t] :> G[w, 1];
   E1 = E1 /. G[{}, 1] -> 1;                                 (* the empty word is 1 (x217a: Lreg (1 - G[{},1]) was left) *)
   Expand[gReg[intPoles[cs, Eh, t] + ct E1/(al1 eps)
      - ct (Eh /. G[w_, t] :> G[Prepend[w, 1], 1]) + ct E1 Sum[(al1 eps)^k G[ConstantArray[1, k + 1], 1], {k, 0, n}]]]];
epsTrunc[e_, n1_, n2_] := Table[Coefficient[Expand[e], eps, k], {k, n1, n2}];
(* corner data (Q2 = 1, t = (q-k)^2), as in x216_cuts.m *)
cubeV = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}, {1, 1, 0}, {1, 0, -1}, {0, 1, -1}, {1, 1, -1}}; PvC = cubeV[[8]];
gramK[{s_, t_, s23_}] := {{0, (1 + s)/2, (1 + s - s23 + t)/2}, {(1 + s)/2, -1, -(1 + t)/2}, {(1 + s - s23 + t)/2, -(1 + t)/2, 0}};
cdat[i_, kin_] := Module[{g = gramK[kin], X = cubeV[[i]], X2, PX2, XP},
   X2 = X . g . X; PX2 = (PvC - X) . g . (PvC - X); XP = X . g . PvC; {(X2 + PX2 - kin[[3]])/2, XP^2 - kin[[3]] X2, X2 PX2 == 0}];
bbC[i_, j_, kin_] := With[{g = gramK[kin]}, (cubeV[[i]] . g . PvC) (cubeV[[j]] . g . PvC) - kin[[3]] cubeV[[i]] . g . cubeV[[j]]];
(* W^2 data of an oriented corner: {letters with exponent, extra (1-t) power} *)
wDat[a_, b2_, ml_] := If[TrueQ[ml], {{{1/(1 - 2 a), 1}}, 1}, {{{1/(1 - a - Sqrt[b2]), 1}, {1/(1 - a + Sqrt[b2]), 1}}, 0}];
triG[i_, kin_, n_] := Module[{a, b2, ml, sg, tp, tm, wd},
   {a, b2, ml} = cdat[i, kin]; sg = Sign[a]; a = sg a;
   If[TrueQ[ml],
    tp = 1/(1 - 2 a);                       (* (1-t)^(-1-eps) (1 - t/t+)^(-1+eps) *)
    sg Expand[(1 - 2 eps) lineInt[{{-tp, tp}}, -1, -1, {{tp, 1}}, n + 1]],
    tp = 1/(1 - a - Sqrt[b2]); tm = 1/(1 - a + Sqrt[b2]);
    sg Expand[(1 - 2 eps) lineInt[{{tp tm/(tp - tm), tp}, {-tp tm/(tp - tm), tm}}, 0, -2, {{tp, 1}, {tm, 1}}, n + 1]]]];
boxG[i_, j_, kin_, n_] := Module[{x, y, ax, b2x, mx, ay, b2y, my, sx, sy, c, t0, wd},
   {x, y} = If[TrueQ[cdat[i, kin][[3]]], {i, j}, {j, i}];
   {ax, b2x, mx} = cdat[x, kin]; {ay, b2y, my} = cdat[y, kin];
   If[! TrueQ[mx], Print["FAIL: box without massless corner ", {i, j}]; Abort[]];
   sx = Sign[ax]; sy = Sign[ay]; c = sx sy (ax ay - bbC[x, y, kin]); ax = sx ax; ay = sy ay;
   t0 = ax/(ax - c); wd = wDat[ay, b2y, my];
   sx sy Expand[(1 - 2 eps) lineInt[{{1/(c - ax), t0}}, -1, -2 + wd[[2]], wd[[1]], n + 1]]];
(* cut of a master with corner set key (contains 1 and 8): exact eps-series through eps^n (terms beyond are dropped) *)
cutG[key_, kin_, n_] := Module[{xs = Complement[key, {1, 8}]},
   Switch[Length[xs], 0, 1, 1, triG[xs[[1]], kin, n], 2, boxG[xs[[1]], xs[[2]], kin, n],
    _, Print["FAIL: cut master with more than four corners ", key]; Abort[]]];
(* exact integral Int_0^1 R(u) G(w;u) du, R rational in uu with exact (algebraic) coefficients; poles of R not in (0,1).
   Partial fractions over the roots of the denominator; u^n and (u-a)^-m (m >= 2) by parts; simple poles -> G[{a, w}, 1]. *)
pfr[R_] := pfr[R] = Module[{num = Numerator[Together[R]], den = Denominator[Together[R]], q, rts, mult, out},
   q = PolynomialQuotient[num, den, uu]; rts = Tally[uu /. Solve[den == 0, uu]];
   out = Flatten[Table[{a[[1]], m, Together[RootReduce[SeriesCoefficient[R, {uu, a[[1]], -m}]]]}, {a, rts}, {m, 1, a[[2]]}], 1];
   {CoefficientList[q, uu], Select[out, #[[3]] =!= 0 &]}];
intRW[R_, w_List] := intRW[R, w] = Module[{pd = pfr[R]},
   Sum[pd[[1, n + 1]] intPow[n, w], {n, 0, Length[pd[[1]]] - 1}] + Sum[e[[3]] intPole[e[[1]], e[[2]], w], {e, pd[[2]]}]];
intPow[n_, {}] := 1/(n + 1);
intPow[n_, w_List] := G[w, 1]/(n + 1) - intRW[uu^(n + 1)/(uu - First[w]), Rest[w]]/(n + 1);
intPole[a_, 1, w_List] := G[Prepend[w, a], 1];
intPole[a_, m_, {}] := ((1 - a)^(1 - m) - (-a)^(1 - m))/(1 - m);
intPole[a_, m_, w_List] := -G[w, 1]/((m - 1) (1 - a)^(m - 1)) + intRW[1/((uu - a)^(m - 1) (uu - First[w])), Rest[w]]/(m - 1);
(* Int_0^1 R(u) F(u) du, F = Sum_w c_w(u) G[w, u] + c_0(u) with rational c_w: the rational coefficient of each word is collected
   (Together) before the partial fractions, so poles of single terms at u = 0, 1 that cancel in the sum never appear *)
intRF[R_, F_, u_] := Module[{lin = Expand[R F /. G[w_, u] :> gW[w]], ws},
   ws = Union[Cases[lin, gW[w_] :> w, Infinity]];
   Expand[intRW[Together[(lin /. gW[_] -> 0) /. u -> uu], {}] + Total[intRW[Together[Coefficient[lin, gW[#]] /. u -> uu], #] & /@ ws]]];
(* numerical values of G[w, 1] (only at the end): Taylor transport of the triangular system (x - a1) G'(a1,w;x) = G(w;x) from 0,
   and, if the letter 1 occurs, the log-series at x = 1 matched at x_m = 1 - rho/2 (rho = distance from 1 to the other letters).
   Words with leading 1 give their shuffle-regularized value at Lreg = 0. *)
gEval[targets_List, prec_] := Module[{wp = prec + 20, words, lets, A, has1, xend, vals, c, r, d, K, ser, g, h, a, rho, ym, Lm, fr, f, u, Jr, cw, val},
   words = SortBy[Union[Flatten[Table[Drop[w, k], {w, targets}, {k, 0, Length[w]}], 1]], Length];
   lets = Union[Flatten[words]];
   If[AnyTrue[lets, Im[N[#]] == 0 && 0 < N[#] < 1 &] || AnyTrue[words, # =!= {} && Last[#] === 0 &],
    Print["FAIL gEval: letter in (0,1) or trailing zero ", InputForm[lets]]; Abort[]];
   A = N[lets, wp]; has1 = MemberQ[lets, 1];
   (* x217_mpl3: rho is capped at 1.  Before, with every other letter farther than 2 from the letter 1 the matching point
      xend = 1 - rho/2 was negative, the transport loop below did not run and the values at 0 were used at xend
      (found 2026-12-23 on the in-lines of (3, -1/2, 1/3): all letters below -1 for y < 0.02). *)
   rho = If[has1, Min[1, Min[Abs[1 - #] & /@ N[DeleteCases[lets, 1], wp]]], 0];
   xend = If[has1, 1 - rho/2, 1];
   vals = Association[# -> If[# === {}, N[1, wp], N[0, wp]] & /@ words]; c = N[0, wp];
   While[c < xend,
    r = Min[Abs[c - #] & /@ If[c == 0, DeleteCases[A, x_ /; x == 0], A]]; d = Min[r/2, xend - c]; K = Ceiling[wp Log[10]/Log[r/d]] + 5;
    ser = Association[{} -> Join[{N[1, wp]}, ConstantArray[0, K]]];
    Do[If[w =!= {}, a = First[w]; h = ser[Rest[w]]; g = ConstantArray[0, K + 1]; g[[1]] = vals[w];
       If[c == 0 && a === 0, Do[g[[k + 1]] = h[[k + 1]]/k, {k, 1, K}],          (* x G' = G_rest at the origin *)
        Do[g[[k + 2]] = (h[[k + 1]] - k g[[k + 1]])/((k + 1) (c - a)), {k, 0, K - 1}]];
       ser[w] = g; vals[w] = g . (d^Range[0, K])], {w, words}];
    c = If[d == xend - c, xend, c + d]];
   If[! has1, Return[vals[#] & /@ targets]];
   K = Ceiling[wp Log[10]/Log[2]] + 5; ym = xend - 1; Lm = Log[1 - xend];
   fr = Association[{} -> {Join[{N[1, wp]}, ConstantArray[0, K]]}]; cw = Association[{} -> 1];
   Do[If[w =!= {}, a = First[w]; r = fr[Rest[w]]; Jr = Length[r] - 1;
      If[a =!= 1,
       u = ConstantArray[0, {Jr + 1, K + 1}];
       Do[u[[j + 1, k + 1]] = (r[[j + 1, k]] - u[[j + 1, k]])/(1 - a), {j, 0, Jr}, {k, 1, K}];
       f = ConstantArray[0, {Jr + 2, K + 1}];
       Do[f[[j + 1, k + 1]] = (u[[j + 1, k + 1]] - (j + 1) f[[j + 2, k + 1]])/k, {j, Jr, 0, -1}, {k, 1, K}];
       f = Most[f],
       f = ConstantArray[0, {Jr + 3, K + 1}];
       Do[f[[j + 2, 1]] = r[[j + 1, 1]]/(j + 1), {j, 0, Jr}];
       Do[f[[j + 1, k + 1]] = ((If[j <= Jr, r[[j + 1, k + 1]], 0]) - (j + 1) f[[j + 2, k + 1]])/k, {j, Jr + 1, 0, -1}, {k, 1, K}];
       f = Most[f]];
      val = Sum[Lm^j (f[[j + 1]] . (ym^Range[0, K])), {j, 0, Length[f] - 1}];
      f[[1, 1]] = vals[w] - val; cw[w] = f[[1, 1]]; fr[w] = f], {w, words}];
   cw[#] & /@ targets];
(* evaluate an exact expression in G[w, 1] (Lreg must be absent) *)
gN[e_, prec_] := Module[{ws = Union[Cases[{e}, G[w_List, 1] :> w, Infinity]], vs},
   If[! FreeQ[e, Lreg], Print["FAIL gN: Lreg left"]; Abort[]];
   vs = gEval[ws, prec]; N[e /. G[{}, 1] -> 1 /. Thread[(G[#, 1] & /@ ws) -> vs], prec]];
