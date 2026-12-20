(* region_three_mass_triangle.m (2026-12-08; notes item 187): class -1 regions whose hard part is the massless triangle with three off-shell legs of type
   T_A: (m1, m2, m3) = (1, -3x, (1-x)/2), or T_B = T_A(x -> 1-x).  Labelling of x123: D1 = k^2, D2 = (k+q1)^2, D3 = (k+q12)^2,
   m1 = E(D1,D2), m2 = E(D2,D3), m3 = E(D1,D3) (E = -P^2, Euclidean normalization of triSpec: T = Gamma(1+eps) Int_simplex F^(-1-eps)).
   Canonical basis (x123, eps-factorized, checked):  f_i = m_i^-eps (bubble B_i = nB f_i),  f4 = eps^2 (z - zb) T/cG,
   cG = Gamma(1+eps)Gamma(1-eps)^2/Gamma(1-2eps), nB = Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps);  m2/m1 = z zb, m3/m1 = (1-z)(1-zb).
   Rationalization t = 2z - 1:  x = t(1+t)/(7-5t), 1-x = (1-t)(7+t)/(7-5t), zb = -6t/(7-5t), z - zb = (7+14t-5t^2)/(2(7-5t)),
   dx/(z - zb) = 2 dt/(7-5t).  df4 = eps (A44 f4 + A41 f1 + A42 f2 + A43 f3), dlog forms below (letters 0, 1, -1, -7, 7/5, (7 +- 2 sqrt21)/5).
   Near t = 0 (E23 -> 0): f4 = u + f2 v with u, v holomorphic;  u(0) = 1 - 2^eps (hard region: two-mass triangle),
   v(0) = eps Gamma(1-2eps)/Gamma(1-eps)^2 Int_0^1 da (a(1-a))^-eps/(1+a) (collinear region a1 ~ m2);  f2 = (-3x - i0)^-eps = e^(i pi eps) 3^-eps x^-eps.
   u, v as words in t based at 0 (no trailing 0, the log t of u cancels by the residue condition: checked at every order).
   Near t = 1 (E13 -> 0): u = uA + (1-t)^-eps uB, v = vA + (1-t)^-eps vB, holomorphic;  uA(1) = 1, vA(1) = -1 (residues),
   uB(1) = reg(u;1) - 1, vB(1) = reg(v;1) + 1 (shuffle-regularized value = log^0(1-t) coefficient; G1[w] regularized by regG downstream).
   t3Series: Int_0^1 dt t^(a+al eps) (1-t)^(b+be eps) rho(t) Prod (1-t/s)^(g eps) H(t), H = u or v, a, b >= -1:
   subtraction P(t) + (1-t)^-eps Q (P linear, Q constant: values at the endpoints, needed through eps^(K+1): Beta has at most a 1/eps pole),
   exact Beta terms, remainder expanded and integrated by intW.
   Needs eps_expansion_one_fold_endpoints.m (eulerSeries, expLb, gmul, gclean, intT, apartT) and the triSpec helpers (sq, specLin) of region_integrals_general.m. *)
t3tp = 7/5 + 2 Sqrt[21]/5; t3tm = 7/5 - 2 Sqrt[21]/5;
aggr[r_List] := GroupBy[r, First -> Last, Total];
t3F = <|"44" -> <|t3tp -> 2, t3tm -> 2, -1 -> -1, 0 -> -1, 1 -> -1, -7 -> -1|>, "41" -> <|0 -> 1, 1 -> 1, -1 -> -1, -7 -> -1|>,
   "42" -> <|-7 -> 1, 7/5 -> -1, 1 -> -1|>, "43" -> <|-1 -> 1, 0 -> -1, 7/5 -> 1|>, "22" -> <|-1 -> -1, 0 -> -1, 7/5 -> 1|>,
   "33" -> <|1 -> -1, -7 -> -1, 7/5 -> 1|>, "v" -> <|t3tp -> 2, t3tm -> 2, 1 -> -1, -7 -> -1, 7/5 -> -1|>|>;   (* "v" = A44 - A22 *)
t3pre[f_Association, s_Association] := Flatten[KeyValueMap[Function[{a, ca}, KeyValueMap[Function[{w, c}, Prepend[w, a] -> ca c], s]], f]];
t3L3 = <|{1} -> -1, {-7} -> -1, {7/5} -> 1|>;      (* f3 = 2^eps exp(eps Sum t3L3 G) *)
t3f3[k_Integer] := t3f3[k] = gclean[Merge[Join[{<||>}, Table[(Log[2]^i/i!) # & /@ expLb[t3L3, k - i], {i, 0, k}]], Total]];
t3V0K = -1;
t3mkV0[Kv_] := Module[{es, Iser, ser},
   es = eulerSeries[0, -1, 0, -1, 1/(1 + x), {}, Kv];
   Iser = Sum[eps^(j - 3) Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, es[[j]]]], {j, Length[es]}];
   ser = Expand[Normal[Series[eps Gamma[1 - 2 eps]/Gamma[1 - eps]^2, {eps, 0, Kv + 1}]] Iser];
   Do[t3V0c[k] = Coefficient[ser, eps, k], {k, 0, Kv}]; t3V0K = Kv];
t3V0[k_Integer] := (If[k > t3V0K, t3mkV0[k + 2]]; t3V0c[k]);
t3u[0] = <||>; t3v[0] = <||>;
t3u[k_Integer] := t3u[k] = Module[{r = gclean[aggr[Join[{{} -> -Log[2]^k/k!}, t3pre[t3F["44"], t3u[k - 1]],
         If[k == 1, t3pre[t3F["41"], <|{} -> 1|>], {}], t3pre[t3F["43"], t3f3[k - 1]]]]]},
   If[KeyExistsQ[r, {0}], Print["x124: log t left in u at order ", k]; Exit[7]]; r];
t3v[k_Integer] := t3v[k] = gclean[aggr[Join[{{} -> t3V0[k]}, t3pre[t3F["v"], t3v[k - 1]], If[k == 1, t3pre[t3F["42"], <|{} -> 1|>], {}]]]];
t3reg[s_Association] := Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, s]];
t3H0[key_, k_] := If[key === "u", If[k == 0, 0, -Log[2]^k/k!], t3V0[k]];
t3HA1 = <|"u" -> 1, "v" -> -1|>;
t3HB1[key_, k_] := If[key === "u", If[k == 0, -1, t3reg[t3u[k]]], If[k == 0, 1, t3reg[t3v[k]]]];
t3can[w_List] := Map[If[NumericQ[#] && ! Element[#, Rationals], Expand[#], #] &, w];
t3Series[a_Integer, al_, b_Integer, be_, rho_, facs_List, key_String, K_Integer] := Module[{na = Max[0, -a], nb = Max[0, -b], Kx = K + 2,
    pf, ser, h0, hA, qB, p0, p1, bet, res, Lx, Ls, L1, Hs, Ps, Qs, Xh, Xp, remH, remP, pcs, ih},
   If[a < -1 || b < -1, Throw["t3Series: endpoint power below -1"]];
   If[(na > 0 && al === 0) || (nb > 0 && (be === 0 || be === 1)), Throw["t3Series: unregulated endpoint"]];
   ser[ex_] := Normal[Series[ex, {eps, 0, Kx}]];
   pf = rho Product[(1 - x/f[[1]])^(f[[2]] eps), {f, facs}];
   h0 = If[na > 0, ser[(pf /. x -> 0) Sum[eps^k t3H0[key, k], {k, 0, K + 1}]], 0];
   hA = If[nb > 0, ser[(pf /. x -> 1) t3HA1[key]], 0];
   qB = If[nb > 0, ser[(pf /. x -> 1) Sum[eps^k t3HB1[key, k], {k, 0, K + 1}]], 0];
   {p0, p1} = Which[na > 0 && nb > 0, {h0 - qB, hA - h0 + qB}, na > 0, {h0, 0}, nb > 0, {hA, 0}, True, {0, 0}];
   bet = Expand[ser[p0 Beta[a + 1 + al eps, b + 1 + be eps] + p1 Beta[a + 2 + al eps, b + 1 + be eps] +
       If[nb > 0, qB Beta[a + 1 + al eps, b + 1 + (be - 1) eps], 0]]];
   res = Table[<|{} -> Coefficient[bet, eps, k]|>, {k, -2, K}];
   Lx = Select[<|{0} -> al, {1} -> be|>, # =!= 0 &]; Ls = Merge[Table[{f[[1]]} -> f[[2]], {f, facs}], Total]; L1 = <|{1} -> -1|>;
   Hs = Table[If[key === "u", t3u[k], t3v[k]], {k, 0, K}];
   Ps = Table[Expand[Coefficient[p0 + p1 x, eps, k]], {k, 0, K}]; Qs = Table[Coefficient[qB, eps, k], {k, 0, K}];
   Xh = Table[Merge[Join[{<||>}, Table[gmul[expLb[Ls, i], Hs[[j - i + 1]]], {i, 0, j}]], Total], {j, 0, K}];
   Xp = Table[Merge[Join[{<|{} -> -Ps[[j + 1]]|>}, Table[(-Qs[[j - i + 1]] #) & /@ expLb[L1, i], {i, 0, j}]], Total], {j, 0, K}];
   pcs = DeleteCases[apartT[x^a (1 - x)^b rho], {"poly", 0, _}];
   ih[w_, c_] := Merge[Join[{<||>}, (c #) & /@ (intT[#, w] & /@ pcs)], Total];
   Do[remH = gclean[Merge[Join[{<||>}, Table[gmul[expLb[Lx, i], Xh[[k - i + 1]]], {i, 0, k}]], Total]];
    remP = gclean[Merge[Join[{<||>}, Table[gmul[expLb[Lx, i], Xp[[k - i + 1]]], {i, 0, k}]], Total]];
    res[[k + 3]] = Merge[{res[[k + 3]], Merge[Join[{<||>}, KeyValueMap[ih, remH]], Total],
       Merge[Join[{<||>}, KeyValueMap[Function[{w, c}, intW[x^a (1 - x)^b c, w]], remP]], Total]}, Total], {k, 0, K}];
   Table[gclean[Merge[Join[{<||>}, KeyValueMap[<|t3can[#1] -> #2|> &, r]], Total]], {r, res}]];
(* one-loop triangle IBP (as x123): F[a1,a2,a3] -> {F110, F011, F101, F111} with symbolic t3m1, t3m2, t3m3 *)
t3mkRed[] := Module[{d = 4 - 2 eps, q1q12, vdD, div, mulD, ibp, zeroF, seeds, eqs, ints, wt, ord, mat, rr, nm, mas = {TI[1, 1, 0], TI[0, 1, 1], TI[1, 0, 1], TI[1, 1, 1]}},
   q1q12 = (t3m1 + t3m3 - t3m2)/2;
   vdD["k", 1] = 2 tdd1; vdD["k", 2] = tdd1 + tdd2 - t3m1; vdD["k", 3] = tdd1 + tdd3 - t3m3;
   vdD["q1", 1] = tdd2 - tdd1 - t3m1; vdD["q1", 2] = tdd2 - tdd1 + t3m1; vdD["q1", 3] = tdd2 - tdd1 + t3m3 - t3m2;
   vdD["q12", 1] = tdd3 - tdd1 - t3m3; vdD["q12", 2] = tdd3 - tdd1 + t3m1 - t3m2; vdD["q12", 3] = tdd3 - tdd1 + t3m3;
   div["k"] = d; div["q1"] = 0; div["q12"] = 0;
   mulD[ex_, a_List] := With[{c = CoefficientRules[Expand[ex], {tdd1, tdd2, tdd3}]}, Total[Table[r[[2]] TI @@ (a - r[[1]]), {r, c}]]];
   ibp[v_, a_List] := div[v] TI @@ a - Sum[If[a[[i]] == 0, 0, a[[i]] mulD[vdD[v, i], a + UnitVector[3, i]]], {i, 3}];
   zeroF[TI[a1_, a2_, a3_]] := (a1 <= 0 && a2 <= 0) || (a2 <= 0 && a3 <= 0) || (a1 <= 0 && a3 <= 0);
   seeds = Select[Tuples[Range[-1, 2], 3], Total[Select[#, Positive]] <= 5 && Total[Select[#, Negative]] >= -2 && ! zeroF[TI @@ #] &];
   eqs = DeleteCases[Flatten[Table[ibp[v, a], {v, {"k", "q1", "q12"}}, {a, seeds}]] /. f_TI :> If[zeroF[f], 0, f], 0];
   ints = Union[Cases[eqs, _TI, Infinity]];
   wt[TI[a__]] := {Count[{a}, y_ /; y > 0], Total[Select[{a}, # > 0 &]], Total[-Select[{a}, # < 0 &]], {a}};
   ord = Join[Reverse[SortBy[Complement[ints, mas], wt]], mas];
   mat = Normal[CoefficientArrays[eqs, ord][[2]]];
   rr = RowReduce[mat, ZeroTest -> (Together[#] === 0 &)]; nm = Length[ord] - 4; t3RedT = Association[];
   Do[With[{piv = FirstPosition[row, y_ /; Together[y] =!= 0, {0}, {1}, Heads -> False][[1]]},
     If[piv > 0 && piv <= nm && AllTrue[Delete[row[[1 ;; nm]], piv], Together[#] === 0 &],
      t3RedT[List @@ ord[[piv]]] = -Together[row[[nm + 1 ;;]]/row[[piv]]]]], {row, rr}];
   Do[t3RedT[List @@ mas[[i]]] = UnitVector[4, i], {i, 4}]];
t3red[a_List] := (If[! ValueQ[t3RedT], t3mkRed[]]; Lookup[t3RedT, Key[a], None]);
(* coefficient c(x, eps) -> {{q(eps), phi(x)}, ...} *)
t3split[c_] := Module[{ap = Apart[Together[c], x], lst},
   lst = If[Head[ap] === Plus, List @@ ap, {ap}];
   KeyValueMap[{#2, #1} &, GroupBy[Table[With[{xp = Times @@ Select[If[Head[tm] === Times, List @@ tm, {tm}], ! FreeQ[#, x] &]},
        xp -> Together[tm/xp]], {tm, lst}], First -> Last, Total]]];
t3val[r_, p_] := With[{rr = Together[r /. x -> p + yv]}, Exponent[Expand[Numerator[rr]], yv, Min] - Exponent[Expand[Denominator[rr]], yv, Min]];
(* x-integrand x^(A + al eps)(1-x)^(B + be eps) phi(x) [1/(z - zb)] dx  ->  t-integrand data {A', al, B', be, rho~, facs, const} *)
t3term[A_, al_, B_, be_, phi_, isT_] := Module[{rho, k0, k1},
   rho = Together[(1 + x)^A (7 + x)^B (7 - 5 x)^(-A - B) (phi /. x -> x (1 + x)/(7 - 5 x)) (7 + 14 x - 5 x^2)/(7 - 5 x)^2 If[isT, 2 (7 - 5 x)/(7 + 14 x - 5 x^2), 1]];
   k0 = t3val[rho, 0]; k1 = t3val[rho, 1];
   {A + k0, al, B + k1, be, Together[rho/(x^k0 (1 - x)^k1)], DeleteCases[{{-1, al}, {-7, be}, {7/5, -(al + be)}}, {_, 0}], 7^(-al eps)}];
tri3Spec[idx_, iA_, iB_, hd_, tr_] := Module[{aA = idx[[iA]], aB = idx[[iB]], legs, Ex, mir, lp, ps, aT, ea, eb, R = 1, pre, okb = True, cf, mst, cfi, terms = {}},
   legs = {{hd[[1, 1]] - hd[[2, 1]], hd[[1, 2]] - hd[[2, 2]]}, {hd[[2, 1]] - hd[[3, 1]], hd[[2, 2]] - hd[[3, 2]]}, {hd[[3, 1]] - hd[[1, 1]], hd[[3, 2]] - hd[[1, 2]]}};
   Ex = Table[Expand[-sq[v[[1]], 0] + x (-sq[v[[1]], -v[[2]]] + sq[v[[1]], 0])], {v, legs}];
   mir = Which[Sort[Ex] === Sort[Expand[{1, -3 x, 1/2 - x/2}]], False, Sort[Ex] === Sort[Expand[{1, -3 + 3 x, x/2}]], True,
     True, AppendTo[whyNone, "class -1: three-mass triangle of unknown type"]; Return[Null, Module]];
   If[mir, Ex = Expand[Ex /. x -> 1 - x]];
   lp = {{1, 2}, {2, 3}, {3, 1}};
   ps = lp[[Position[Ex, #, {1}][[1, 1]]]] & /@ Expand[{1, -3 x, 1/2 - x/2}];       (* hard lines of the legs m1, m2, m3 *)
   aT = hd[[{First[Intersection[ps[[1]], ps[[3]]]], First[Intersection[ps[[1]], ps[[2]]]], First[Intersection[ps[[2]], ps[[3]]]]}, 3]];
   cf = t3red[aT];
   If[cf === None, AppendTo[whyNone, "class -1: three-mass triangle: indices " <> ToString[aT] <> " outside the IBP table"]; Return[Null, Module]];
   ea = 1 - aA; eb = 1 - aB; If[mir, {ea, eb} = {eb, ea}];
   pre = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]);
   Do[With[{e0m = -sq[t[[1]], 0], e1m = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{e0 = If[mir, e0m + e1m, e0m], e1 = If[mir, -e1m, e1m]},
      With[{r = specLin[e0, e1, -t[[3]]]}, If[(e0 == 0 && e1 == 0) || (t[[3]] > 0 && e0 (e0 + e1) < 0), okb = False];
       ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]]], {t, tr}];
   If[! okb, AppendTo[whyNone, "class -1: three-mass triangle: tree vanishes inside (0,1)"]; Return[Null, Module]];
   cf = Together[cf /. {t3m1 -> 1, t3m2 -> -3 x, t3m3 -> 1/2 - x/2}];
   mst = {{Gamma[eps] Gamma[1 - eps]^2/Gamma[2 - 2 eps], 0, 0, "1"}, {Gamma[eps] Gamma[1 - eps]^2/Gamma[2 - 2 eps] Exp[I Pi eps] 3^-eps, -1, 0, "1"},
     {Gamma[eps] Gamma[1 - eps]^2/Gamma[2 - 2 eps] 2^eps, 0, -1, "1"}, {Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps]/eps^2, 0, 0, "u"},
     {Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps]/eps^2 Exp[I Pi eps] 3^-eps, -1, 0, "v"}};
   cfi = Join[cf, {cf[[4]]}];
   Do[If[cfi[[i]] =!= 0, Do[With[{tm = t3term[ea, -1 + mst[[i, 2]], eb, -1 + mst[[i, 3]], q[[2]] R, mst[[i, 4]] =!= "1"]},
        If[Min[tm[[1]], tm[[3]]] < -1 && mst[[i, 4]] =!= "1", AppendTo[whyNone, "class -1: three-mass triangle: endpoint power below -1"]; Return[Null, Module]];
        AppendTo[terms, {pre mst[[i, 1]] q[[1]] tm[[7]], If[mst[[i, 4]] === "1", Take[tm, 6], Join[{"t3"}, Take[tm, 6], {mst[[i, 4]]}]]}]], {q, t3split[cfi[[i]]]}]], {i, 5}];
   <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> terms, "tri3" -> If[mir, "T_B", "T_A"]|>];
