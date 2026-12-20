(* eps_expansion_one_fold.m (2026-12-06; step 4 production, notes items 74(b), 167(i)): eps-expansion of one-fold region integrals
     I(eps) = Int_0^1 dx x^(a + al eps) (1 - x)^(b + be eps) R(x) Prod_t (1 - x/s_t)^(g_t eps),   a, b integers, s_t outside [0,1],
   as linear combinations of GPLs G(w;1) with letters 0, 1, s_t (regularized: G(1,...;1) and G(...,0;1) by shuffle, G(1;1) = G(0;1) = 0).
   (1) endpoint singularities (a <= -1 or b <= -1): Hermite polynomial P(x) matching h = R Prod(...) to orders -a-1 at 0 and -b-1 at 1;
       Int x^(a+al eps)(1-x)^(b+be eps) x^j = Beta(a+j+1+al eps, b+1+be eps) exactly;
   (2) remainder convergent: expand in eps, log x = G(0;x), log(1-x) = G(1;x), log(1-x/s) = G(s;x), products by shuffle;
   (3) Int_0^1 rho(x) G(w;x): partial fractions; c/(x-s) -> G(s,w;1); c x^m and c/(x-s)^k (k >= 2) by parts (boundary terms in analytic
       regularization: 0 at a singular endpoint);  every piece regularized the same way, the sum is the convergent integral.
   Output: list over eps orders -2..K (position k + 3) of Associations word -> coefficient ({} = constant).  gplNum evaluates numerically (word ODE). *)
shf[{}, v_] := <|v -> 1|>; shf[u_, {}] := <|u -> 1|>;
shf[u_List, v_List] := shf[u, v] = Merge[{KeyMap[Prepend[#, First[u]] &, shf[Rest[u], v]], KeyMap[Prepend[#, First[v]] &, shf[u, Rest[v]]]}, Total];
gmul[p_Association, q_Association] := Merge[Flatten[KeyValueMap[Function[{u, cu}, KeyValueMap[Function[{v, cv},
       KeyValueMap[#1 -> cu cv #2 &, shf[u, v]]], q]], p]], Total];
gclean[p_Association] := Select[Map[Together, p], # =!= 0 &];
(* integrand: Association word -> rho(x) (rational in x) ; integral: Association word -> number *)
apartT[rho_] := Module[{ap = Apart[Together[rho], x], lst},
   lst = If[Head[ap] === Plus, List @@ ap, {ap}];
   Flatten[Function[t, Module[{den = Denominator[Together[t]], k, s},
       If[FreeQ[den, x], Table[{"poly", Coefficient[Expand[t], x, m], m}, {m, 0, Exponent[Expand[t], x]}],
        k = Exponent[den, x]; s = x /. First[Solve[den == 0, x]];
        {{"pole", Together[t (x - s)^k], s, k}}]]] /@ lst, 1]];
intW[rho_, w_List] := Merge[Join[{<||>}, intT[#, w] & /@ DeleteCases[apartT[rho], {"poly", 0, _}]], Total];
intT[{"poly", c_, m_}, w_] := If[w === {}, <|{} -> c/(m + 1)|>,
   Merge[{<|w -> c/(m + 1)|>, (-c/(m + 1)) # & /@ intW[x^(m + 1)/(x - First[w]), Rest[w]]}, Total]];
intT[{"pole", c_, s_, 1}, w_] := <|Prepend[w, s] -> c|>;
intT[{"pole", c_, s_, k_}, w_] := Module[{F1 = If[s === 1, 0, (1 - s)^(1 - k)/(1 - k)], F0 = If[s === 0, 0, (-s)^(1 - k)/(1 - k)]},
   If[w === {}, <|{} -> c (F1 - F0)|>,
    Merge[{<|w -> c F1|>, (-c/(1 - k)) # & /@ intW[(x - s)^(1 - k)/(x - First[w]), Rest[w]]}, Total]]];
(* eps-series of I to order K *)
eulerSeries[a_Integer, al_, b_Integer, be_, R_, facs_List, K_Integer] := Module[{na = Max[0, -a], nb = Max[0, -b], h, P, pc, cond, sol,
    Lx, Ls, ser, bet, res, PK, expL, rem},
   h = R Product[(1 - x/f[[1]])^(f[[2]] eps), {f, facs}];
   (* Hermite polynomial of degree na + nb - 1 *)
   P = If[na + nb == 0, 0, Sum[pc[j] x^j, {j, 0, na + nb - 1}]];
   If[na + nb > 0,
    cond = Join[Table[(D[P, {x, j}] /. x -> 0) == (D[h, {x, j}] /. x -> 0), {j, 0, na - 1}], Table[(D[P, {x, j}] /. x -> 1) == (D[h, {x, j}] /. x -> 1), {j, 0, nb - 1}]];
    sol = First[Solve[cond, Table[pc[j], {j, 0, na + nb - 1}]]]; P = P /. sol];
   (* exact subtraction terms *)
   bet = If[na + nb == 0, 0, Sum[Coefficient[P, x, j] Beta[a + j + 1 + al eps, b + 1 + be eps], {j, 0, na + nb - 1}]];
   (* orders -2 .. K (Beta terms can have 1/eps poles), stored at position k + 3 *)
   res = Table[<|{} -> SeriesCoefficient[bet, {eps, 0, k}]|>, {k, -2, K}];
   (* remainder: x^a (1-x)^b exp(eps(al G0 + be G1)) (R exp(eps Sum g G(s)) - P) *)
   Lx = <|{0} -> al, {1} -> be|>; Ls = Merge[Table[{f[[1]]} -> f[[2]], {f, facs}], Total];
   expL[L_, k_] := If[k == 0, <|{} -> 1|>, (1/k) # & /@ gmul[expL[L, k - 1], L]];
   PK = Table[Expand[SeriesCoefficient[P, {eps, 0, j}]], {j, 0, K}];
   Do[rem = Merge[Flatten[Table[With[{ex = expL[Lx, i], hs = Merge[{(R #) & /@ expL[Ls, k - i], <|{} -> -PK[[k - i + 1]]|>}, Total]},
          Normal[gmul[ex, hs]]], {i, 0, k}]], Total];
    rem = gclean[Map[x^a (1 - x)^b # &, rem]];
    res[[k + 3]] = Merge[{res[[k + 3]], Merge[KeyValueMap[Function[{w, rho}, intW[rho, w]], rem], Total]}, Total], {k, 0, K}];
   gclean /@ res];
(* regularization of G(w;1): no leading 1 (divergent at the upper end), no trailing 0 *)
regG[w_List] := regG[w] = Which[w === {}, <|{} -> 1|>, AllTrue[w, # === 1 &] || AllTrue[w, # === 0 &], <||>,
    Last[w] === 0, Module[{k = LengthWhile[Reverse[w], # === 0 &], u}, u = Drop[w, -k];
     (* G(u)G(0^k) = sum of shuffles; G(0^k;1) = 0 *)
     Merge[KeyValueMap[Function[{s, c}, If[s === w, Nothing, (-c) # & /@ regG[s]]], shf[u, ConstantArray[0, k]]], Total]],
    First[w] === 1, Module[{k = LengthWhile[w, # === 1 &], u}, u = Drop[w, k];
     Merge[KeyValueMap[Function[{s, c}, If[s === w, Nothing, (-c) # & /@ regG[s]]], shf[ConstantArray[1, k], u]], Total]],
    True, <|w -> 1|>];
(* numerical values of convergent words at argument 1 by the word ODE (as x103) *)
gplNum[p_Association] := Module[{q, need, allw, L, idx, lk, rk, lets, dlf, rhsF, vend, val},
   q = gclean[Merge[KeyValueMap[Function[{w, c}, c # & /@ regG[w]], p], Total]];
   need = DeleteCases[Keys[q], {}];
   If[need === {}, Return[N[Lookup[q, Key[{}], 0], 30]]];
   allw = Union[Flatten[Table[Drop[w, j], {w, need}, {j, 0, Length[w] - 1}], 1]]; L = Length[allw]; idx = Association[Thread[allw -> Range[L]]];
   lets = Union[First /@ allw]; lk = Table[First[Flatten[Position[lets, First[w]]]], {w, allw}];
   rk = Table[If[Length[w] == 1, 0, idx[Rest[w]]], {w, allw}];
   rhsF[t_?NumericQ, vv_?VectorQ] := Table[(If[rk[[i]] == 0, 1, vv[[rk[[i]]]]])/(t - lets[[lk[[i]]]]), {i, L}];
   vend = NDSolveValue[{vv'[t] == rhsF[t, vv[t]], vv[10^-30] == Table[If[MatchQ[allw[[i]], {___, 0}], 0, 0], {i, L}]}, vv[1 - 10^-22], {t, 10^-30, 1 - 10^-22},
     WorkingPrecision -> 32, PrecisionGoal -> 22, AccuracyGoal -> 26, MaxSteps -> 10^6, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   val = Lookup[q, Key[{}], 0] + Sum[q[need[[j]]] vend[[idx[need[[j]]]]], {j, Length[need]}];
   N[val, 25]];
