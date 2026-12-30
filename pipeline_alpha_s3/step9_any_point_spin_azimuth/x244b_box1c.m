(* x244b_box1c.m = x244_box1c.m + identically vanishing corners dropped (F(0) = 0 in dimensional regularisation: the l0 = 0 branch of boxClass1).
   x244_box1c.m (2026-12-14, notes item 242(ad)): class -1 rows with a hard two-mass-easy box (x111_box1b: two "2fe" terms) in closed form.
   The two Euler terms [L1^(-1-eps) - L2^(-1-eps)]/D, L1 = E23 + (S - E23) b, L2 = T + (M - T) b, D = L2 - L1 = d0 + d1 b, share the point
   Ls = L1(bs) = L2(bs) (D(bs) = 0), so  Int_0^1 db L^(-1-eps)/D = (1/d1) Int dL L^(-1-eps)/(L - Ls)  and
   Int dL L^(-1-eps)/(L - Ls) = L^(-eps) 2F1(1,-eps;1-eps;L/Ls)/(eps Ls),   2F1(1,-eps;1-eps;f) = 1 - Sum_(j>=1) eps^j Li_j(f).  With d1 Ls = G:
     B(u) = (1/(eps G)) Sum_c sig_c (L_c - i0)^(-eps) [1 - Sum_j eps^j Li_j(L_c/Ls)],  (L_c, sig_c) = (S,+1), (E23,-1), (M,-1), (T,+1),
     G = M E23 - S T,  d1 = E23 + M - S - T  (the four-corner form of the two-mass-easy box; the eps^-1 term cancels, Sum sig_c = 0).
   Words in u (corners linear): log(L_c - i0) = log(L_c(0) - i0) + G(r_c;u);  Li_1(f) = Li_1(f(0)) - Int dlog(1 - f);
   Li_j(f) = Li_j(f(0)) + Int Li_(j-1)(f) dlog f;  f(0) > 1 taken at f(0) + i0 (both corners of a path lie on one side of f = 1, the pair is
   side independent).  Row = nrm pre Int_0^1 du u^(ea - eps) (1-u)^(eb - eps) R B: intW (finite-part scheme) + endpoint terms -Res/eps.
   Refused (old 2fe path): d1 = 0, G = 0, G not split over Q, zeros of G, Q_c = G - L_c d1 or L_c inside (0,1), f infinite or 1 at u = 0,
   log terms in an endpoint residue.  Load after x111_box1b.m and gpl_intc.m. *)
(* boxClass1 of x111_box1b.m with the box data: "box1" -> {S, T, M, E23, ea, eb, R, pre} *)
boxClass1[idx_, iA_, iB_, hd_, tr_] := Module[{aA = idx[[iA]], aB = idx[[iB]], ea, eb, R = 1, pre, ok = True, Ef, res = $Failed},
   ea = 1 - aA; eb = 1 - aB;
   pre = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]) Gamma[1 + eps] Gamma[-eps]^2/Gamma[-2 eps];
   Do[With[{e0 = -sq[t[[1]], 0], e1 = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{r = specLin[e0, e1, -t[[3]]]},
      If[(e0 == 0 && e1 == 0) || (t[[3]] > 0 && e0 (e0 + e1) < 0), ok = False]; ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]], {t, tr}];
   If[! ok, AppendTo[whyNone, "class -1 box: tree vanishes inside (0,1)"]; Return[Null, Module]];
   R = Together[R /. x -> uu];
   Ef[i_, j_] := Expand[-sq[hd[[i, 1]] - hd[[j, 1]], 0] + (-sq[hd[[i, 1]] - hd[[j, 1]], -(hd[[i, 2]] - hd[[j, 2]])] + sq[hd[[i, 1]] - hd[[j, 1]], 0]) uu];
   Do[If[res === $Failed, With[{P = pm}, If[Ef[P[[1]], P[[2]]] === 0 && Ef[P[[3]], P[[4]]] === 0,
       Module[{S = Ef[P[[1]], P[[3]]], T = Ef[P[[2]], P[[4]]], M = Ef[P[[1]], P[[4]]], E23 = Ef[P[[2]], P[[3]]], Dd, terms = {}, good = True, z1 = False},
        Dd = Expand[(T - E23) + (M - S - T + E23) x];
        With[{cd = corners2[Dd]}, If[cd == 0 || ! noInfInside[Coefficient[Dd, x]], good = False]; z1 = (cd == 2)];
        Do[If[good, Module[{L = Expand[{E23 + (S - E23) x, T + (M - T) x}[[q]]], l0, l1, lo, inA = {0, 0, 0, 0}, Rt, fT = {}, cf, zt = False},
            l0 = L /. x -> 0; l1 = Coefficient[L, x];
            Which[l0 === 0, lo = linOut[l1 /. uu -> 0, Coefficient[l1, uu]]; inA = {-1, -1, 0, 0}; Rt = 1,
             Expand[l0 + l1] === 0, lo = linOut[l0 /. uu -> 0, Coefficient[l0, uu]]; inA = {0, 0, -1, -1}; Rt = 1,
             l1 === 0, lo = linOut[l0 /. uu -> 0, Coefficient[l0, uu]]; Rt = 1,
             corners2[L] > 0 && noInfInside[l1], lo = linOut[l0 /. uu -> 0, Coefficient[l0, uu]]; Rt = 1/(1 + l1 x/l0); fT = {{Together[-l0/l1], -1}};
              If[corners2[L] == 2, zt = True],
             True, lo = $Failed];
            If[lo =!= $Failed && (z1 || zt) && eb + lo[[2, 3]] < 0, lo = $Failed];   (* zero at u = 1 with an outer pole there *)
            If[lo === $Failed, good = False,
             cf = {1, -1}[[q]] pre lo[[1]];
             AppendTo[terms, {cf, {"2fe", {ea + lo[[2, 1]], -1 + lo[[2, 2]], eb + lo[[2, 3]], -1 + lo[[2, 4]], Together[R lo[[3]]/(Dd /. x -> 0)], lo[[4]]},
                Join[inA, {Together[Rt/(1 + Coefficient[Dd, x] x/(Dd /. x -> 0))], fT}]}}]]]], {q, 2}];
        If[good && AllTrue[terms, #[[2, 2, 1]] >= -1 && #[[2, 2, 3]] >= -1 && ! (#[[2, 2, 1]] == -1 && #[[2, 2, 3]] == -1) &],
         res = <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> terms, "box1" -> {S, T, M, E23, ea, eb, R, pre}|>]]]]], {pm, Permutations[Range[4]]}];
   If[res === $Failed, AppendTo[whyNone, "class -1 box: no admissible labelling"]; Null, res]];

(* top of the 2fe chain: closed form when the spec carries "box1" and both 2fe terms *)
DownValues[specRhsB1] = DownValues[specRhs] /. specRhs -> specRhsB1; Clear[specRhs];
b1Stat = <|"closed" -> 0, "old" -> 0|>;
specRhs[sp_, lam_, k_, spv_, K_] := If[KeyExistsQ[sp, "box1"] && Length[sp["terms"]] == 2 && AllTrue[sp["terms"], fe2Q] && ! MemberQ[args, "nob1"],
   With[{r = Catch[b1Rhs[sp, lam, k, spv, K]]}, If[StringQ[r], Print["box1: ", r, " -> 2fe path"]; b1Stat["old"]++; specRhsB1[sp, lam, k, spv, K],
     b1Stat["closed"]++; r]], specRhsB1[sp, lam, k, spv, K]];
b1Rhs[sp_, lam_, k_, spv_, K_] := Module[{S, T, M, E23, ea, eb, R, pre, nrm, kin, iv},
   {S, T, M, E23, ea, eb, R, pre} = sp["box1"];
   nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   kin = Max[0, K - lowOrdS[nrm pre]];
   iv = b1Int[S, T, M, E23, ea, eb, R, kin];
   Normal[Series[nrm pre Total[KeyValueMap[Function[{o, a}, eps^o Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, a]]], iv]], {eps, 0, K}]]];
b1log0[p0_] := Log[Abs[p0]] - I Pi Boole[p0 < 0];                                  (* log(p0 - i0) *)
b1Li[j_, f0_] := Which[f0 === 0, 0, f0 < 1, PolyLog[j, f0],                         (* Li_j(f0 + i0) *)
   True, Expand[-(-1)^j PolyLog[j, 1/f0] - (2 Pi I)^j/j! BernoulliB[j, 1/2 + (Log[f0] - I Pi)/(2 Pi I)]]];
b1in01[p_] := If[FreeQ[p, uu], False, AnyTrue[uu /. Solve[p == 0, uu], Element[#, Reals] && 0 < # < 1 &]];
(* endpoint residue: coefficient of y^-1 (y = u at s = 0, y = 1 - u at s = 1) of rat(x) * words; words as Association; GW -> words *)
b1res[rat_, wd_Association, s_, P_] := Module[{rs, ws, v, gws},
   rs = Normal[Series[rat /. x -> If[s === 0, eta, 1 - eta], {eta, 0, -1}]];
   ws = Total[KeyValueMap[#2 If[s === 0, serAt0[#1, P], serAt1[#1, P]] &, wd]];
   v = Expand[Coefficient[Expand[rs ws], eta, -1]] /. GW[{}] -> 1;
   If[! FreeQ[v, LL], Throw["log terms in the endpoint residue at " <> ToString[s]]];
   gws = Union[Cases[{v}, GW[_], Infinity]];
   gclean[Association[Join[{{} -> (v /. GW[_] -> 0)}, Table[g[[1]] -> Coefficient[v, g], {g, gws}]]]]];
b1Int[S_, T_, M_, E23_, ea_, eb_, R_, Kx_] := Module[{d1, G, cor, bn, nmax = Kx + 1, rr, rho, Lo, iw, out = <||>, lo0, lo1, Lend},
   d1 = Expand[E23 + M - S - T]; G = Expand[M E23 - S T];
   If[d1 === 0, Throw["d1 = 0"]]; If[G === 0, Throw["G = 0"]];
   If[! AllTrue[FactorList[G][[All, 1]], Exponent[#, uu] <= 1 &], Throw["G not split over Q: " <> ToString[InputForm[G]]]];
   If[b1in01[G], Throw["G vanishes inside (0,1)"]];
   cor = {{S, 1}, {E23, -1}, {M, -1}, {T, 1}};
   bn = Table[<||>, {nmax + 1}];
   Do[Module[{L = Expand[c[[1]]], sg = c[[2]], f, f0, p0, p1, lw, Li, ex},
      If[L === 0, Continue[]];                                         (* massless corner: L^(-eps) F at L = 0 vanishes (scaleless) *)
      If[b1in01[L], Throw["corner vanishes inside (0,1)"]];
      If[b1in01[Expand[G - L d1]], Throw["Q vanishes inside (0,1)"]];
      f = Together[L d1/G];
      If[(Denominator[f] /. uu -> 0) === 0, Throw["f infinite at u = 0"]];
      f0 = Together[f /. uu -> 0]; If[f0 === 1, Throw["f = 1 at u = 0"]];
      p0 = L /. uu -> 0; p1 = Coefficient[L, uu]; If[p0 === 0, Throw["corner zero at u = 0"]];
      lw = Merge[{<|{} -> b1log0[p0]|>, If[p1 === 0, <||>, <|{canonL[-p0/p1]} -> 1|>]}, Total];
      Li[1] = Merge[Join[{<|{} -> b1Li[1, f0]|>}, If[FreeQ[f, uu], {}, (<|{#[[1]]} -> -#[[2]]|>) & /@ dlogR[1 - f]]], Total];
      Do[Li[j] = Merge[Join[{<|{} -> b1Li[j, f0]|>}, If[FreeQ[f, uu], {},
           Flatten[Table[KeyValueMap[<|Prepend[#1, r[[1]]] -> r[[2]] #2|> &, Li[j - 1]], {r, dlogR[f]}]]]], Total], {j, 2, nmax + 1}];
      ex[m_] := expLb[(-1) # & /@ lw, m];
      Do[bn[[n + 1]] = Merge[{bn[[n + 1]], sg # & /@ Merge[Join[{ex[n + 1]}, Table[(-1) # & /@ gmul[ex[n + 1 - j], Li[j]], {j, 1, n + 1}]], Total]}, Total],
       {n, 0, nmax}]], {c, cor}];
   bn = gclean[Map[Expand, #]] & /@ bn;
   rr = Together[R/G /. uu -> x]; rho = x^ea (1 - x)^eb rr;
   Lo = <|{0} -> -1, {1} -> -1|>;
   iw[w_] := iw[w] = intW[rho, w];
   Do[out[k] = gclean[Merge[Join[{<||>}, Flatten[Table[KeyValueMap[Function[{w, c}, c # & /@ iw[w]], gclean[gmul[expLb[Lo, i], bn[[k - i + 1]]]]], {i, 0, k}]]], Total]],
    {k, 0, Kx}];
   (* endpoint terms: Int y^(-1 - eps) g = g(0)/(-eps) + finite part *)
   lo0 = lowOrdX[rho, 0]; lo1 = lowOrdX[rho, 1];
   Do[If[{lo0, lo1}[[e + 1]] <= -1, Module[{P = -{lo0, lo1}[[e + 1]] - 1},
       Lend = If[e === 0, <|{1} -> -1|>, <|{0} -> -1|>];             (* the other twist factor at the endpoint *)
       Do[With[{rs = Merge[Join[{<||>}, Table[b1res[rho, gclean[gmul[expLb[Lend, i], bn[[m - i + 1]]]], e, P], {i, 0, m}]], Total]},
          out[m - 1] = gclean[Merge[{Lookup[out, m - 1, <||>], (-1) # & /@ rs}, Total]]], {m, 0, nmax}]]], {e, 0, 1}];
   KeySort[Select[out, # =!= <||> &]]];
lowOrdX[r_, s_] := With[{sr = Series[r /. x -> If[s === 0, eta, 1 - eta], {eta, 0, 1}]}, If[Head[sr] === SeriesData, sr[[4]]/sr[[6]], 0]];
