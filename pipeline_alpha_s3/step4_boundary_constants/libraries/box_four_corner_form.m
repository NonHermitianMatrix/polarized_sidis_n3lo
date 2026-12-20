(* box_four_corner_form.m = x244d + the word integrals of each corner group in parallel (one ParallelMap over the distinct words), with stamps.
   x244d_box1c.m = x244c + corners vanishing at u = 1 mirrored to y = 1 - u (their group has its own twist and rational factor),
   so the Li_j words of that group carry no log(1 - u); a corner group is labelled {vanishes at the lower end, mirrored}.
   box_four_corner_form_v1.m = x244b + corners vanishing at an endpoint as exact twists (corner groups, each with its eps^-1 term), endpoint
   residues with log powers: Int_0 y^(-1 + a eps) log^j y = (-1)^j j!/(a eps)^(j+1); f infinite at an endpoint refused.
   x244b_box1c.m = x244_box1c.m + identically vanishing corners dropped (F(0) = 0 in dimensional regularisation: the l0 = 0 branch of boxClass1).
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
   log terms in an endpoint residue.  Load after region_hard_box_collinear.m and eps_expansion_one_fold_endpoints.m. *)
(* word integrals of the basis {x^m, (x - s)^-k} memoized (notes item 242(ad)): intT is linear in its coefficient c, so
   Int_0^1 c b(x) G(w;x) dx = c U[b, w] with U computed once per basis element and word suffix (gpl_int's recursion re-derived every suffix,
   Apart at each level: ~2^length per word); apartT memoized likewise.  Same results, all evaluators. *)
If[! ValueQ[intMemo], intMemo = True;
  DownValues[intTraw] = DownValues[intT] /. intT -> intTraw; Clear[intT];
  intT[{"poly", c_, m_}, w_] := If[c === 0, <||>, (c #) & /@ intTU[{"poly", 1, m}, w]];
  intT[{"pole", c_, s_, k_}, w_] := If[c === 0, <||>, (c #) & /@ intTU[{"pole", 1, s, k}, w]];
  intTU[t_, w_] := intTU[t, w] = intTraw[t, w];
  DownValues[apartTraw] = DownValues[apartT] /. apartT -> apartTraw; Clear[apartT];
  apartT[rho_] := apartT[rho] = apartTraw[rho]];
(* boxClass1 of region_hard_box_collinear.m with the box data: "box1" -> {S, T, M, E23, ea, eb, R, pre} *)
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
b1Int[S_, T_, M_, E23_, ea_, eb_, R_, Kx_] := Module[{d1, G, cor, grp = <||>, nmax = Kx + 2, rr, out = <||>},
   d1 = Expand[E23 + M - S - T]; G = Expand[M E23 - S T];
   If[d1 === 0, Throw["d1 = 0"]]; If[G === 0, Throw["G = 0"]];
   If[! AllTrue[FactorList[G][[All, 1]], Exponent[#, uu] <= 1 &], Throw["G not split over Q: " <> ToString[InputForm[G]]]];
   If[b1in01[G], Throw["G vanishes inside (0,1)"]];
   cor = {{S, 1}, {E23, -1}, {M, -1}, {T, 1}};
   Do[Module[{L = Expand[c[[1]]], sg = c[[2]], f, f0, p0, p1, lw, Li, ex, g, bl, mir},
      If[L === 0, Continue[]];                                         (* massless corner: L^(-eps) F at L = 0 vanishes (scaleless) *)
      If[b1in01[L], Throw["corner vanishes inside (0,1)"]];
      If[b1in01[Expand[G - L d1]], Throw["Q vanishes inside (0,1)"]];
      f = Together[L d1/G];
      If[(Denominator[f] /. uu -> 0) === 0 || (Denominator[f] /. uu -> 1) === 0, Throw["f infinite at an endpoint"]];
      (* a corner vanishing at u = 1 is taken in y = 1 - u (mirror): there f = O(y) and Li_j(f) is a power series at y = 0, while its words in u
         carry log^k(1 - u) that cancel only through shuffle relations *)
      mir = Boole[(L /. uu -> 0) =!= 0 && Expand[L /. uu -> 1] === 0];
      If[mir == 1, L = Expand[L /. uu -> 1 - uu]; f = Together[f /. uu -> 1 - uu]; Print["box1: corner ", InputForm[c[[1]]], " mirrored"]];
      f0 = Together[f /. uu -> 0]; If[f0 === 1, Throw["f = 1 at u = 0"]];
      p0 = L /. uu -> 0; p1 = Coefficient[L, uu];
      (* a corner vanishing at the lower endpoint is a twist there: L^-eps = (p1 - i0)^-eps u^-eps, kept exact *)
      g = {Boole[p0 === 0], mir};
      lw = If[g[[1]] == 1, <|{} -> b1log0[p1]|>, Merge[{<|{} -> b1log0[p0]|>, If[p1 === 0, <||>, <|{canonL[-p0/p1]} -> 1|>]}, Total]];
      Li[1] = Merge[Join[{<|{} -> b1Li[1, f0]|>}, If[FreeQ[f, uu], {}, (<|{#[[1]]} -> -#[[2]]|>) & /@ dlogR[1 - f]]], Total];
      Do[Li[j] = Merge[Join[{<|{} -> b1Li[j, f0]|>}, If[FreeQ[f, uu], {},
           Flatten[Table[KeyValueMap[<|Prepend[#1, r[[1]]] -> r[[2]] #2|> &, Li[j - 1]], {r, dlogR[f]}]]]], Total], {j, 2, nmax + 1}];
      ex[m_] := expLb[(-1) # & /@ lw, m];
      bl = Lookup[grp, Key[g], Table[<||>, {nmax + 2}]];                (* n = -1 .. nmax at position n + 2 *)
      Do[bl[[n + 2]] = Merge[{bl[[n + 2]], sg # & /@ Merge[Join[{ex[n + 1]}, Table[(-1) # & /@ gmul[ex[n + 1 - j], Li[j]], {j, 1, n + 1}]], Total]}, Total],
       {n, -1, nmax}];
      grp[g] = bl], {c, cor}];
   rr = Together[R/G /. uu -> x];
   KeyValueMap[Function[{g, bl0}, Module[{bl = gclean[Map[Expand, #]] & /@ bl0, a0, a1, Lo, iw, lo, rho, prods},
      (* g = {corners vanish at the lower endpoint, mirrored}: twists u^(ea - eps) (1-u)^(eb - eps), one more -eps at the lower end *)
      If[g[[2]] == 1, rho = x^eb (1 - x)^ea Together[rr /. x -> 1 - x]; a0 = -2; a1 = -1,
       rho = x^ea (1 - x)^eb rr; a0 = -1 - g[[1]]; a1 = -1];
      Lo = <|{0} -> a0, {1} -> a1|>;
      iw[w_] := iw[w] = intW[rho, w];
      (* x244e: the integrand words of all orders first, then Int_0^1 rho G(w;x) dx for every distinct word in parallel (intW is linear and
         independent per word), then the same assembly from the filled memo *)
      prods = Table[gclean[gmul[expLb[Lo, i], bl[[k - i + 2]]]], {k, -1, Kx}, {i, 0, k + 1}];
      With[{ws = Union @@ (Keys /@ Flatten[prods]), nk = b1K[]}, stamp["   box1 group ", InputForm[g], ": ", Length[ws], " distinct integrand words, ", nk, " subkernels"];
       If[nk > 0 && Length[ws] >= 100,
        If[Length[Kernels[]] == 0, LaunchKernels[nk]]; DistributeDefinitions[intW];
        With[{r = rho}, With[{vals = ParallelMap[intW[r, #] &, ws, Method -> "FinestGrained"]}, Do[iw[ws[[q]]] = vals[[q]], {q, Length[ws]}]]]];
       stamp["   box1 group ", InputForm[g], ": word integrals done"]];
      Do[out[k] = gclean[Merge[Join[{Lookup[out, k, <||>]}, Flatten[Table[KeyValueMap[Function[{w, c}, c # & /@ iw[w]], prods[[k + 2, i + 1]]],
             {i, 0, k + 1}]]], Total]], {k, -1, Kx}];
      stamp["   box1 group ", InputForm[g], ": assembled"];
      (* endpoint terms: Int_0 y^(-1 + a eps) log^j y g = (-1)^j j!/(a eps)^(j+1) g(0); the finite-part scheme gives 0 for them *)
      Do[lo = lowOrdX[rho, e]; If[lo <= -1, Module[{P = -lo - 1, a = {a0, a1}[[e + 1]], Lend = If[e === 0, <|{1} -> a1|>, <|{0} -> a0|>]},
          Do[With[{rl = Flatten[Table[KeyValueMap[{#1, #2} &, b1resL[rho, gclean[gmul[expLb[Lend, i], bl[[m - i + 2]]]], e, P]], {i, 0, m + 1}], 1]},
             Do[With[{wa = Merge[Join[{<||>}, Cases[rl, {j, w_} :> w]], Total]}, If[m - 1 - j <= Kx && wa =!= <||>,
                out[m - 1 - j] = gclean[Merge[{Lookup[out, m - 1 - j, <||>], ((-1)^j j!/a^(j + 1)) # & /@ wa}, Total]]]], {j, Union[rl[[All, 1]]]}]],
           {m, -1, nmax}]]], {e, 0, 1}]]], grp];
   KeySort[Select[out, # =!= <||> &]]];
b1K[] := Max[0, With[{c = Environment["SLURM_CPUS_PER_TASK"]}, If[StringQ[c], ToExpression[c], 1]] - 1];   (* x244e: subkernels for the word integrals *)
(* residue with logs: Association j -> (words of the coefficient of eta^-1 LL^j) *)
b1resL[rat_, wd_Association, s_, P_] := Module[{rs, ws, v, gws, jm},
   rs = Normal[Series[rat /. x -> If[s === 0, eta, 1 - eta], {eta, 0, -1}]];
   ws = Total[KeyValueMap[#2 If[s === 0, serAt0[#1, P], serAt1[#1, P]] &, wd]];
   v = Expand[Coefficient[Expand[rs ws], eta, -1]] /. GW[{}] -> 1;
   jm = Exponent[v, LL]; If[jm > 1, Throw["log power " <> ToString[jm] <> " in the endpoint residue at " <> ToString[s]]];
   Association[Table[With[{vj = Coefficient[v, LL, j]}, With[{gws = Union[Cases[{vj}, GW[_], Infinity]]},
       j -> gclean[Association[Join[{{} -> (vj /. GW[_] -> 0)}, Table[q[[1]] -> Coefficient[vj, q], {q, gws}]]]]]], {j, 0, Max[jm, 0]}]]];
lowOrdX[r_, s_] := With[{sr = Series[r /. x -> If[s === 0, eta, 1 - eta], {eta, 0, 1}]}, If[Head[sr] === SeriesData, sr[[4]]/sr[[6]], 0]];
