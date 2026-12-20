(* box_inverted_corner_form.m (2026-12-17, notes item 244(ac)): the class -1 rows with a hard two-mass-easy box whose closed four-corner form (x244e
   b1Int) is refused with "f infinite at an endpoint", i.e. G = M E23 - S T vanishes at u = 0 or u = 1 (the point Ls = G/d1 where the two
   lines L1, L2 meet reaches L = 0 there); they fell back to the two-fold path (F27: > 30 min for one row).
   General type.  B(u) = Int_0^1 db [L1^(-1-eps) - L2^(-1-eps)]/D = (1/d1) Sum_c sig_c Fd(L_c),  Fd(L) = L^(-eps) 2F1(1,-eps;1-eps;L/Ls)/(eps Ls)
   (x244).  The same antiderivative at large L/Ls (connection formula of the 2F1):
     Fd(L) = C + Fi(L),  C = Gamma(1-eps) Gamma(1+eps) (-Ls - i0)^(-eps)/(eps Ls),
     Fi(L) = -(L - i0)^(-eps) (1/Ls) Sum_(j>=0) (-eps)^j Li_(j+1)(Ls/L)      (2F1(1,1+eps;2+eps;g)/(1+eps) = (1/g) Sum_j (-eps)^j Li_(j+1)(g)),
   so with g_c = Ls/L_c = G/(d1 L_c), regular where G vanishes:
     B = (1/G) [ kap Gamma(1-eps) Gamma(1+eps) (-Ls - i0)^(-eps)/eps - Sum_(c: L_c != 0) sig_c (L_c - i0)^(-eps) Sum_(j>=0) (-eps)^j Li_(j+1)(g_c) ].
   Per path (E23 -> S and T -> M; sig = -1, +1 and +1, -1):
     (a) both corners non-zero, of one sign, g < 1 at both: Fi is analytic along the path, C cancels in the pair;
     (b) one corner massless (L = 0 identically: Fd = 0 there) and L/Ls < 0 at its partner: Fd is analytic along the path, the partner
         gives sig_partner (C + Fi): kap = sum of these sig_partner;
     anything else is refused (old path).
   Words: as x244 with f -> g: Li_1(g) = Li_1(g(0)) - Int dlog(1 - g), Li_j(g) = Li_j(g(0)) + Int Li_(j-1)(g) dlog g; a corner is mirrored
   (y = 1 - u) if it vanishes at u = 1 or if g vanishes at u = 1 and not at u = 0 (zero base point: the endpoint residues vanish term by term).
   Groups {corner vanishes at the lower end, mirrored}: twists x^(-(1 + first) eps) (1 - x)^(-eps).  The kap term is an Euler integral:
   (-Ls - i0)^(-eps) = (cc - i0)^(-eps) u^(-m0 eps) (1-u)^(-m1 eps) Prod (1 - u/r)^(-m_r eps) from the linear factors of Ls.
   Check (item 244(ac)): B against the numerical b-integral (mpmath) and the row integral against its numerical value at two small eps.
   Load after box_four_corner_form.m (and region_three_mass_triangle.m for t3val). *)
b1IntInv[S_, T_, M_, E23_, ea_, eb_, R_, Kx_] := Module[{d1, G, cor, kap = 0, grp = <||>, nmax = Kx + 2, rr, out = <||>, sgn},
   d1 = Expand[E23 + M - S - T]; G = Expand[M E23 - S T];
   If[d1 === 0, Throw["d1 = 0"]]; If[G === 0, Throw["G = 0"]];
   If[! AllTrue[FactorList[G][[All, 1]], Exponent[#, uu] <= 1 &], Throw["G not split over Q: " <> ToString[InputForm[G]]]];
   If[b1in01[G], Throw["G vanishes inside (0,1)"]];
   If[b1in01[d1] || (d1 /. uu -> 0) === 0 || (d1 /. uu -> 1) === 0, Throw["inverted form: d1 vanishes on [0,1]"]];
   sgn[e_] := Sign[e /. uu -> 1/2];
   Do[Module[{La = Expand[p[[1, 1]]], Lb = Expand[p[[2, 1]]]},
      Which[La === 0 && Lb === 0, Null,
       La === 0 || Lb === 0, With[{q = If[La === 0, p[[2]], p[[1]]]},
         If[b1in01[Expand[q[[1]]]], Throw["corner vanishes inside (0,1)"]];
         If[sgn[Together[G/(d1 q[[1]])]] >= 0, Throw["inverted form: massless corner with L/Ls > 0 at its partner"]];
         kap += q[[2]]],
       True, If[b1in01[La] || b1in01[Lb], Throw["corner vanishes inside (0,1)"]];
        If[b1in01[Expand[G - La d1]] || b1in01[Expand[G - Lb d1]], Throw["Q vanishes inside (0,1)"]];
        If[sgn[La] != sgn[Lb] || (Together[G/(d1 La)] /. uu -> 1/2) >= 1 || (Together[G/(d1 Lb)] /. uu -> 1/2) >= 1,
         Throw["inverted form: a path crosses 0 < L/Ls <= 1"]]]], {p, {{{E23, -1}, {S, 1}}, {{T, 1}, {M, -1}}}}];
   cor = {{S, 1}, {E23, -1}, {M, -1}, {T, 1}};
   Do[Module[{L = Expand[c[[1]]], sg = c[[2]], g, g0, p0, p1, lw, Li, ex, gk, bl, mir},
      If[L === 0, Continue[]];
      g = Together[G/(d1 L)];
      If[(Denominator[g] /. uu -> 0) === 0 || (Denominator[g] /. uu -> 1) === 0, Throw["inverted form: g infinite at an endpoint"]];
      mir = Boole[((L /. uu -> 0) =!= 0 && Expand[L /. uu -> 1] === 0) || (Together[g /. uu -> 0] =!= 0 && Together[g /. uu -> 1] === 0)];
      If[mir == 1, L = Expand[L /. uu -> 1 - uu]; g = Together[g /. uu -> 1 - uu]];
      g0 = Together[g /. uu -> 0]; If[g0 === 1, Throw["inverted form: g = 1 at the base point"]];
      p0 = L /. uu -> 0; p1 = Coefficient[L, uu];
      gk = {Boole[p0 === 0], mir};
      lw = If[gk[[1]] == 1, <|{} -> b1log0[p1]|>, Merge[{<|{} -> b1log0[p0]|>, If[p1 === 0, <||>, <|{canonL[-p0/p1]} -> 1|>]}, Total]];
      Li[1] = Merge[Join[{<|{} -> b1Li[1, g0]|>}, If[FreeQ[g, uu], {}, (<|{#[[1]]} -> -#[[2]]|>) & /@ dlogR[1 - g]]], Total];
      Do[Li[j] = Merge[Join[{<|{} -> b1Li[j, g0]|>}, If[FreeQ[g, uu], {},
           Flatten[Table[KeyValueMap[<|Prepend[#1, r[[1]]] -> r[[2]] #2|> &, Li[j - 1]], {r, dlogR[g]}]]]], Total], {j, 2, nmax + 1}];
      ex[m_] := expLb[(-1) # & /@ lw, m];
      bl = Lookup[grp, Key[gk], Table[<||>, {nmax + 2}]];                (* n = -1 .. nmax at position n + 2; nothing at n = -1 *)
      Do[bl[[n + 2]] = Merge[{bl[[n + 2]], (-sg) # & /@ Merge[Join[{<||>}, Table[((-1)^j) # & /@ gmul[ex[n - j], Li[j + 1]], {j, 0, n}]], Total]}, Total],
       {n, 0, nmax}];
      grp[gk] = bl], {c, cor}];
   rr = Together[R/G /. uu -> x];
   KeyValueMap[Function[{g, bl0}, Module[{bl = gclean[Map[Expand, #]] & /@ bl0, a0, a1, Lo, iw, lo, rho, prods},
      If[g[[2]] == 1, rho = x^eb (1 - x)^ea Together[rr /. x -> 1 - x], rho = x^ea (1 - x)^eb rr];
      a0 = -1 - g[[1]]; a1 = -1;
      Lo = <|{0} -> a0, {1} -> a1|>;
      iw[w_] := iw[w] = intW[rho, w];
      prods = Table[gclean[gmul[expLb[Lo, i], bl[[k - i + 2]]]], {k, -1, Kx}, {i, 0, k + 1}];
      With[{ws = Union @@ (Keys /@ Flatten[prods]), nk = b1K[]}, stamp["   box1 (inverted) group ", InputForm[g], ": ", Length[ws], " distinct integrand words, ", nk, " subkernels"];
       If[nk > 0 && Length[ws] >= 100,
        If[Length[Kernels[]] == 0, LaunchKernels[nk]]; DistributeDefinitions[intW];
        With[{r = rho}, With[{vals = ParallelMap[intW[r, #] &, ws, Method -> "FinestGrained"]}, Do[iw[ws[[q]]] = vals[[q]], {q, Length[ws]}]]]];
       stamp["   box1 (inverted) group ", InputForm[g], ": word integrals done"]];
      Do[out[k] = gclean[Merge[Join[{Lookup[out, k, <||>]}, Flatten[Table[KeyValueMap[Function[{w, c}, c # & /@ iw[w]], prods[[k + 2, i + 1]]],
             {i, 0, k + 1}]]], Total]], {k, -1, Kx}];
      Do[lo = lowOrdX[rho, e]; If[lo <= -1, Module[{P = -lo - 1, a = {a0, a1}[[e + 1]], Lend = If[e === 0, <|{1} -> a1|>, <|{0} -> a0|>]},
          Do[With[{rl = Flatten[Table[KeyValueMap[{#1, #2} &, b1resL[rho, gclean[gmul[expLb[Lend, i], bl[[m - i + 2]]]], e, P]], {i, 0, m + 1}], 1]},
             Do[With[{wa = Merge[Join[{<||>}, Cases[rl, {j, w_} :> w]], Total]}, If[m - 1 - j <= Kx && wa =!= <||>,
                out[m - 1 - j] = gclean[Merge[{Lookup[out, m - 1 - j, <||>], ((-1)^j j!/a^(j + 1)) # & /@ wa}, Total]]]], {j, Union[rl[[All, 1]]]}]],
           {m, -1, nmax}]]], {e, 0, 1}]]], grp];
   (* the kap term: kap Gamma(1-eps) Gamma(1+eps) (cc - i0)^(-eps)/eps  Int u^(ea - (1+m0) eps) (1-u)^(eb - (1+m1) eps) (R/G) Prod (1 - u/r)^(-m_r eps) *)
   If[kap =!= 0, Module[{Lsx = Together[G/d1], dl, c0, m0, m1, fc, cc, Rg, k0, k1, es, pser},
      dl = dlogR[Lsx];
      c0 = Together[Lsx/Product[(uu - r[[1]])^r[[2]], {r, dl}]];
      If[! FreeQ[c0, uu], Throw["inverted form: Ls not split into linear factors"]];
      m0 = Total[Cases[dl, {0, m_} :> m]]; m1 = Total[Cases[dl, {1, m_} :> m]];
      fc = Select[dl, #[[1]] =!= 0 && #[[1]] =!= 1 &];
      If[AnyTrue[fc, 0 < #[[1]] < 1 &], Throw["inverted form: Ls has a zero or pole inside (0,1)"]];
      cc = -c0 (-1)^m1 Product[(-r[[1]])^r[[2]], {r, fc}];
      Rg = Together[(R/G) /. uu -> x]; k0 = t3val[Rg, 0]; k1 = t3val[Rg, 1];
      es = eulerSeries[ea + k0, -(1 + m0), eb + k1, -(1 + m1), Together[Rg/(x^k0 (1 - x)^k1)], ({#[[1]], -#[[2]]} &) /@ fc, Kx + 1];   (* orders -2 .. Kx + 1 *)
      pser = Series[kap Gamma[1 - eps] Gamma[1 + eps] Exp[-eps b1log0[cc]]/eps, {eps, 0, Kx + 2}];
      stamp["   box1 (inverted): constant term, kap = ", kap, ", Euler integral {a, al, b, be} = ", {ea + k0, -(1 + m0), eb + k1, -(1 + m1)}];
      Do[out[k] = gclean[Merge[Join[{Lookup[out, k, <||>]}, Table[With[{pc = Expand[SeriesCoefficient[pser, n]]}, (pc #) & /@ es[[k - n + 3]]], {n, -1, k + 2}]], Total]],
       {k, -3, Kx}]]];
   KeySort[Select[out, # =!= <||> &]]];
DownValues[b1IntDir] = DownValues[b1Int] /. b1Int -> b1IntDir; Clear[b1Int];
b1Int[a__] := With[{r = Catch[b1IntDir[a]]}, Which[r === "f infinite at an endpoint", Print["box1: G vanishes at an endpoint -> inverted four-corner form"]; b1IntInv[a],
    StringQ[r], Throw[r], True, r]];
Print["x330_box1inv: inverted four-corner form loaded"];
