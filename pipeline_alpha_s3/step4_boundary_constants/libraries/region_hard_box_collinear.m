(* x111_box1 (2026-12-07, notes item 175).  Class -1 with a hard BOX whose legs depend on the collinear fraction x (X-bubble pair, lines
   l + C, l + C - X;  hard momenta P_i(x) = -(al_i x X + C_i), E_ij(x) = -sq[C_i - C_j, -(al_i - al_j) x], linear in x).
   Labelling with E_12 = E_34 = 0 identically (opposite lightlike edges); then (item 174(c)), with beta the inner variable,
     Box(x) = Gamma(1+eps)Gamma(-eps)^2/Gamma(-2eps) Int_0^1 dbeta [L1^(-1-eps) - L2^(-1-eps)]/D,
     L1 = E23 + (S - E23) beta,  L2 = T + (M - T) beta,  D = L2 - L1,   S = E13, T = E24, M = E14  (all linear in x).
   A form L = l0(x) + l1(x) beta is split into an outer factor l(x)^(-1-eps) and an inner one: l0 = 0 -> beta^(-1-eps); l0 + l1 = 0 ->
   (1-beta)^(-1-eps); l1 = 0 -> outer only; else L corners of [0,1]^2 of one strict sign, inner (1 + l1 beta/l0)^(-1-eps).
   D: corners of one strict sign; outer 1/d0(x), inner 1/(1 + d1 beta/d0).  Letters through infinity inside (0,1) refused.
   Term {pre, {"2fe", outer {a1, al1, b1, be1, Ru(uu), facsU}, inner {a2, al2, b2, be2, Rt(uu, x), facsT}}}:
     Int_0^1 du u^(a1+al1 eps)(1-u)^(b1+be1 eps) Ru Prod(1-u/s)^(g eps)  Int_0^1 dt t^(a2+al2 eps)(1-t)^(b2+be2 eps) Rt Prod(1-t/tau(u))^(h eps).
   twoFoldSeriesE = twoFoldSeries (eps_expansion_two_fold.m) + outer eps-powers (exp(eps Sum g G(s;u)) shuffled into the fibred words) + outer endpoint power -1:
     Int (1-u)^(-1+g eps) Phi(u) = Phi(1)/(g eps) + [regularized expansion of the full integral] (the regularized pieces of Phi(1) vanish:
     G(1;1) = 0 scheme); needs Phi analytic at the endpoint: every inner letter there infinite or outside [0,1] (checked; fibred words
     starting with 1 then cancel); Phi(1) from eulerSeries at uu = 1 (same at u = 0).
   Forms: corners at u = 0 of one strict sign (base point of the fibration); a zero at a u = 1 corner only if the term has no outer
   endpoint pole there (the inner letter reaches 0 or 1 at u = 1: integrable log(1-u)). *)
twoFoldSeriesE[{a1_Integer, al1_, b1_Integer, be1_, Ru_, facsU_List}, {a2_Integer, al2_, b2_Integer, be2_, Rt_, facsT_List}, K_Integer] :=
  Module[{inn, U, Lo, body, out, words},
   If[a1 < -1 || b1 < -1 || (a1 == -1 && b1 == -1), Throw["twoFoldE: outer endpoint powers " <> ToString[{a1, b1}]]];
   inn = eulerSeries[a2, al2, b2, be2, Rt, facsT, K + 1];                                (* orders -2 .. K+1, position k + 3 *)
   U = Table[gclean[toU[Merge[Join[{<||>}, KeyValueMap[(canonL /@ #1) -> #2 &, inn[[k + 3]]]], Total]]], {k, -2, K}];   (* U[[k + 3]] *)
   Lo = Merge[Join[{<|{0} -> al1, {1} -> be1|>}, Table[<|{f[[1]]} -> f[[2]]|>, {f, facsU}]], Total];
   body = Association[Table[k -> gclean[Merge[Join[{<||>}, KeyValueMap[Function[{v, c}, intW[x^a1 (1 - x)^b1 (Ru /. uu -> x) (c /. uu -> x), v]],
          gclean[Merge[Join[{<||>}, Table[gmul[expLb[Lo, i], U[[k - i + 3]]], {i, 0, k + 2}]], Total]]]], Total]], {k, -2, K}]];
   out = body;
   If[a1 == -1 || b1 == -1, Module[{ue = If[b1 == -1, 1, 0], g = If[b1 == -1, be1, al1], rv, fe, ie, Lf, phi},
      If[g === 0, Throw["twoFoldE: unregulated outer endpoint"]];
      rv = Together[(If[b1 == -1, x^a1, (1 - x)^b1] (Ru /. uu -> x)) /. x -> ue];
      fe = Table[With[{tv = Quiet[Together[Together[f[[1]]] /. uu -> ue]]}, Which[! FreeQ[tv, ComplexInfinity | Indeterminate | DirectedInfinity], Nothing,
          0 <= tv <= 1, Throw["twoFoldE: inner letter in [0,1] at the outer endpoint"], True, {tv, f[[2]]}]], {f, facsT}];
      ie = eulerSeries[a2, al2, b2, be2, Together[Rt /. uu -> ue], fe, K + 2];              (* orders -2 .. K+2 *)
      Lf = If[ue == 1, Merge[Join[{<||>}, Table[<|{f[[1]]} -> f[[2]]|>, {f, facsU}]], Total], <||>];
      phi[k_] := gclean[Merge[Join[{<||>}, Table[gmul[expLb[Lf, i], ie[[k - i + 3]]], {i, 0, k + 2}]], Total]];
      Do[out[k] = gclean[Merge[{Lookup[out, k, <||>], (rv/g) # & /@ phi[k + 1]}, Total]], {k, -3, K}]]];
   KeySort[Select[out, # =!= <||> &]]];
(* outer factor (c0 + c1 u - i0)^(-1-eps): {coef, {da, dal, db, dbe}, R(uu), facs} | $Failed *)
linOut[c0_, c1_] := Which[c0 == 0 && c1 == 0, $Failed,
   c0 == 0, {pw[c1, -1 - eps], {-1, -1, 0, 0}, 1, {}},
   c0 + c1 == 0, {pw[c0, -1 - eps], {0, 0, -1, -1}, 1, {}},
   c0 (c0 + c1) < 0, $Failed,
   c1 == 0, {pw[c0, -1 - eps], {0, 0, 0, 0}, 1, {}},
   True, {pw[c0, -1 - eps], {0, 0, 0, 0}, 1/(1 + c1 uu/c0), {{-c0/c1, -1}}}];
cornersOK[f_] := With[{v = {f /. {uu -> 0, x -> 0}, f /. {uu -> 0, x -> 1}, f /. {uu -> 1, x -> 0}, f /. {uu -> 1, x -> 1}}}, Min[v] > 0 || Max[v] < 0];
(* strict at u = 0, weak at u = 1: 0 (fails), 1 (strict), 2 (zero at a u = 1 corner, not both) *)
corners2[f_] := With[{v0 = {f /. {uu -> 0, x -> 0}, f /. {uu -> 0, x -> 1}}, v1 = {f /. {uu -> 1, x -> 0}, f /. {uu -> 1, x -> 1}}},
   Which[! (Min[v0] > 0 || Max[v0] < 0), 0, v1 === {0, 0}, 0, Min[Join[v0, v1]] > 0 || Max[Join[v0, v1]] < 0, 1,
    (Min[v0] > 0 && Min[v1] >= 0) || (Max[v0] < 0 && Max[v1] <= 0), 2, True, 0]];
noInfInside[c_] := c === 0 || FreeQ[c, uu] || Solve[c == 0 && 0 < uu < 1, uu] === {};   (* a coefficient vanishing inside (0,1): letter through infinity *)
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
         res = <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> terms|>]]]]], {pm, Permutations[Range[4]]}];
   If[res === $Failed, AppendTo[whyNone, "class -1 box: no admissible labelling"]; Null, res]];
(* "2fe" terms in the right-hand sides *)
DownValues[specRhsB0] = DownValues[specRhs] /. specRhs -> specRhsB0; Clear[specRhs];
fe2Q[tm_] := ListQ[tm[[2]]] && tm[[2, 1]] === "2fe";
specRhs[sp_, lam_, k_, spv_, K_] := With[{pt = Select[sp["terms"], fe2Q], ot = Select[sp["terms"], ! fe2Q[#] &]},
   If[pt === {}, specRhsB0[sp, lam, k, spv, K],
    Module[{nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k},
     Expand[If[ot === {}, 0, specRhsB0[Append[sp, "terms" -> ot], lam, k, spv, K]] +
       Total[Function[tm, With[{kin = Max[0, K - lowOrdS[nrm tm[[1]]]]}, With[{es = Catch[twoFoldSeriesE[tm[[2, 2]], tm[[2, 3]], kin]]},
           If[StringQ[es], Print["2fe failed: ", es]; Exit[7]];
           Normal[Series[nrm tm[[1]] (Total[KeyValueMap[Function[{o, a}, eps^o Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, a]]], es]] /. G1c -> G1),
             {eps, 0, K}]]]]] /@ pt]]]]];
