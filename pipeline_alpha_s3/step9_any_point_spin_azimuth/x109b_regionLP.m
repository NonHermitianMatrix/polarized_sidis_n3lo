(* x109_regionLP (2026-12-06, items 60, 68, 74(b), 165): leading threshold coefficients of masters from momentum regions, automatic.
   Line i: momentum a l1 + b l2 - c.(p,q,k).  Slice point at s23 = 0: Gram G0, X = p+q-k (c_X = {-1,-1,1}), X.(p,q,k) = {1/4,5/4,3/2}.
   Class "-1" (two-particle cut): X-bubble pair A, B = A + X (same loop part); x on B, mom_A = -x X; other lines: tree (no second loop
     momentum) or hard (second loop momentum); hard part must be a bubble (2 lines, positive indices).
     K = (-1)^Sum[a] Gamma(aA+aB-d/2)/(Gamma(aA)Gamma(aB)) Int x^(aB-1) (1-x)^(aA-1) (x(1-x))^(d/2-aA-aB) G(h1,h2) (-P^2-i0)^(d/2-h1-h2) Prod E_t^-a_t,
     exponent a = d/2 - aA - aB.
   Class "-2" (three-particle cut, sunrise-like): three lines with index 1 whose momenta sum to X; every other line = sigma1 k1 + sigma2 k2 + C.v
     with (C.v)^2 and X.(C.v) not both 0 (tree/hard; collinear-type lines (k_i + k_j)^2 excluded); K = (-1)^Sum[a] Gamma(2eps-1) Int [dz]_3 (z1 z2 z3)^-eps Prod E_t(z)^-a_t, exponent 1 - 2 eps.
   E = -mom^2 (Euclidean).  Returns {class, a, K} or None. *)
G0 = {{0, 2, 7/4}, {2, -1, -1/4}, {7/4, -1/4, 0}}; Xv = {1/4, 5/4, 3/2}; cX = {-1, -1, 1};
sq[C_, xc_] := C . G0 . C - 2 xc (Xv . C);          (* (xc X - C.v)^2 at X^2 = 0:  C.G.C - 2 xc X.(C.v) *)
pw[z_, c_] := If[z > 0, z^c, (-z)^c Exp[-I Pi c]];    (* (z - i0)^c *)
Gb[a1_, a2_, e_] := Gamma[a1 + a2 - 2 + e] Gamma[2 - e - a1] Gamma[2 - e - a2]/(Gamma[a1] Gamma[a2] Gamma[4 - 2 e - a1 - a2]);
regionLP[lines_, idx_List, e_] := Module[{pos = Flatten[Position[idx, x_ /; x > 0]], all = Flatten[Position[idx, x_ /; x != 0]], prs, res = None, res1 = None},
   (* class -1 *)
   prs = Select[Tuples[pos, 2], #[[1]] != #[[2]] && lines[[#[[1]], 1]] == lines[[#[[2]], 1]] && lines[[#[[2]], 2]] - lines[[#[[1]], 2]] == cX &];
   If[Length[prs] == 1, Module[{iA = prs[[1, 1]], iB = prs[[1, 2]], u, w, oth, tr = {}, hd = {}, ok = True},
      u = lines[[iA, 1]]; w = If[u[[1]] == 0, {1, 0}, {0, 1}];
      oth = DeleteCases[all, iA | iB];
      Do[Module[{ab = lines[[i, 1]], al, be, C},
         {al, be} = LinearSolve[Transpose[{u, w}], ab];
         C = lines[[i, 2]] - al lines[[iA, 2]];             (* mom = al(c_A.v - x X) + be w - c_i.v = be w - al x X - C.v *)
         If[be == 0, If[C . G0 . C == 0 && Xv . C == 0, ok = False, AppendTo[tr, {C, al, idx[[i]]}]],
          If[Abs[be] == 1, AppendTo[hd, {be C, be al, idx[[i]]}], ok = False]]], {i, oth}];
      (* hard triangle, unit indices, one massless leg (massless lines):  Gamma(1+e)Gamma(-e)Gamma(1-e)/Gamma(1-2e) (E_A^-e - E_B^-e)/(e (E_B - E_A)) *)
      If[ok && Length[hd] == 3 && AllTrue[hd[[All, 3]], # == 1 &] && AllTrue[tr[[All, 3]], # > 0 &] &&
         AllTrue[tr, Times @@ (-sq[#[[1]], -#[[2]] {0, 1}]) >= 0 &],
       Module[{aA = idx[[iA]], aB = idx[[iB]], legs, ml, mv, f},
        legs = {{hd[[1, 1]] - hd[[2, 1]], hd[[1, 2]] - hd[[2, 2]]}, {hd[[2, 1]] - hd[[3, 1]], hd[[2, 2]] - hd[[3, 2]]}, {hd[[3, 1]] - hd[[1, 1]], hd[[3, 2]] - hd[[1, 2]]}};
        ml = Select[Range[3], legs[[#, 1]] . G0 . legs[[#, 1]] == 0 && (legs[[#, 2]] == 0 || Xv . legs[[#, 1]] == 0) &];
        If[Length[ml] >= 1, mv = Delete[legs, ml[[1]]];
         f[x_?NumericQ] := Module[{eA = -sq[mv[[1, 1]], -mv[[1, 2]] x], eB = -sq[mv[[2, 1]], -mv[[2, 2]] x]},
           x^(aB - 1) (1 - x)^(aA - 1) (x (1 - x))^(2 - e - aA - aB) Gamma[1 + e] Gamma[-e] Gamma[1 - e]/Gamma[1 - 2 e] *
            (pw[eA, -e] - pw[eB, -e])/(e (eB - eA)) Product[(-sq[t[[1]], -t[[2]] x])^(-t[[3]]), {t, tr}]];
         With[{val = Quiet[Check[NIntegrate[f[x], {x, 0, 1}, WorkingPrecision -> 25, PrecisionGoal -> 14, MaxRecursion -> 40], $Failed]]},
          If[NumericQ[val], res = {"-1", 2 - e - aA - aB, (-1)^Total[idx] Gamma[aA + aB - 2 + e]/(Gamma[aA] Gamma[aB]) val}]]]]];
      If[ok && Length[hd] == 2 && AllTrue[hd[[All, 3]], # > 0 &] && AllTrue[tr, Times @@ (-sq[#[[1]], -#[[2]] {0, 1}]) >= 0 || #[[3]] < 0 &],
       Module[{aA = idx[[iA]], aB = idx[[iB]], h1 = hd[[1, 3]], h2 = hd[[2, 3]], dC = hd[[1, 1]] - hd[[2, 1]], dal = hd[[1, 2]] - hd[[2, 2]], f},
        (* hard lines w + (-al x X - C.v)/be ... P = difference of the shifts: -(dal) x X - dC.v *)
        f[x_?NumericQ] := x^(aB - 1) (1 - x)^(aA - 1) (x (1 - x))^(2 - e - aA - aB) Gb[h1, h2, e] pw[-sq[dC, -dal x], 2 - e - h1 - h2] *
          Product[(-sq[t[[1]], -t[[2]] x])^(-t[[3]]), {t, tr}];
        With[{val = Quiet[Check[NIntegrate[f[x], {x, 0, 1}, WorkingPrecision -> 25, PrecisionGoal -> 14, MaxRecursion -> 40], $Failed]]},
         If[NumericQ[val], res = {"-1", 2 - e - aA - aB, (-1)^Total[idx] Gamma[aA + aB - 2 + e]/(Gamma[aA] Gamma[aB]) val}]]]]]];
   (* class -2: sunrise-like (trees only) or nested (one collinear line (k_i + k_j)^2, index 1); evaluated also when class -1 applied *)
   res1 = res; res = None;
   If[True, Module[{tri = Select[Subsets[pos, {3}], AllTrue[idx[[#]], # == 1 &] &], cut = None, sg},
      Do[Do[If[sg[[1]] lines[[t[[1]], 1]] + sg[[2]] lines[[t[[2]], 1]] + sg[[3]] lines[[t[[3]], 1]] == {0, 0} &&
           sg[[1]] lines[[t[[1]], 2]] + sg[[2]] lines[[t[[2]], 2]] + sg[[3]] lines[[t[[3]], 2]] == cX && lines[[t[[1]], 1]] != {0, 0}, cut = {t, sg}],
        {sg, Tuples[{1, -1}, 3]}], {t, tri}];
      If[cut =!= None, Module[{t = cut[[1]], s = cut[[2]], tr = {}, col = {}, ok = True, f, zz, val},
         Do[Module[{mu = LinearSolve[Transpose[{lines[[t[[1]], 1]], lines[[t[[2]], 1]]}], lines[[i, 1]]], C, sig, cv3},
            sig = {mu[[1]] s[[1]], mu[[2]] s[[2]]}; C = lines[[i, 2]] - mu[[1]] lines[[t[[1]], 2]] - mu[[2]] lines[[t[[2]], 2]];
            Which[! SubsetQ[{-1, 0, 1}, sig], ok = False,
             C . G0 . C == 0 && Xv . C == 0,
              (* collinear-type: mom = sig.k + gam (k1+k2+k3) *)
              If[MemberQ[{{0, 0, 0}, cX, -cX}, C] && idx[[i]] == 1,
               With[{gam = Which[C == {0, 0, 0}, 0, C == cX, 1, True, -1]}, cv3 = {sig[[1]] + gam, sig[[2]] + gam, gam};
                If[Sort[Abs[cv3]] == {0, 1, 1} && Abs[Total[cv3]] == 2, AppendTo[col, Flatten[Position[Abs[cv3], 0]][[1]]], ok = False]],
               ok = False],
             True, AppendTo[tr, {C, sig, idx[[i]]}]]], {i, Complement[all, t]}];
         (* trees must not change sign inside the simplex *)
         If[ok && Length[col] <= 1 && AllTrue[tr, #[[3]] < 0 || Min[Table[-sq[#[[1]], #[[2]] . zz], {zz, {{0, 0}, {1, 0}, {0, 1}}}]] *
               Max[Table[-sq[#[[1]], #[[2]] . zz], {zz, {{0, 0}, {1, 0}, {0, 1}}}]] >= 0 &],
          If[col === {},
           Module[{soft, si, nsoft, g, gv, vv, wv, z, Ntay, tay, rest},
            (* soft trees: E = const * z_i (e0 = 0, sigma.z = +-z_i up to k3 = 1 - z1 - z2) -> outer variable z_si = v *)
            (* E = e0 + e1 (sg.{z1,z2}) = Sum_i c_i z_i on the simplex, c = (e0 + e1 sg1, e0 + e1 sg2, e0); soft in z_i iff the other two c vanish *)
            soft = Table[With[{e0 = -sq[tr[[j, 1]], 0], e1 = -sq[tr[[j, 1]], 1] + sq[tr[[j, 1]], 0], sg = tr[[j, 2]]},
               With[{cc = {e0 + e1 sg[[1]], e0 + e1 sg[[2]], e0}},
                If[tr[[j, 3]] < 0 || Count[cc, 0] != 2, None, First[Flatten[Position[cc, c_ /; c != 0]]]]]], {j, Length[tr]}];
            si = Union[DeleteCases[soft, None]];
            If[Length[si] <= 1,
             (* outer v = z_si, inner w: the other two fractions w(1-v), (1-w)(1-v) *)
             z[vv_, wv_] := Module[{zz = ConstantArray[0, 3], o = If[si === {}, {2, 3}, DeleteCases[{1, 2, 3}, si[[1]]]]},
               zz[[If[si === {}, 1, si[[1]]]]] = vv; zz[[o[[1]]]] = wv (1 - vv); zz[[o[[2]]]] = (1 - wv) (1 - vv); zz];
             g[vv_, wv_] := With[{zz = z[vv, wv]}, (1 - vv) (zz[[1]] zz[[2]] zz[[3]])^-e vv^e *
                Product[If[soft[[j]] === None, (-sq[tr[[j, 1]], tr[[j, 2]] . zz[[{1, 2}]]])^(-tr[[j, 3]]),
                  ((-sq[tr[[j, 1]], tr[[j, 2]] . zz[[{1, 2}]]])/zz[[soft[[j]]]])^(-tr[[j, 3]])], {j, Length[tr]}]];
             (* integrand = v^(-e - nsoft) g(v, w), g smooth at v = 0 *)
             nsoft = Total[Table[If[soft[[j]] === None, 0, tr[[j, 3]]], {j, Length[tr]}]];
             Ntay = Max[0, Floor[nsoft + e]];   (* Taylor terms v^jj with jj - e - nsoft <= -1 are not integrable *)
             If[Ntay == 0,
              val = Quiet[Check[NIntegrate[vv^(-e - nsoft) g[vv, wv], {vv, 0, 1}, {wv, 0, 1}, WorkingPrecision -> 18, PrecisionGoal -> 9, MaxRecursion -> 30], $Failed]],
              tay = Table[Quiet[Check[NIntegrate[Evaluate[D[g[vv, wv], {vv, jj}] /. vv -> 0]/jj!, {wv, 0, 1}, WorkingPrecision -> 18, PrecisionGoal -> 9], $Failed]], {jj, 0, Ntay - 1}];
              rest = Quiet[Check[NIntegrate[vv^(-e - nsoft) (g[vv, wv] - Sum[tay[[jj + 1]] vv^jj, {jj, 0, Ntay - 1}]), {vv, 0, 1}, {wv, 0, 1},
                  WorkingPrecision -> 18, PrecisionGoal -> 8, MaxRecursion -> 30], $Failed]];
              val = If[FreeQ[{tay, rest}, $Failed], rest + Sum[tay[[jj + 1]]/(jj - e - nsoft + 1), {jj, 0, Ntay - 1}], $Failed]];
             If[NumericQ[val], res = {"-2", 1 - 2 e, (-1)^Total[idx] Gamma[2 e - 1] val}],
             (* several soft directions: plain integral, accepted only if it converges *)
             val = Quiet[Check[NIntegrate[(1 - vv) (vv wv (1 - vv) (1 - wv) (1 - vv))^-e Product[(-sq[tr[[j, 1]], tr[[j, 2]] . {vv, wv (1 - vv)}])^(-tr[[j, 3]]), {j, Length[tr]}],
                 {vv, 0, 1}, {wv, 0, 1}, WorkingPrecision -> 18, PrecisionGoal -> 9, MaxRecursion -> 30], $Failed]];
             If[NumericQ[val], res = {"-2", 1 - 2 e, (-1)^Total[idx] Gamma[2 e - 1] val}]]],
           (* nested: pair (i,j) inside the collinear line K, single m = col; z_m = 1 - zK, z_i = w zK, z_j = (1 - w) zK *)
           Module[{m = col[[1]], pr},
            pr = DeleteCases[{1, 2, 3}, m];
            f[zK_?NumericQ, ww_?NumericQ] := Module[{z = ConstantArray[0, 3]}, z[[m]] = 1 - zK; z[[pr[[1]]]] = ww zK; z[[pr[[2]]]] = (1 - ww) zK;
              (1 - zK)^e (zK (1 - zK))^(-2 e) (ww (1 - ww))^-e Product[(-sq[tr[[j, 1]], tr[[j, 2]] . z[[{1, 2}]]])^(-tr[[j, 3]]), {j, Length[tr]}]];
            val = Quiet[Check[NIntegrate[f[zK, ww], {zK, 0, 1}, {ww, 0, 1}, WorkingPrecision -> 18, PrecisionGoal -> 9, MaxRecursion -> 30], $Failed]];
            If[NumericQ[val], res = {"-2", -2 e, (-1)^Total[idx] Gamma[e] Gamma[2 e]/Gamma[1 + e] val}]]]]]]]];
   DeleteCases[{res1, res}, None]];
