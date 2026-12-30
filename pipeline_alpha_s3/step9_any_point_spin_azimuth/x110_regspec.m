(* x110_regspec (2026-12-06; step 4 production, notes items 74(b), 167(i)): EXACT region data of a master at s23 -> 0, as
     K_m(eps) = pre(eps) * Int_0^1 dx x^(a + al eps) (1-x)^(b + be eps) R(x) Prod_t (1 - x/s_t)^(g_t eps)      (euler = {a, al, b, be, R, facs})
   classes (same detection as x109_regionLP.m; kinematics G0, Xv, cX, sq, pw, Gb from there):
   "-1"  X-bubble x hard bubble (one-loop bubble at X^2 = 0), trees linear in x:  exponent 2 - eps - aA - aB;
   "-2"  sunrise type, at most one tree E = Sum c_i z_i (power n >= 1): Dirichlet average = c_max^-n F1(n; 1-eps, 1-eps; 3-3eps; 1-c_i/c_max)
         (Carlson), F1 by its Euler integral in t:  exponent 1 - 2 eps;
   "-2n" nested (one collinear line), at most one tree with equal coefficients on the collinear pair: exponent -2 eps.
   Returns <|"cls", "aexp", "pre", "euler"|> or None.  Euler factors vanishing at an endpoint are moved into a, b. *)
specLin[e0_, e1_, pw0_] := (* (e0 + e1 x)^pw0, integer pw0: {da, db, R, prefactor} *)
  Which[e0 == 0, {pw0, 0, 1, e1^pw0}, e0 + e1 == 0, {0, pw0, 1, e0^pw0}, True, {0, 0, (e0 + e1 x)^pw0, 1}];
regionSpec[lines_, idx_List] := Module[{pos = Flatten[Position[idx, x_ /; x > 0]], all = Flatten[Position[idx, x_ /; x != 0]], prs, res = None},
   prs = Select[Tuples[pos, 2], #[[1]] != #[[2]] && lines[[#[[1]], 1]] == lines[[#[[2]], 1]] && lines[[#[[2]], 2]] - lines[[#[[1]], 2]] == cX &];
   If[Length[prs] == 1, Module[{iA = prs[[1, 1]], iB = prs[[1, 2]], u, w, tr = {}, hd = {}, ok = True},
      u = lines[[iA, 1]]; w = If[u[[1]] == 0, {1, 0}, {0, 1}];
      Do[Module[{al, be, C}, {al, be} = LinearSolve[Transpose[{u, w}], lines[[i, 1]]]; C = lines[[i, 2]] - al lines[[iA, 2]];
         If[be == 0, If[C . G0 . C == 0 && Xv . C == 0, ok = False, AppendTo[tr, {C, al, idx[[i]]}]], If[Abs[be] == 1, AppendTo[hd, {be C, be al, idx[[i]]}], ok = False]]],
       {i, DeleteCases[all, iA | iB]}];
      If[ok && Length[hd] == 2 && AllTrue[hd[[All, 3]], # > 0 &] && AllTrue[tr[[All, 3]], IntegerQ],
       Module[{aA = idx[[iA]], aB = idx[[iB]], h1 = hd[[1, 3]], h2 = hd[[2, 3]], dC = hd[[1, 1]] - hd[[2, 1]], dal = hd[[1, 2]] - hd[[2, 2]],
         ea, eb, eal = -1, ebe = -1, R = 1, facs = {}, pre, H0, H1, nH, sg, okb = True},
        ea = 1 - aA; eb = 1 - aB; nH = 2 - h1 - h2;
        H0 = -sq[dC, 0]; H1 = -sq[dC, -dal] + sq[dC, 0];     (* -P^2 = H0 + H1 x *)
        (* (H - i0)^(nH - eps) *)
        pre = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]) Gb[h1, h2, eps];
        Which[H0 == 0 && H1 == 0, okb = False,
         H0 == 0, ea += nH; eal -= 1; pre *= If[H1 > 0, H1^(nH - eps), (-H1)^(nH - eps) Exp[-I Pi (nH - eps)]],
         H0 + H1 == 0, eb += nH; ebe -= 1; pre *= If[H0 > 0, H0^(nH - eps), (-H0)^(nH - eps) Exp[-I Pi (nH - eps)]],
         True, If[H1 != 0 && 0 <= -H0/H1 <= 1, okb = False];
          pre *= If[H0 > 0, H0^(nH - eps), (-H0)^(nH - eps) Exp[-I Pi (nH - eps)]];
          If[H1 != 0, R *= (1 + H1 x/H0)^nH; AppendTo[facs, {-H0/H1, -1}]]];
        Do[With[{e0 = -sq[t[[1]], 0], e1 = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{r = specLin[e0, e1, -t[[3]]]},
           If[e0 == 0 && e1 == 0, okb = False]; ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]], {t, tr}];
        If[okb, res = <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "pre" -> pre, "euler" -> {ea, eal, eb, ebe, Together[R], facs}|>]]]]];
   If[res =!= None, Return[res, Module]];
   Module[{tri = Select[Subsets[pos, {3}], AllTrue[idx[[#]], # == 1 &] &], cut = None},
    Do[Do[If[sg[[1]] lines[[t[[1]], 1]] + sg[[2]] lines[[t[[2]], 1]] + sg[[3]] lines[[t[[3]], 1]] == {0, 0} &&
         sg[[1]] lines[[t[[1]], 2]] + sg[[2]] lines[[t[[2]], 2]] + sg[[3]] lines[[t[[3]], 2]] == cX && lines[[t[[1]], 1]] != {0, 0}, cut = {t, sg}],
      {sg, Tuples[{1, -1}, 3]}], {t, tri}];
    If[cut =!= None, Module[{t = cut[[1]], s = cut[[2]], tr = {}, col = {}, ok = True},
       Do[Module[{mu = LinearSolve[Transpose[{lines[[t[[1]], 1]], lines[[t[[2]], 1]]}], lines[[i, 1]]], C, sig, cv3},
          sig = {mu[[1]] s[[1]], mu[[2]] s[[2]]}; C = lines[[i, 2]] - mu[[1]] lines[[t[[1]], 2]] - mu[[2]] lines[[t[[2]], 2]];
          Which[! SubsetQ[{-1, 0, 1}, sig], ok = False,
           C . G0 . C == 0 && Xv . C == 0,
            If[MemberQ[{{0, 0, 0}, cX, -cX}, C] && idx[[i]] == 1,
             With[{gam = Which[C == {0, 0, 0}, 0, C == cX, 1, True, -1]}, cv3 = {sig[[1]] + gam, sig[[2]] + gam, gam};
              If[Sort[Abs[cv3]] == {0, 1, 1} && Abs[Total[cv3]] == 2, AppendTo[col, Flatten[Position[Abs[cv3], 0]][[1]]], ok = False]], ok = False],
           True, AppendTo[tr, {C, sig, idx[[i]]}]]], {i, Complement[all, t]}];
       If[ok && Length[tr] <= 1 && Length[col] <= 1 && AllTrue[tr[[All, 3]], IntegerQ[#] && # >= 1 &],
        Module[{cc = If[tr === {}, None, With[{e0 = -sq[tr[[1, 1]], 0], e1 = -sq[tr[[1, 1]], 1] + sq[tr[[1, 1]], 0], sg = tr[[1, 2]]},
              {e0 + e1 sg[[1]], e0 + e1 sg[[2]], e0}]], n = If[tr === {}, 0, tr[[1, 3]]], sgn = 1, pre0 = (-1)^Total[idx]},
         If[cc =!= None && AllTrue[cc, # <= 0 &], cc = -cc; sgn = (-1)^n];
         Which[
          col === {} && cc === None, res = <|"cls" -> "-2", "aexp" -> 1 - 2 eps, "pre" -> pre0 Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps], "euler" -> None|>,
          col === {} && Min[cc] >= 0 && Max[cc] > 0, Module[{im = First[Ordering[cc, -1]], xs, ea = n - 1, eb = 2 - n, ebe = -3, R = 1, facs = {}},
            xs = 1 - Delete[cc, im]/cc[[im]];
            Do[Which[xi == 1, eb -= 1; ebe += 1, xi == 0, Null, True, R *= 1/(1 - xi x); AppendTo[facs, {1/xi, 1}]], {xi, xs}];
            res = <|"cls" -> "-2", "aexp" -> 1 - 2 eps, "pre" -> sgn pre0 Gamma[2 eps - 1] Gamma[1 - eps]^3/(Gamma[n] Gamma[3 - 3 eps - n]) cc[[im]]^-n,
              "euler" -> {ea, 0, eb, ebe, Together[R], facs}|>],
          Length[col] == 1, Module[{m = col[[1]], pr, ea = 0, eb = 0, R = 1, pre = pre0 Gamma[eps] Gamma[2 eps]/Gamma[1 + eps] Beta[1 - eps, 1 - eps]},
            pr = DeleteCases[{1, 2, 3}, m];
            If[cc === None || cc[[pr[[1]]]] == cc[[pr[[2]]]],
             If[cc =!= None, With[{r = specLin[cc[[m]], cc[[pr[[1]]]] - cc[[m]], -n]}, ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= sgn r[[4]]]];
             res = <|"cls" -> "-2n", "aexp" -> -2 eps, "pre" -> pre, "euler" -> {ea, -2, eb, -1, Together[R], {}}|>]],
          True, Null]]]]]];
   res];
(* numerical value of a spec at fixed eps (check against x109) *)
specNum[sp_, e0_] := If[sp["euler"] === None, N[sp["pre"] /. eps -> e0, 20],
   With[{eu = sp["euler"]}, N[sp["pre"] /. eps -> e0, 20] Quiet[NIntegrate[Evaluate[(x^(eu[[1]] + eu[[2]] eps) (1 - x)^(eu[[3]] + eu[[4]] eps) eu[[5]] *
         Product[(1 - x/f[[1]])^(f[[2]] eps), {f, eu[[6]]}]) /. eps -> e0], {x, 0, 1}, WorkingPrecision -> 25, PrecisionGoal -> 12, MaxRecursion -> 40]]]];
(* eps-series of R_m |sp|^(lam eps) sp^k (rhs of a region row, units of the cut sunrise): list of orders -kneg .. K, entries exact (G1[w] for GPLs) *)
specRhs[sp_, lam_, k_, spv_, K_] := Module[{eu = sp["euler"], ser, Isr, pre},
   pre = Sin[Pi sp["aexp"]] sp["pre"]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   Isr = If[eu === None, {1}, With[{es = eulerSeries[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], K + 2]},
       Table[Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, es[[j]]]], {j, Length[es]}]]];   (* orders -2 .. K+2 *)
   With[{isum = If[eu === None, 1, Sum[Isr[[j]] eps^(j - 3), {j, Length[Isr]}]]},
    Normal[Series[pre isum, {eps, 0, K}]]]];
