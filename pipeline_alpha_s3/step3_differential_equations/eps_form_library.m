(* eps_form_library.m (2026-12-07): the block routines of x99vf7_eform.wls (lines 25-164, unchanged): factorOut, factorS, blockT, balRoute,
   radicands, eulerSub, rres, ip, linPts, sqQ, normX, fuchsInfDiag, normS, balY, eulerSubReg.  Needs Libra loaded first. *)
factorOut[sys_, x_] := Module[{t, r = $Failed},
   Do[t = Quiet[CheckAbort[Block[{C}, FactorOut[sys, x, eps, mu] /. _C -> 1], $Failed]];
    If[MatrixQ[t] && FreeQ[t, Indeterminate | ComplexInfinity | DirectedInfinity] && Det[t /. eps -> 1/13] =!= 0 &&
      EFormQ[Transform[sys[x], t, x], eps], r = t; Break[]], {mu, {1, 1/3, -1/5, 2/7, -3}}]; r];
(* Lee's constant step from samples at regular points (FactorDependence), checked on the full matrix *)
factorS[mat_, x_] := Module[{xs, smp, t, r = $Failed},
   xs = Take[Select[{2/7, 5/3, -7/4, 11/5, -13/6, 17/9, 3/11, -19/5}, FreeQ[Quiet[mat /. x -> #], ComplexInfinity | Indeterminate] &], 4];
   smp = Together[(mat /. x -> #)/eps] & /@ xs;
   Do[t = Quiet[CheckAbort[Block[{C}, FactorDependence[smp, eps, mu] /. _C -> 1], $Failed]];
    If[MatrixQ[t] && FreeQ[t, Indeterminate | ComplexInfinity | DirectedInfinity] && Det[t /. eps -> 1/13] =!= 0 && EFormQ[Transform[mat, t, x], eps], r = t; Break[]],
    {mu, {1, 1/3, -1/5, 2/7, -3}}]; r];
monicLin[dens_, x_] := Expand[#/Coefficient[#, x]] & /@ Select[dens, Exponent[#, x] == 1 && FreeQ[#, eps] &];
(* Libra steps on a block matrix m in variable x; returns the block transformation or $Failed *)
blockT[m_, x_] := Module[{M, t},
   If[Length[m] == 1,
    M = Integrate[Together[m[[1, 1]] /. eps -> 0], x]; t = {{Together[PowerExpand[Exp[M]]]}};
    If[FreeQ[t, Sqrt | Power[_, _Rational] | ArcTan | Log] && EFormQ[Transform[m, t, x], eps], t, $Failed],
    NewDSystem[b, x -> m, Print -> False];
    If[! FuchsianQ[b[x], x], With[{tf = Quiet[CheckAbort[Fuchsify[b, x], $Failed]]}, If[MatrixQ[tf], Transform[b, tf, Print -> False]]]];
    t = Quiet[CheckAbort[Rookie[b, x, eps, Append[monicLin[Denominators[b], x], 1/x]], $Failed]]; If[MatrixQ[t], Transform[b, t, Print -> False]];
    t = factorOut[b, x];
    If[t =!= $Failed, Transform[b, t, Print -> False]; Factor[HistoryConsolidate[b]], $Failed]]];
(* fallback (x99m): explicit balances with rational eigenvectors, through auxiliary regular points when two eigenvalues at one
   point need opposite shifts; greedy in the sum of |integer parts|; then FactorOut *)
balRoute[m0_, x_] := Module[{aux = {1, -2, 5, -3}, pts, res, ipart, bad, step, m = Together[m0], T = IdentityMatrix[Length[m0]], s, t},
   ipart[l_] := Round[l /. eps -> 0];
   pts[mm_] := Append[Union[Join[Flatten[(x /. Solve[# == 0, x]) & /@ Select[Union[Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[mm]]],
          Exponent[#, x] == 1 && FreeQ[#, eps] &]], aux]], Infinity];
   res[mm_, p_] := Together[If[p === Infinity, -Limit[x mm, x -> Infinity], Together[(x - p) mm] /. x -> p]];
   bad[mm_] := Total[Abs[ipart /@ Flatten[Eigenvalues[res[mm, #]] & /@ pts[mm]]]];
   step[mm_] := Module[{P = pts[mm], R, ev, best = Null, b0 = bad[mm], nm, Tb, bn, cands},
     R = Association[(# -> res[mm, #]) & /@ P]; ev = Association[(# -> Union[Eigenvalues[R[#]]]) & /@ P];
     cands = Flatten[Table[If[x1 === x2, Nothing, Table[{x1, l1, x2, l2, uu, vv}, {l1, ev[x1]}, {l2, ev[x2]},
           {uu, NullSpace[R[x1] - l1 IdentityMatrix[Length[mm]]]}, {vv, NullSpace[Transpose[R[x2] - l2 IdentityMatrix[Length[mm]]]]}]], {x1, P}, {x2, P}], 5];
     Do[If[Together[c[[6]] . c[[5]]] =!= 0,
       Tb = Quiet[Balance[Projector[{c[[5]]}, {c[[6]]}], {x, c[[1]], c[[3]]}]];
       nm = Together[Inverse[Tb] . (mm . Tb - D[Tb, x])]; bn = bad[nm];
       If[bn < b0 || (bn == b0 && Xor[MemberQ[aux, c[[1]]], MemberQ[aux, c[[3]]]] &&
            Total[Abs[ipart /@ Eigenvalues[res[mm, If[MemberQ[aux, c[[1]]], c[[1]], c[[3]]]]]]] == 0),
        If[best === Null || bn < best[[1]], best = {bn, nm, Tb}]]], {c, cands}];
     best];
   If[! FuchsianQ[m, x], Return[$Failed, Module]];
   Do[s = CheckAbort[step[m], Null]; If[s === Null, Break[]]; m = s[[2]]; T = Together[T . s[[3]]]; If[s[[1]] == 0, Break[]], {16}];
   If[bad[m] != 0, Return[$Failed]];
   NewDSystem[bb, x -> m, Print -> False]; t = factorOut[bb, x];
   If[t === $Failed, $Failed, Factor[T . t]]];
(* radicands of a block: eps-free factors at whose zeros a residue eigenvalue has a half-integer eps^0 part *)
radicands[m_] := Module[{facs = Select[Union[Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[m]]], FreeQ[#, eps] && ! FreeQ[#, s23] &]},
   Select[facs, Function[f, Module[{r = (s23 /. NSolve[f == 0, s23, WorkingPrecision -> 40])[[1]], R, e1, e2, a},
       R = Together[(s23 - r) m] /. s23 -> r + 10^-25;
       If[Max[Abs[N[R /. eps -> 1/7]]] > 10^10, False,
        e1 = Sort[N[Eigenvalues[R /. eps -> 1/7], 30]]; e2 = Sort[N[Eigenvalues[R /. eps -> 1/11], 30]];
        a = Re[e1 - (e1 - e2) 11/4]; AnyTrue[a, Abs[# - Round[#]] > 10^-6 &]]]]]];
(* Euler substitution s23 = sub(y) for y^2 = R *)
eulerSub[R_, y_] := Module[{c = CoefficientList[R, s23, 3], s0},
   If[c[[3]] === 0, Return[(y^2 - c[[1]])/c[[2]]]];
   If[Exponent[R, s23] > 2, Return[$Failed]];
   s0 = SelectFirst[SortBy[Union[Flatten[Table[p/q, {q, 1, 12}, {p, -60 q, 60 q}]]], {Abs, Denominator}], With[{v = R /. s23 -> #}, v > 0 && (IntegerQ[Sqrt[v]] || Head[Sqrt[v]] === Rational)] &, $Failed];
   If[s0 === $Failed, $Failed, s0 + (2 Sqrt[R /. s23 -> s0] y - (D[R, s23] /. s23 -> s0))/(c[[3]] - y^2)]];
(* root block by Lee balances (tutorial ex. 3/4), deterministic:
   (1) s23: Fuchsify, greedy rational balances normalizing every rational point except sq = {p : R(p) a square}
   (2) pull back to y (Euler, s0 in sq); (3) ProjectorMod balances t = 1 - P + P q/den, den = branch-point factor in y,
       q = product of the y-preimages of one point of sq (both preimages carry the same residue); (4) FactorOut *)
rres[mm_, x_, p_] := Together[If[p === Infinity, -Limit[x mm, x -> Infinity], Together[(x - p) mm] /. x -> p]];
ip[l_] := Round[l /. eps -> 0];
linPts[mm_, x_] := Union[Flatten[(x /. Solve[# == 0, x]) & /@ Select[Union[Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[mm]]], Exponent[#, x] == 1 && FreeQ[#, eps] &]]];
sqQ[R_, p_] := p =!= Infinity && With[{v = R /. s23 -> p}, v > 0 && (IntegerQ[Sqrt[v]] || Head[Sqrt[v]] === Rational)];
(* Lee balance, direct: B = 1 - P + P (x - xb)/(x - xa), P = u v/(v.u), u right eigenvector at xa, v left eigenvector at xb:
   raises one eigenvalue at xa by 1, lowers one at xb by 1, keeps the system Fuchsian.  normX: rational points of x (and infinity);
   defects at points with exemptQ = False are removed, exempt points and auxiliary regular points absorb them *)
normX[m0_, x_, exemptQ_, aux_, useInf_: True] := Module[{m = Together[m0], T = IdentityMatrix[Length[m0]], n = Length[m0], pts, res, evs,
    sel, x1, l1, partners, lls, us, vs, xa, xb, tb, found},
   Do[pts = If[useInf, Append[Union[linPts[m, x], aux], Infinity], Union[linPts[m, x], aux]];
    res = Association[(# -> rres[m, x, #]) & /@ pts]; evs = Association[(# -> Union[Eigenvalues[res[#]]]) & /@ pts];
    sel = SelectFirst[Flatten[Table[{p, l}, {p, Select[pts, ! exemptQ[#] &]}, {l, evs[p]}], 1], ip[#[[2]]] != 0 &, None];
    If[sel === None, Break[]]; {x1, l1} = sel;
    partners = Join[Select[pts, ! exemptQ[#] && # =!= x1 && AnyTrue[evs[#], Function[l, Sign[ip[l]] == -Sign[ip[l1]]]] &],
      Select[pts, exemptQ[#] && # =!= x1 &], Select[aux, # =!= x1 &]];
    found = False;
    Do[lls = SortBy[evs[x2], Sign[ip[#]] =!= -Sign[ip[l1]] &];
     Do[If[ip[l1] < 0, {xa, xb, us, vs} = {x1, x2, NullSpace[res[x1] - l1 IdentityMatrix[n]], NullSpace[Transpose[res[x2] - l2 IdentityMatrix[n]]]},
        {xa, xb, us, vs} = {x2, x1, NullSpace[res[x2] - l2 IdentityMatrix[n]], NullSpace[Transpose[res[x1] - l1 IdentityMatrix[n]]]}];
      Do[If[Together[vv . uu] =!= 0, tb = Balance[Projector[{uu}, {vv}], {x, xa, xb}]; found = True; Break[]], {uu, us}, {vv, vs}];
      If[found, Break[]], {l2, lls}];
     If[found, Break[]], {x2, partners}];
    If[! found, Print["normX: stuck at ", InputForm[sel]]; Break[]];
    m = Together[Inverse[tb] . (m . tb - D[tb, x])]; T = Together[T . tb], {40}];
   {T, m}];
(* Moser reduction at s23 = infinity by a diagonal rescaling J_i = (s23-a)^(-k_i) J'_i, a regular (simple poles at a only): with W = -m(1/z)/z^2 and v_ij its valuation
   at z = 0, need v_ij + k_j - k_i >= -1, i.e. difference constraints k_i - k_j <= v_ij + 1 (Bellman-Ford); returns T or $Failed *)
fuchsInfDiag[m_] := Module[{n = Length[m], W, v, k, ch = True, it = 0},
   W = Together[-(m /. s23 -> 1/zz)/zz^2];
   v = Table[If[W[[i, j]] === 0, Infinity, Exponent[Numerator[W[[i, j]]], zz, Min] - Exponent[Denominator[W[[i, j]]], zz, Min]], {i, n}, {j, n}];
   k = ConstantArray[0, n];
   While[ch && it < 4 n, ch = False; it++;
    Do[If[v[[i, j]] =!= Infinity && k[[i]] > k[[j]] + v[[i, j]] + 1, k[[i]] = k[[j]] + v[[i, j]] + 1; ch = True], {i, n}, {j, n}]];
   If[ch, $Failed, With[{a = SelectFirst[{1, -2, 5, -3, 2, -5, 7}, ! MemberQ[linPts[m, s23], #] &]}, DiagonalMatrix[(s23 - a)^(-k)]]]];
normS[m0_, R_] := Module[{m = Together[m0], T = IdentityMatrix[Length[m0]], b, sqAux, Tn, infRat},
   NewDSystem[b, s23 -> m, Print -> False];
   If[! FuchsianQ[b[s23], s23], With[{tf = Quiet[CheckAbort[Fuchsify[b, s23], $Failed]]}, If[MatrixQ[tf], Transform[b, tf, Print -> False]; T = tf]]];
   m = Together[b[s23]];
   If[! FuchsianQ[m, s23], With[{td = fuchsInfDiag[m]}, If[MatrixQ[td], m = Together[Inverse[td] . (m . td - D[td, s23])]; T = Together[T . td]]]];
   sqAux = Take[Select[SortBy[Union[Flatten[Table[p/q, {q, 1, 6}, {p, -30 q, 30 q}]]], {Abs, Denominator}], sqQ[R, #] && ! MemberQ[Join[linPts[m, s23], {1, -2, 5, -3}], #] &], 2];
   infRat = With[{c2 = Coefficient[R, s23, 2]}, c2 === 0 || IntegerQ[Sqrt[c2]] || Head[Sqrt[c2]] === Rational];
   {Tn, m} = normX[m, s23, sqQ[R, #] &, Join[{1, -2, 5, -3}, sqAux], ! infRat];
   Print["normS: spectra at square points and infinity: ", InputForm[{#, Factor[Eigenvalues[rres[m, s23, #]]]} & /@ Append[Select[linPts[m, s23], sqQ[R, #] &], Infinity]],
    "; Fuchsian ", FuchsianQ[m, s23]];
   {Together[T . Tn], m}];
(* y: ProjectorMod balances at the branch factor den (both roots at once), partner = one defect point a (eigenvector w) and a second
   point b where w is also an eigenvector (or a regular point); q = lc(den) (y-a)(y-b), so t is holomorphic at infinity.
   Then normX in y removes what is left at rational points (Fuchs relation) *)
balY[m0_, den_, pairs_] := Module[{m = Together[m0], T = IdentityMatrix[Length[m0]], n = Length[m0], rd, lb, lam, sgn, ud, cand, pts, regs, q, P,
    done = False, lc = Coefficient[den, y, Exponent[den, y]], okQ, bpt, Tn},
   regs = Take[Select[Range[2, 40]/7, ! MemberQ[linPts[m, y], #] && (den /. y -> #) != 0 &], 3];
   Do[rd = SeriesCoefficientMod[m, {y -> den, -1}];
    lb = Select[EValuesMod[rd, y -> den], ip[#] != 0 &];
    If[lb === {}, done = True; Break[]];
    lam = First[SortBy[lb, -Abs[ip[#]] &]]; sgn = Sign[ip[lam]]; cand = Null;
    ud = First[ESpaceMod[If[sgn < 0, rd, Transpose[rd]], y -> den, lam]];
    pts = linPts[m, y];
    okQ[w_, p_, l_] := If[sgn < 0, Union[Together[w . (rres[m, y, p] - l IdentityMatrix[n])]] === {0}, Union[Together[(rres[m, y, p] - l IdentityMatrix[n]) . w]] === {0}];
    Do[Do[If[Sign[ip[l]] == -sgn,
       Do[If[PolynomialRemainder[Together[w . ud], den, y] =!= 0,
          bpt = SelectFirst[DeleteCases[pts, a], Function[pb, AnyTrue[Eigenvalues[rres[m, y, pb]], Sign[ip[#]] == -sgn && okQ[w, pb, #] &]], First[Select[Range[2, 80]/7, ! MemberQ[pts, #] && (den /. y -> #) != 0 &]]];
          q = lc (y - a) (y - bpt);
          P = Quiet[Check[If[sgn < 0, ProjectorMod[{ud}, {w}, y -> den], ProjectorMod[{w}, {ud}, y -> den]], $Failed]];
          If[MatrixQ[P] && Union[Flatten[Together[P]]] =!= {0}, cand = IdentityMatrix[n] - P + P If[sgn < 0, q/den, den/q]; Break[]]],
        {w, If[sgn < 0, NullSpace[Transpose[rres[m, y, a] - l IdentityMatrix[n]]], NullSpace[rres[m, y, a] - l IdentityMatrix[n]]]}]];
      If[cand =!= Null, Break[]], {l, Union[Eigenvalues[rres[m, y, a]]]}];
     If[cand =!= Null, Break[]], {a, pts}];
    If[cand === Null, Print["balY: no balance for ", InputForm[lam]]; Break[]];
    m = Together[Inverse[cand] . (m . cand - D[cand, y])]; T = Together[T . cand], {12}];
   If[done, {Tn, m} = normX[m, y, False &, regs]; T = Together[T . Tn]];
   Print["balY: eigenvalues at den ", InputForm[EValuesMod[SeriesCoefficientMod[m, {y -> den, -1}], y -> den]], "; at rational points ",
    InputForm[Select[{#, Eigenvalues[rres[m, y, #]]} & /@ Append[linPts[m, y], Infinity], AnyTrue[#[[2]], ip[#] != 0 &] &]], "; Fuchsian ", FuchsianQ[m, y]];
   {T, m, done}];
eulerSubReg[R_, x_, excl_] := Module[{c = CoefficientList[R, s23, 3], s0},
   s0 = SelectFirst[SortBy[Union[Flatten[Table[p/q, {q, 1, 12}, {p, -60 q, 60 q}]]], {Abs, Denominator}],
     ! MemberQ[excl, #] && With[{v = R /. s23 -> #}, v > 0 && (IntegerQ[Sqrt[v]] || Head[Sqrt[v]] === Rational)] &, $Failed];
   If[s0 === $Failed, $Failed, s0 + (2 Sqrt[R /. s23 -> s0] x - (D[R, s23] /. s23 -> s0))/(c[[3]] - x^2)]];
