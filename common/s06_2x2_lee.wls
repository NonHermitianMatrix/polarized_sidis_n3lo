(* s06 step 2k: the five two-master sectors of rr129 (d-factorizing basis, after s06_eps0_removal.wls), reduced by Lee's
   multivariate procedure (Libra paper arXiv:2012.00279 Sec. 2, Tutorial1 Example 5): first variable s with Libra
   (Rookie, single-vector balances, FactorOut); then t and w with transformations that do not depend on the earlier
   variables. Strict epsilon-form test: A_v at ep = 0 vanishes exactly (Libra's EFormQ only tests linearity in ep).
   After A_s = ep S_s, integrability forces d_s A_t^(0) = d_s A_w^(0) = 0, so the remaining eps^0 part is removed by
   T(t, w) solving dT = A^(0) T (DSolve in t, then the w-dependence of the constants), accepted only if algebraic. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
e0 = Get[FileNameJoin[{out, "eps0_ffb.m"}]]; An = e0["A"]; vars = {s, t, w};
blocks = Select[Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"], Length[#] == 2 &];
mus = {1/3, 7/5, -11/13, -1};
zero0[m_] := AllTrue[Flatten[Together[m /. ep -> 0]], # === 0 &];
pts[m_, x_] := Append[DeleteDuplicates[x /. Solve[# == 0, x][[1]] & /@ Select[Denominators[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], Infinity];
monic[m_, x_] := Append[DeleteDuplicates[Together[#/Coefficient[#, x]] & /@ Select[Denominators[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], 1/x];
genBalance[b_, x_] := Module[{p, left, right, P, found, n = 0},
   While[n < 30, p = pts[b[x], x]; found = False;
     left = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Left], 1]] & /@ p;
     right = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Right], 1]] & /@ p;
     Do[If[k1 =!= k2, Do[P = Quiet[Projector[{u}, {v}]];
          If[MatrixQ[P] && Union @@ P =!= {0}, Transform[b, Balance[P, {x, p[[k1]], p[[k2]]}]]; found = True; n++; Break[]],
          {u, left[[k1]]}, {v, right[[k2]]}]]; If[found, Break[]], {k1, Length[p]}, {k2, Length[p]}];
     If[!found, Break[]]]; n];
(* step 1: first variable s, Libra; strict check *)
stepS[b_] := Module[{T2, ok},
   If[zero0[b[s]], Return[True]];
   Transform[b, Rookie[b, s, ep, monic[b[s], s]]]; genBalance[b, s];
   ok = zero0[b[s]];
   If[!ok, Do[T2 = Quiet[FactorOut[b[s], s, ep, mu] /. _C -> 1];
       If[MatrixQ[T2] && Quiet[Det[T2]] =!= 0 && FreeQ[T2, s] && zero0[Together[Transform[b[s], T2, s]]], Transform[b, T2]; ok = True; Break[]], {mu, mus}]];
   ok];
(* step 2: eps^0 part in t, w (s-independent) removed by T(t, w) with dT = A0 T *)
stepTW[b_] := Module[{a0t, a0w, sol, Phi, Cm, rhs, solw, T},
   a0t = Map[Factor, Together[b[t] /. ep -> 0], {2}]; a0w = Map[Factor, Together[b[w] /. ep -> 0], {2}];
   pr["TOOL   A_t at ep=0: ", InputForm[a0t]]; pr["TOOL   A_w at ep=0: ", InputForm[a0w]];
   If[!FreeQ[{a0t, a0w}, s], pr["TOOL   eps^0 part depends on s"]; Return[False]];
   If[zero0[b[t]] && zero0[b[w]], Return[True]];
   sol = Quiet[DSolve[{f1'[t] == a0t[[1, 1]] f1[t] + a0t[[1, 2]] f2[t], f2'[t] == a0t[[2, 1]] f1[t] + a0t[[2, 2]] f2[t]}, {f1, f2}, t]];
   If[!ListQ[sol] || sol === {}, pr["TOOL   DSolve in t failed"]; Return[False]];
   Phi = Transpose[Table[Simplify[{f1[t], f2[t]} /. sol[[1]] /. {C[1] -> Boole[k == 1], C[2] -> Boole[k == 2]}], {k, 2}]];
   pr["TOOL   fundamental matrix in t: ", InputForm[Phi]];
   If[!FreeQ[Phi, Log | PolyLog], pr["TOOL   logarithmic solution in t: not removable by an algebraic T"]; Return[False]];
   (* constants of the t-solution depend on w: dC/dw = Phi^-1 (A0_w Phi - d_w Phi) C, must be t-independent *)
   rhs = Map[Together, Inverse[Phi] . (a0w . Phi - D[Phi, w]), {2}];
   pr["TOOL   w-equation for the constants: ", InputForm[Map[Factor, rhs, {2}]]];
   If[!FreeQ[rhs, t], pr["TOOL   w-equation depends on t"]; Return[False]];
   solw = Quiet[DSolve[{g1'[w] == rhs[[1, 1]] g1[w] + rhs[[1, 2]] g2[w], g2'[w] == rhs[[2, 1]] g1[w] + rhs[[2, 2]] g2[w]}, {g1, g2}, w]];
   Cm = Transpose[Table[Simplify[{g1[w], g2[w]} /. solw[[1]] /. {C[1] -> Boole[k == 1], C[2] -> Boole[k == 2]}], {k, 2}]];
   If[!FreeQ[Cm, Log | PolyLog], pr["TOOL   logarithmic solution in w"]; Return[False]];
   T = Map[Together, Phi . Cm, {2}]; pr["TOOL   T(t,w): ", InputForm[Map[Factor, T, {2}]]];
   Transform[b, T]; zero0[b[t]] && zero0[b[w]] && zero0[b[s]]];
res = Table[Module[{b, ok1, ok2, pt},
    pr["TOOL block ", ii];
    NewDSystem[b, Thread[vars -> (An[[#, ii, ii]] & /@ Range[3])]];
    ok1 = stepS[b]; pr["TOOL   step s: A_s at ep=0 vanishes: ", ok1];
    ok2 = ok1 && stepTW[b];
    pt = {s -> 3/7, t -> -5/11, w -> 2/13, ep -> 3/101};
    pr["TOOL   final: A at ep=0 vanishes in s,t,w: ", ok2, "; integrability: ",
      And @@ Flatten@Table[Together[(D[b[vars[[a]]], vars[[c]]] /. pt) - (D[b[vars[[c]]], vars[[a]]] /. pt) + (b[vars[[a]]] /. pt) . (b[vars[[c]]] /. pt) - (b[vars[[c]]] /. pt) . (b[vars[[a]]] /. pt)] === {{0, 0}, {0, 0}}, {a, 3}, {c, a + 1, 3}]];
    {ii, ok2, HistoryConsolidate[b]}], {ii, blocks}];
gate["two_master_blocks_eps0_vanishes", AllTrue[res, #[[2]] &]];
Put[<|"blocks" -> res, "gates" -> gates|>, FileNameJoin[{out, "blocks2x2_lee_ffb.m"}]];
pr["DONE 2x2 lee"];
