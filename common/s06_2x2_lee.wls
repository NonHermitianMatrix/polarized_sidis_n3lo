(* s06 step 2k: the sectors of family FAMILY whose eps^0 part is not triangular (after s06_eps0_removal.wls; any size;
   for rr129 the five two-master sectors), reduced by Lee's
   multivariate procedure (Libra paper arXiv:2012.00279 Sec. 2, Tutorial1 Example 5): first variable s with Libra
   (Rookie, single-vector balances, FactorOut); then t and w with transformations that do not depend on the earlier
   variables. Strict epsilon-form test: A_v at ep = 0 vanishes exactly (Libra's EFormQ only tests linearity in ep).
   After A_s = ep S_s, integrability forces d_s A_t^(0) = d_s A_w^(0) = 0, so the remaining eps^0 part is removed by
   T(t, w) solving dT = A^(0) T (DSolve in t, then the w-dependence of the constants), accepted only if algebraic. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];   (* famName, out, ... *)
tStart = AbsoluteTime[]; tm[label_] := pr["TIME ", label, " ", Round[AbsoluteTime[] - tStart, 0.1], " s"];   (* phase timings *)
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
e0 = Get[FileNameJoin[{out, "eps0.m"}]]; An = e0["A"]; vars = e0["vars"]; {x1, x2, x3} = vars;
blocks = Union[Complement[e0["blocks"], e0["triangularBlocks"]], e0["needLee"]];
pr["TOOL sectors for the Lee step (non-triangular, or log couplings not fixable by eps powers): ", blocks, " in variables ", vars];
mus = {1/3, 7/5, -11/13, -1};
zero0[m_] := AllTrue[Flatten[Together[m /. ep -> 0]], # === 0 &];
pts[m_, x_] := Append[DeleteDuplicates[x /. Solve[# == 0, x][[1]] & /@ Select[Denominators[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], Infinity];
monic[m_, x_] := Append[DeleteDuplicates[Together[#/Coefficient[#, x]] & /@ Select[Denominators[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], 1/x];
genBalance[b_, x_] := Module[{p, left, right, P, found, n = 0},
   While[n < 30, p = pts[b[x], x]; found = False;
     left = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Left], 1]] & /@ p;
     right = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Right], 1]] & /@ p;
     Do[If[k1 =!= k2, Do[P = Quiet[Projector[{uu}, {vv}]];
          If[MatrixQ[P] && Union @@ P =!= {0}, Transform[b, Balance[P, {x, p[[k1]], p[[k2]]}]]; found = True; n++; Break[]],
          {uu, left[[k1]]}, {vv, right[[k2]]}]]; If[found, Break[]], {k1, Length[p]}, {k2, Length[p]}];
     If[!found, Break[]]]; n];
(* step 1: first variable x1, Libra; strict check *)
stepS[b_] := Module[{T2, ok},
   If[zero0[b[x1]], Return[True]];
   Transform[b, Rookie[b, x1, ep, monic[b[x1], x1]]]; genBalance[b, x1];
   ok = zero0[b[x1]];
   If[!ok, Do[T2 = Quiet[FactorOut[b[x1], x1, ep, mu] /. _C -> 1];
       If[MatrixQ[T2] && Quiet[Det[T2]] =!= 0 && FreeQ[T2, x1] && zero0[Together[Transform[b[x1], T2, x1]]], Transform[b, T2]; ok = True; Break[]], {mu, mus}]];
   ok];
(* step 2: eps^0 part in x2, x3 (x1-independent) removed by T(x2, x3) with dT = A0 T *)
stepTW[b_] := Module[{a0t, a0w, sol, Phi, Cm, rhs, solw, T, nb, fs, gs},
   a0t = Map[Factor, Together[b[x2] /. ep -> 0], {2}]; a0w = Map[Factor, Together[b[x3] /. ep -> 0], {2}];
   pr["TOOL   A_t at ep=0: ", InputForm[a0t]]; pr["TOOL   A_w at ep=0: ", InputForm[a0w]];
   If[!FreeQ[{a0t, a0w}, x1], pr["TOOL   eps^0 part depends on x1"]; Return[False]];
   If[zero0[b[x2]] && zero0[b[x3]], Return[True]];
   (* n x n: unknown functions fs[x2] (resp. gs[x3]); fundamental matrix from the general solution, constant C[k] -> 1 *)
   nb = Length[a0t]; fs = Table[Unique["f"], {nb}]; gs = Table[Unique["g"], {nb}];
   sol = Quiet[DSolve[Thread[(Derivative[1][#][x2] & /@ fs) == a0t . (#[x2] & /@ fs)], fs, x2]];
   If[!ListQ[sol] || sol === {}, pr["TOOL   DSolve in x2 failed"]; Return[False]];
   Phi = Transpose[Table[Simplify[(#[x2] & /@ fs) /. sol[[1]] /. Table[C[j] -> Boole[k == j], {j, nb}]], {k, nb}]];
   pr["TOOL   fundamental matrix in x2: ", InputForm[Phi]];
   If[!FreeQ[Phi, Log | PolyLog], pr["TOOL   logarithmic solution in x2: not removable by an algebraic T"]; Return[False]];
   If[Quiet[Det[Phi /. {x2 -> 3/7, x3 -> 2/13}]] === 0, pr["TOOL   fundamental matrix singular"]; Return[False]];
   (* constants of the x2-solution depend on x3: dC/dw = Phi^-1 (A0_w Phi - d_w Phi) C, must be x2-independent *)
   rhs = Map[Together, Inverse[Phi] . (a0w . Phi - D[Phi, x3]), {2}];
   pr["TOOL   x3-equation for the constants: ", InputForm[Map[Factor, rhs, {2}]]];
   If[!FreeQ[rhs, x2], pr["TOOL   x3-equation depends on x2"]; Return[False]];
   solw = Quiet[DSolve[Thread[(Derivative[1][#][x3] & /@ gs) == rhs . (#[x3] & /@ gs)], gs, x3]];
   If[!ListQ[solw] || solw === {}, pr["TOOL   DSolve in x3 failed"]; Return[False]];
   Cm = Transpose[Table[Simplify[(#[x3] & /@ gs) /. solw[[1]] /. Table[C[j] -> Boole[k == j], {j, nb}]], {k, nb}]];
   If[!FreeQ[Cm, Log | PolyLog], pr["TOOL   logarithmic solution in x3"]; Return[False]];
   T = Map[Together, Phi . Cm, {2}]; pr["TOOL   T(x2,x3): ", InputForm[Map[Factor, T, {2}]]];
   Transform[b, T]; zero0[b[x2]] && zero0[b[x3]] && zero0[b[x1]]];
(* Rookie needs every denominator of the block linear in x1: checked exactly first (a letter quadratic in x1 sends the
   sector straight to CANONICA instead of 30 balance attempts and FactorOut; rv126 sector {28,29} hung there 3 h);
   every block also has a 600 s limit, after which it goes to CANONICA as well *)
linearIn[m_, x_] := AllTrue[DeleteDuplicates@Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[m]], Exponent[#, x] <= 1 &];
res = Table[Module[{b, ok1, ok2, pt},
    pr["TOOL block ", ii];
    (* first variable: one in which every denominator of the block's matrix in that direction is linear (Rookie's
       requirement); s first if possible, else t, else the third; none -> CANONICA *)
    With[{first = SelectFirst[Range[3], linearIn[An[[#, ii, ii]], vars[[#]]] &, None]},
    If[first === None, pr["TOOL   every variable has a nonlinear denominator: Rookie does not apply -> CANONICA"];
      {ii, False, IdentityMatrix[Length[ii]]},
      Block[{x1 = vars[[first]], x2 = Delete[vars, first][[1]], x3 = Delete[vars, first][[2]]},
      If[first =!= 1, pr["TOOL   first variable ", x1, " (denominators nonlinear in ", vars[[1]], ")"]];
      TimeConstrained[
        NewDSystem[b, Thread[vars -> (An[[#, ii, ii]] & /@ Range[3])]];
        ok1 = stepS[b]; pr["TOOL   step x1: A_s at ep=0 vanishes: ", ok1];
        ok2 = ok1 && stepTW[b];
        pt = {x1 -> 3/7, x2 -> -5/11, x3 -> 2/13, ep -> 3/101};
        pr["TOOL   final: A at ep=0 vanishes in x1,x2,x3: ", ok2, "; integrability: ",
          And @@ Flatten@Table[Together[(D[b[vars[[a]]], vars[[c]]] /. pt) - (D[b[vars[[c]]], vars[[a]]] /. pt) + (b[vars[[a]]] /. pt) . (b[vars[[c]]] /. pt) - (b[vars[[c]]] /. pt) . (b[vars[[a]]] /. pt)] === ConstantArray[0, {Length[ii], Length[ii]}], {a, 3}, {c, a + 1, 3}]];
        {ii, ok2, If[ok2, HistoryConsolidate[b], IdentityMatrix[Length[ii]]]},
        600, (pr["TOOL   time limit 600 s -> CANONICA"]; {ii, False, IdentityMatrix[Length[ii]]})]]]]], {ii, blocks}];
(* a sector Libra cannot reduce (Rookie needs denominators linear in the variable; e.g. a quadratic letter irreducible in
   every variable) is left unchanged here and handed to CANONICA's diagonal step (s06_offdiag2.wls), whose ansatz is built
   from the irreducible factors in all variables at once *)
failedLee = Select[res, !#[[2]] &][[All, 1]];
pr["TOOL sectors reduced by Lee: ", Select[res, #[[2]] &][[All, 1]], "; left for CANONICA's diagonal step: ", failedLee];
Put[<|"blocks" -> res, "failed" -> failedLee, "gates" -> gates|>, FileNameJoin[{out, "lee.m"}]];
pr["DONE lee"];
