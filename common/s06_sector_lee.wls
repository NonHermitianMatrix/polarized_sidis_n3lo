(* s06 step 4c-lee (PLAN §12): canonical form of a multi-master sector from its maximal-cut DE by Lee's algorithm (Libra,
   arXiv:2012.00279 Sec. 2), the procedure of s06_2x2_lee.wls applied to one sector: first variable x1 = a variable in
   which every denominator of A_x1 is linear (Rookie's requirement; per sector this usually holds, unlike the family
   blocks), Rookie + single-vector balances + FactorOut; then the remaining eps^0 part in x2, x3 (x1-independent) by
   T(x2, x3) from dT = A0 T (DSolve), accepted only if algebraic. No ansatz, so no growth with the alphabet (CANONICA's
   FindAnsatzT exploded for RR0944: 8 letters, > 300 s per rung before any equation).
   Charts: s06_sector_charts.wl (original variables only if tr A|ep=0 has no half-integer d log coefficient; else up to two
   square roots made rational by Euler substitutions, D19).
   Gates: transformation exact at two regular points (T^-1 (A T - dT) = A'), A' = ep * (d log form) (each entry has only
   simple poles and A'|ep=0 = 0, plus A'/ep free of ep), integrability of A'.
   Run: FAMILY=<family> SECTOR=<id> SECTOR_NMASTERS=<n> math -script common/s06_sector_lee.wls   (budget LEE_TOTAL_S, 900 s)
   Output: s06_result/sec/<id>/canon.m (status rational | rationalAfterRoot, method Lee) or prints LEE FAILED *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; vars0 = dm["vars"]; n = Length[dm["masters"]];
If[n < 2, pr["TOOL one-master sector: handled by s06_sector_canon.wls"]; pr["DONE sector lee (skipped)"]; Exit[]];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
ep = Symbol["ep"]; A0in = Map[Together, dm["A"], {3}];
totalS = If[StringQ[Environment["LEE_TOTAL_S"]], ToExpression[Environment["LEE_TOTAL_S"]], 900]; t0 = AbsoluteTime[];
mus = {1/3, 7/5, -11/13, -1};
zero0[m_] := AllTrue[Flatten[Together[m /. ep -> 0]], # === 0 &];
(* epsilon form: A|ep=0 = 0 AND A/ep free of ep (RR0003: Rookie + balances gave A|ep=0 = 0 with ep^2 terms left) *)
epsF[m_] := zero0[m] && FreeQ[Together[m/ep], ep];
dens[m_] := DeleteDuplicates@Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[m]];
linearIn[m_, x_] := AllTrue[dens[m], Exponent[#, x] <= 1 &];
pts[m_, x_] := Append[DeleteDuplicates[x /. Solve[# == 0, x][[1]] & /@ Select[dens[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], Infinity];
monic[m_, x_] := Append[DeleteDuplicates[Together[#/Coefficient[#, x]] & /@ Select[dens[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], 1/x];
genBalance[b_, x_] := Module[{p, left, right, P, found, k = 0},
   While[k < 30, p = pts[b[x], x]; found = False;
     left = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Left], 1]] & /@ p;
     right = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Right], 1]] & /@ p;
     Do[If[k1 =!= k2, Do[P = Quiet[Projector[{uu}, {vv}]];
          If[MatrixQ[P] && Union @@ P =!= {0}, Transform[b, Balance[P, {x, p[[k1]], p[[k2]]}]]; found = True; k++; Break[]],
          {uu, left[[k1]]}, {vv, right[[k2]]}]]; If[found, Break[]], {k1, Length[p]}, {k2, Length[p]}];
     If[!found, Break[]]]; k];
stepX1[b_, x1_] := Module[{T2, ok},
   If[epsF[b[x1]], Return[True]];
   Transform[b, Rookie[b, x1, ep, monic[b[x1], x1]]]; genBalance[b, x1];
   ok = epsF[b[x1]];
   If[!ok, Do[T2 = Quiet[FactorOut[b[x1], x1, ep, mu] /. _C -> 1];
       If[MatrixQ[T2] && Quiet[Det[T2]] =!= 0 && FreeQ[T2, x1] && epsF[Together[Transform[b[x1], T2, x1]]], Transform[b, T2]; ok = True; Break[]], {mu, mus}]];
   ok];
stepRest[b_, x1_, x2_, x3_] := Module[{a0t, a0w, sol, Phi, Cm, rhs, solw, T, fs, gs},
   If[epsF[b[x2]] && epsF[b[x3]], Return[True]];
   a0t = Map[Factor, Together[b[x2] /. ep -> 0], {2}]; a0w = Map[Factor, Together[b[x3] /. ep -> 0], {2}];
   If[!FreeQ[{a0t, a0w}, x1], pr["TOOL   eps^0 part in ", {x2, x3}, " depends on ", x1]; Return[False]];
   fs = Table[Unique["f"], {n}]; gs = Table[Unique["g"], {n}];
   sol = Quiet[DSolve[Thread[(Derivative[1][#][x2] & /@ fs) == a0t . (#[x2] & /@ fs)], fs, x2]];
   If[!ListQ[sol] || sol === {}, pr["TOOL   DSolve in ", x2, " failed"]; Return[False]];
   Phi = Transpose[Table[Simplify[(#[x2] & /@ fs) /. sol[[1]] /. Table[C[j] -> Boole[k == j], {j, n}]], {k, n}]];
   If[!FreeQ[Phi, Log | PolyLog | ArcTan | ArcTanh], pr["TOOL   transcendental solution in ", x2]; Return[False]];
   rhs = Map[Together, Inverse[Phi] . (a0w . Phi - D[Phi, x3]), {2}];
   If[!FreeQ[rhs, x2], pr["TOOL   ", x3, "-equation depends on ", x2]; Return[False]];
   solw = Quiet[DSolve[Thread[(Derivative[1][#][x3] & /@ gs) == rhs . (#[x3] & /@ gs)], gs, x3]];
   If[!ListQ[solw] || solw === {}, pr["TOOL   DSolve in ", x3, " failed"]; Return[False]];
   Cm = Transpose[Table[Simplify[(#[x3] & /@ gs) /. solw[[1]] /. Table[C[j] -> Boole[k == j], {j, n}]], {k, n}]];
   If[!FreeQ[Cm, Log | PolyLog | ArcTan | ArcTanh], pr["TOOL   transcendental solution in ", x3]; Return[False]];
   T = Map[Together, Phi . Cm, {2}];
   Transform[b, T];
   (* a constant (kinematics-free) eps rescaling may still be needed in all variables: Libra FactorOut on x1 *)
   If[zero0[b[x1]] && zero0[b[x2]] && zero0[b[x3]] && !(epsF[b[x1]] && epsF[b[x2]] && epsF[b[x3]]),
     Do[With[{T2 = Quiet[FactorOut[b[x1], x1, ep, mu] /. _C -> 1]},
         If[MatrixQ[T2] && Quiet[Det[T2]] =!= 0 && FreeQ[T2, Alternatives @@ {x1, x2, x3}] &&
           AllTrue[{x1, x2, x3}, epsF[Together[Transform[b[#], T2, #]]] &], Transform[b, T2]; Break[]]], {mu, mus}]];
   epsF[b[x1]] && epsF[b[x2]] && epsF[b[x3]]];
(* Lee on one chart: returns {T, A'} with A' = T^-1 (A T - dT), or $Failed *)
lee[a_, vs_] := Module[{order, res = $Failed},
   order = Select[Range[3], linearIn[a[[#]], vs[[#]]] &];
   pr["TOOL   variables with all denominators linear: ", vs[[order]]];
   Do[If[AbsoluteTime[] - t0 > totalS, Break[]];
     Module[{x1 = vs[[f]], x2, x3, b, ok},
       {x2, x3} = Delete[vs, f];
       ok = TimeConstrained[Quiet[NewDSystem[b, Thread[vs -> a]]; stepX1[b, x1] && stepRest[b, x1, x2, x3]], Max[1, totalS - (AbsoluteTime[] - t0)], False];
       pr["TOOL   first variable ", x1, ": ", If[TrueQ[ok], "eps form", "no"], " (", Round[AbsoluteTime[] - t0, 0.1], " s)"];
       If[TrueQ[ok], res = {Map[Together, HistoryConsolidate[b], {2}], Table[Map[Together, b[v], {2}], {v, vs}]}; Break[]]], {f, order}];
   res];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_sector_charts.wl"];   (* chartCandidates: D19 roots, Euler charts *)
pr["TOOL sector ", Environment["SECTOR"], ": ", n, " masters, variables ", vars0];
cands = chartCandidates[A0in, vars0, ep];
pr["TOOL half-integer letters of tr A0: ", InputForm[halfLetters[A0in, vars0, ep]], "; chart candidates: ", Length[cands]];
res = $Failed; chart = {}; vars = vars0; A = A0in;
Do[If[AbsoluteTime[] - t0 > totalS, Break[]];
  pr["TOOL chart: ", c[[4]], If[c[[3]] === {}, "", " " <> ToString[InputForm[c[[3]]]]]];
  res = lee[c[[1]], c[[2]]];
  If[res =!= $Failed, chart = c[[3]]; vars = c[[2]]; A = c[[1]]; Break[]], {c, cands}];
If[res === $Failed, pr["LEE FAILED (", If[AbsoluteTime[] - t0 > totalS, "time budget", "no chart reached eps form"], ", ", Round[AbsoluteTime[] - t0, 0.1], " s)"]; pr["DONE sector lee"]; Exit[]];
{T, An} = res;
allDens = DeleteDuplicates[Denominator /@ DeleteCases[Flatten[{A, An, T}], 0]];
regPt[] := Module[{pt}, While[True, pt = Join[Thread[vars -> {RandomInteger[{2, 97}]/RandomInteger[{2, 89}], -RandomInteger[{2, 97}]/RandomInteger[{2, 89}],
       RandomInteger[{2, 97}]/RandomInteger[{2, 89}]}], {ep -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]}]; If[FreeQ[Together[allDens /. pt], 0], Return[pt]]]];
dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt;
pts2 = Table[regPt[], {2}];
gate["transformation_exact_at_points", And @@ Flatten@Table[With[{Tp = T /. pt},
      Det[Tp] =!= 0 && Together[Inverse[Tp] . ((A[[v]] /. pt) . Tp - dAt[T, vars[[v]], pt]) - (An[[v]] /. pt)] === ConstantArray[0, {n, n}]], {v, 3}, {pt, pts2}]];
gate["eps_factorized", zero0[An] && FreeQ[Together[An/ep], ep]];
gate["simple_poles_dlog", AllTrue[Flatten[Table[With[{e = Together[An[[v, i, k]]/ep]}, AllTrue[FactorList[Denominator[e]], #[[2]] <= 1 || FreeQ[#[[1]], vars[[v]]] &]], {v, 3}, {i, n}, {k, n}]], TrueQ]];
gate["integrability", And @@ Flatten@Table[Together[dAt[An[[a]], vars[[b]], pt] - dAt[An[[b]], vars[[a]], pt] + (An[[a]] /. pt) . (An[[b]] /. pt) - (An[[b]] /. pt) . (An[[a]] /. pt)] === ConstantArray[0, {n, n}],
    {a, 3}, {b, a + 1, 3}, {pt, pts2}]];
Put[<|"sector" -> Environment["SECTOR"], "masters" -> dm["masters"], "vars" -> vars, "varsOriginal" -> vars0, "chart" -> chart, "method" -> "Lee",
    "status" -> If[chart === {}, "rational", "rationalAfterRoot"], "T" -> T, "A" -> An, "Gates" -> gates|>, FileNameJoin[{out, "canon.m"}]];
pr["TOOL done in ", Round[AbsoluteTime[] - t0, 0.1], " s"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE sector lee"];
