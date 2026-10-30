(* s06 step 4c' diagnostic (R36): local exponents of the eps^0 maximal-cut system d f = A0 f of given sectors.
   Along each variable v, the other variables at fixed rationals: for every irreducible denominator factor f of A0_v (and
   v = infinity) prints the pole order, the residue eigenvalues and whether the residue is diagonalizable. Decides whether
   the eps^0 solutions are algebraic (sqrt(h)^a x rational; no logs) and bounds the denominators of their rational parts.
   Run: SECTORS="RR0043 RR0129 ..." math -script common/s06_inspect_exponents.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
base = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result/sec/"; ep = Symbol["ep"];
fix = {{17/7, 23/11}, {29/13, 31/9}};
Do[Module[{dm, vars, n, A0},
   dm = Get[base <> id <> "/de_matrix.m"]; vars = dm["vars"]; n = Length[dm["masters"]];
   A0 = Map[Together, dm["A"] /. ep -> 0, {3}];
   pr["==== ", id, ": ", n, " masters, vars ", vars];
   Do[Module[{v = vars[[iv]], oth, M, den, fl, y = Unique["y"], Minf, ordInf, Rinf},
      oth = Thread[DeleteCases[vars, vars[[iv]]] -> fx];
      M = Map[Together, A0[[iv]] /. oth, {2}];
      den = PolynomialLCM @@ (Denominator /@ Flatten[M]); fl = Select[FactorList[den], !FreeQ[#[[1]], v] &];
      Do[Module[{f = fe[[1]], m = fe[[2]], r, R},
         r = First[v /. Solve[f == 0, v]];
         If[m == 1, R = Map[RootReduce, (Map[Together, M f] / D[f, v]) /. v -> r, {2}];
           pr["  d", v, " at ", other = oth, " letter ", InputForm[f], ": pole order 1, eigenvalues ", InputForm[RootReduce /@ Eigenvalues[R]],
             ", diagonalizable ", DiagonalizableMatrixQ[R]],
           pr["  d", v, " at ", oth, " letter ", InputForm[f], ": POLE ORDER ", m, " (not Fuchsian here)"]]], {fe, fl}];
      Minf = Map[Together, -(M /. v -> 1/y)/y^2, {2}];
      ordInf = Max[0, Max[Exponent[Denominator[#], y] - Exponent[Numerator[#], y] /. -Infinity -> 0 & /@ DeleteCases[Flatten[Minf], 0]]];
      If[ordInf <= 1, Rinf = Map[Together, (y Minf) /. y -> 0, {2}];
        pr["  d", v, " at ", oth, " infinity: pole order ", ordInf, ", eigenvalues ", InputForm[Eigenvalues[Rinf]], ", diagonalizable ", DiagonalizableMatrixQ[Rinf]],
        pr["  d", v, " at ", oth, " infinity: POLE ORDER ", ordInf]]], {iv, Length[vars]}, {fx, fix}]],
  {id, StringSplit[Environment["SECTORS"]]}];
pr["DONE inspect exponents"];
