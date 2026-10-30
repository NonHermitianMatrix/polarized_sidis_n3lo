(* s06 step 4c-multi (PLAN §12): canonical form of a multi-master sector from its maximal-cut DE (s06_sector_de.sh).
   The maximal-cut DE contains only this sector's letters (e.g. RR0021: 4), so CANONICA's diagonal-block ansatz
   (TransformDiagonalBlock, arXiv:1705.06252 §2.4) is small; its linear solves use s06_canonica_fast.wl (exact, same
   solution sets). Ansatz ladder as documented (TDeltaNumeratorDegree 0..3, TDeltaDenominatorDegree 0..1), each rung
   TimeConstrained (CANON_RUNG_S, default 600 s). Rational transformations only: a sector that needs a square root
   (decision D19) is retried after rationalizing one square root (a letter linear in a variable; chart recorded);
   otherwise "noRationalT" (algebraic letters).
   Gates: transformation verified exactly at two regular points (T^-1 (A T - dT) = A'), A' = eps * (dlog form in the
   alphabet) (CANONICA CheckEpsForm), T free of eps-poles in the inverse (det T nonzero at a point).
   Run: FAMILY=<family> SECTOR=<id> SECTOR_NMASTERS=<n> math -script common/s06_sector_canon_multi.wls
   Output: s06_result/sec/<id>/canon.m <|"T" -> T (g = T^-1 M convention of CANONICA: A' = T^-1(A T - dT)), "A" -> A'|> *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; vars = dm["vars"]; n = Length[dm["masters"]];
If[n < 2, pr["TOOL one-master sector: handled by s06_sector_canon.wls"]; pr["DONE sector canon multi (skipped)"]; Exit[]];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/CANONICA/src/CANONICA.m"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_canonica_fast.wl"];
$ComputeParallel = False;
ep = Symbol["ep"];
A = Map[Together, dm["A"] /. ep -> eps, {3}];
alphabet = ExtractIrreducibles[A];
pr["TOOL sector ", Environment["SECTOR"], ": ", n, " masters; alphabet (", Length[alphabet], "): ", InputForm[alphabet]];
rungS = If[StringQ[Environment["CANON_RUNG_S"]], ToExpression[Environment["CANON_RUNG_S"]], 300];
totalS = If[StringQ[Environment["CANON_TOTAL_S"]], ToExpression[Environment["CANON_TOTAL_S"]], 1800];   (* budget per sector *)
t0 = AbsoluteTime[];
ladder[a_, vs_] := Module[{res = $Failed},
   If[CheckEpsForm[a, vs, ExtractIrreducibles[a]], pr["TOOL already in epsilon form"]; Return[{IdentityMatrix[n], a}]];
   Do[If[AbsoluteTime[] - t0 > totalS, pr["TOOL sector time budget ", totalS, " s used up"]; Break[]];
     With[{r = TimeConstrained[Quiet[TransformDiagonalBlock[a, vs, TDeltaNumeratorDegree -> dn, TDeltaDenominatorDegree -> dd, VerbosityLevel -> 2]], Min[rungS, Max[1, totalS - (AbsoluteTime[] - t0)]], $Aborted]},
       pr["TOOL rung numerator +", dn, ", denominator +", dd, ": ", Which[r === $Aborted, "time limit", ListQ[r] && Length[r] >= 2 && MatrixQ[r[[1]]], "solution", True, "no solution"],
         " (", Round[AbsoluteTime[] - t0, 0.1], " s total)"];
       If[ListQ[r] && Length[r] >= 2 && MatrixQ[r[[1]]], res = r; Break[]]], {dd, 0, 1}, {dn, 0, 3}];
   res];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_sector_charts.wl"];   (* chartCandidates: D19 roots, Euler charts *)
varsIn = vars; AIn = A; chart = {}; res = $Failed;
cands = chartCandidates[AIn, varsIn, eps];
pr["TOOL half-integer letters of tr A0: ", InputForm[halfLetters[AIn, varsIn, eps]], "; chart candidates: ", Length[cands]];
Do[If[AbsoluteTime[] - t0 > totalS, Break[]];
  pr["TOOL chart: ", c[[4]]];
  res = ladder[c[[1]], c[[2]]];
  If[res =!= $Failed, chart = c[[3]]; vars = c[[2]]; A = c[[1]]; Break[]], {c, cands}];
If[res === $Failed,
  With[{st = If[AbsoluteTime[] - t0 > totalS, "deferred", "noRationalT"]},
    pr["TOOL ", st, If[st === "deferred", ": time budget used up before all ansatz rungs and charts were tried",
      ": no rational transformation, also not after one square root (D19: algebraic letters)"]];
    Put[<|"sector" -> Environment["SECTOR"], "masters" -> dm["masters"], "vars" -> varsIn, "status" -> st, "alphabet" -> alphabet|>, FileNameJoin[{out, "canon.m"}]]];
  pr["ALLCHECKS FAIL"]; pr["DONE sector canon multi"]; Exit[]];
{T, An} = {res[[1]], Map[Together, res[[2]], {3}]};
dens = DeleteDuplicates[Denominator /@ DeleteCases[Flatten[{A, An, T}], 0]];
regPt[] := Module[{pt}, While[True, pt = Join[Thread[vars -> {RandomInteger[{2, 97}]/RandomInteger[{2, 89}], -RandomInteger[{2, 97}]/RandomInteger[{2, 89}],
       RandomInteger[{2, 97}]/RandomInteger[{2, 89}]}], {eps -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]}]; If[FreeQ[dens /. pt, 0], Return[pt]]]];
dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt;
pts = Table[regPt[], {2}];
gate["transformation_exact_at_points", And @@ Flatten@Table[With[{Tp = T /. pt},
      Det[Tp] =!= 0 && Together[Inverse[Tp] . ((A[[v]] /. pt) . Tp - dAt[T, vars[[v]], pt]) - (An[[v]] /. pt)] === ConstantArray[0, {n, n}]], {v, Length[vars]}, {pt, pts}]];
gate["eps_form", CheckEpsForm[An, vars, ExtractIrreducibles[An]]];
Put[<|"sector" -> Environment["SECTOR"], "masters" -> dm["masters"], "vars" -> vars, "varsOriginal" -> varsIn, "chart" -> chart,
    "status" -> If[chart === {}, "rational", "rationalAfterRoot"], "T" -> T, "A" -> An,
    "alphabet" -> ExtractIrreducibles[An], "Gates" -> gates|>, FileNameJoin[{out, "canon.m"}]];
pr["TOOL done in ", Round[AbsoluteTime[] - t0, 0.1], " s; fast solves ", InputForm[CANONICA`Private`fastLssStats]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE sector canon multi"];
