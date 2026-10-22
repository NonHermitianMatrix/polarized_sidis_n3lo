(* s06 step 2i: replay the Libra steps of s06_2x2_blocks.wls on the two failed two-master sectors and print the
   actual matrices, denominators and residue eigenvalues after each step (R36). Output: inspect_2x2_steps_ffb.txt *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
e0 = Get[FileNameJoin[{out, "eps0_ffb.m"}]]; An = e0["A"]; vars = {s, t, w};
blocks = Select[Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"], Length[#] == 2 &];
mus = {1/3, 7/5, -11/13, -1};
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
along[b_, x_] := Module[{T2, ok},
   If[EFormQ[b[x], ep], Return[True]];
   Transform[b, Rookie[b, x, ep, monic[b[x], x]]]; genBalance[b, x];
   ok = EFormQ[b[x], ep];
   If[!ok, Do[T2 = Quiet[FactorOut[b[x], x, ep, mu] /. _C -> 1];
       If[MatrixQ[T2] && Quiet[Det[T2]] =!= 0 && FreeQ[T2, x] && EFormQ[Together[Transform[b[x], T2, x]], ep], Transform[b, T2]; ok = True; Break[]], {mu, mus}]];
   ok];
(* replay and print *)
f = OpenWrite[FileNameJoin[{out, "inspect_2x2_steps_ffb.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
resid[m_, x_] := Table[{x0, Factor /@ Eigenvalues[If[x0 === Infinity, Together[-SeriesCoefficient[(m /. x -> 1/x)/x, {x, 0, 0}]],
      Together[SeriesCoefficient[(x - x0) m, {x, x0, 0}]]]]}, {x0, pts[m, x]}];
show[b_, label_] := (w2["\n-- ", label, " --"];
   Do[w2["EFormQ along ", ToString[v], ": ", ToString[EFormQ[b[v], ep]]], {v, vars}];
   Do[w2["A_", ToString[v], " = ", ToString[InputForm[Map[Factor, b[v], {2}]]]], {v, vars}];
   Do[w2["denominators in ", ToString[v], ": ", ToString[InputForm[Select[Denominators[b[v]], !FreeQ[#, v] &]]]], {v, vars}];
   Do[w2["residue eigenvalues along ", ToString[v], ": ", ToString[InputForm[resid[b[v], v]]]], {v, vars}]);
NewDSystem[b1, Thread[vars -> (An[[#, {16, 17}, {16, 17}]] & /@ Range[3])]];
along[b1, s]; along[b1, t]; show[b1, "block {16,17} after the s and t steps"];
NewDSystem[b2, Thread[vars -> (An[[#, {23, 24}, {23, 24}]] & /@ Range[3])]];
along[b2, s]; show[b2, "block {23,24} after the s step"];
along[b2, t]; show[b2, "block {23,24} after the t step"];
along[b2, w]; show[b2, "block {23,24} after the w step (end of round 1)"];
Close[f];
