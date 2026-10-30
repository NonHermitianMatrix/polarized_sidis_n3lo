(* s06 measurement for the normalized-basis DE route: how much simpler is the DE after normalizing the masters of
   single-master sectors? For each such master the eps^0 diagonal entry is fitted exactly as sum_l c_l dlog(l) (letters
   = irreducible denominator factors); if all c_l are integers, N_i = prod l^c_l (rational), else N_i = 1. With
   g = N^-1 M: A' = N^-1 A N - N^-1 dN. Prints the degree statistics that set FireFly's probe count, for A and A'.
   Input: DE_FILE (a de_matrix file). Run: FAMILY=<family> DE_FILE=<file> math -script common/s06_inspect_normalized.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
dm = Get[Environment["DE_FILE"]]; A = dm["A"]; vars = dm["vars"]; ms = dm["masters"]; n = Length[ms];
ep = First@Cases[A, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
secOf = Flatten[Position[#[[2]], _?Positive]] & /@ ms;
single = Select[Range[n], Count[secOf, secOf[[#]]] === 1 &];
lowest[e_] := If[e === 0, Infinity, With[{x = Together[e]}, Exponent[Numerator[x], ep, Min] - Exponent[Denominator[x], ep, Min]]];
dlogFit[form_] := Module[{ls, c, eqs, sol},
   ls = DeleteDuplicates@Select[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ form], !FreeQ[#, Alternatives @@ vars] &];
   If[ls === {}, Return[If[AllTrue[form, Together[#] === 0 &], {}, $Failed]]];
   eqs = Flatten@Table[CoefficientRules[Numerator[Together[form[[v]] - Sum[c[l] D[ls[[l]], vars[[v]]]/ls[[l]], {l, Length[ls]}]]], vars][[All, 2]], {v, 3}];
   sol = Solve[Thread[eqs == 0], Table[c[l], {l, Length[ls]}]];
   If[sol === {}, $Failed, Transpose[{ls, Table[c[l], {l, Length[ls]}] /. First[sol] /. c[_] -> 0}]]];
N0 = Table[1, {n}]; nNorm = 0;
Do[With[{d0 = Table[If[lowest[A[[v, i, i]]] >= 0, Together[A[[v, i, i]] /. ep -> 0], $Failed], {v, 3}]},
    If[FreeQ[d0, $Failed], With[{f = dlogFit[d0]}, If[ListQ[f] && AllTrue[f[[All, 2]], IntegerQ],
       N0[[i]] = Times @@ (Power @@@ f); nNorm++]]]], {i, single}];
pr["TOOL masters ", n, "; single-master sectors ", Length[single], "; rationally normalized ", nNorm];
Ap = Table[Together[A[[v, i, k]] N0[[k]]/N0[[i]] - If[i === k, D[N0[[i]], vars[[v]]]/N0[[i]], 0]], {v, 3}, {i, n}, {k, n}];
deg[e_] := Module[{x}, {Exponent[Expand[Numerator[e] /. Thread[vars -> x vars]], x], Exponent[Expand[Denominator[e] /. Thread[vars -> x vars]], x]}];
stats[name_, m_] := With[{fs = DeleteCases[Flatten[m], 0]}, With[{dg = deg /@ fs},
    pr["TOOL ", name, ": nonzero ", Length[fs], "; total degree num/den max ", Max /@ Transpose[dg], " mean ", N[Mean /@ Transpose[dg], 3],
      "; LeafCount total ", LeafCount[fs], "; distinct denominators ", Length[DeleteDuplicates[Denominator /@ fs]]]]];
stats["A (given basis)", A]; stats["A' (single-master sectors normalized)", Ap];
pr["DONE inspect normalized"];
