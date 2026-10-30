(* s06 diagnostic: which masters need which square root? For every master of a sector whose eps^0 block is triangular
   (the masters whose diagonal entry is a normalization, as in s06_eps0_removal.wls), the radicands of its diagonal
   normalization exp(potential); with its integral, its sector and whether it was put in by the basis repair.
   Run: FAMILY=<family> math -script common/s06_inspect_root_masters.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; A = dm["A"]; vars = dm["vars"]; ms = dm["masters"]; n = Length[ms];
ep = First@Cases[A, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
replaced = If[KeyExistsQ[dm, "replacements"], #[[2]] & /@ dm["replacements"], {}];
secOf = Flatten[Position[#[[2]], _?Positive]] & /@ ms;
blocks = Range @@@ (({First[#], Last[#]} &) /@ (Flatten /@ Map[Position[secOf, #] &, DeleteDuplicates[secOf]]));
A0 = Map[Together, A /. ep -> 0, {3}];
dlogFit[form_] := Module[{ls, c, eqs, sol},
   ls = DeleteDuplicates@Select[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ form], !FreeQ[#, Alternatives @@ vars] &];
   If[ls === {}, Return[If[AllTrue[form, Together[#] === 0 &], 0, $Failed]]];
   eqs = Flatten@Table[CoefficientRules[Numerator[Together[form[[v]] - Sum[c[l] D[ls[[l]], vars[[v]]]/ls[[l]], {l, Length[ls]}]]], vars][[All, 2]], {v, Length[vars]}];
   sol = Solve[Thread[eqs == 0], Table[c[l], {l, Length[ls]}]];
   If[sol === {}, $Failed, (Total[Table[c[l] Log[ls[[l]]], {l, Length[ls]}]] /. First[sol]) /. c[_] -> 0]];
tri = Select[blocks, Function[ii, Module[{e = Flatten[Table[If[i =!= k && AnyTrue[Range[3], Function[v, A0[[v, i, k]] =!= 0]], DirectedEdge[k, i], Nothing], {i, ii}, {k, ii}]]},
     e === {} || AcyclicGraphQ[Graph[ii, e]]]]];
Do[With[{p = dlogFit[A0[[All, i, i]]]},
    If[p =!= $Failed, With[{rs = DeleteDuplicates[Cases[PowerExpand[Exp[p]], Power[r_, _Rational] :> Factor[r], {0, Infinity}]]},
      If[rs =!= {}, pr["MASTER ", i, " ", InputForm[ms[[i, 2]]], " sector ", secOf[[i]], If[MemberQ[replaced, ms[[i, 2]]], " (from the basis repair)", ""],
        ": radicands ", InputForm[rs]]]]]], {i, Flatten[tri]}];
pr["DONE root masters"];
