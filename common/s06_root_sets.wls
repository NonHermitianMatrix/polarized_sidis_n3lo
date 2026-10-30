(* s06 (decision D19, rationalize per sector): the square roots each sector's differential equation needs. A sector
   couples to lower sectors through nonzero off-diagonal blocks of A; its closed subsystem is itself plus every sector
   reachable downwards, so its root set is the union of the normalization roots (master -> radicands, recomputed as in
   s06_inspect_root_masters.wls) over that set. Prints every distinct root set with the sectors that need it.
   Run: FAMILY=<family> math -script common/s06_root_sets.wls   Output: s06_result/fam/<family>/root_sets.m *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; A = dm["A"]; vars = dm["vars"]; ms = dm["masters"]; n = Length[ms];
ep = First@Cases[A, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
secOf = Flatten[Position[#[[2]], _?Positive]] & /@ ms;
blocks = Range @@@ (({First[#], Last[#]} &) /@ (Flatten /@ Map[Position[secOf, #] &, DeleteDuplicates[secOf]]));
nb = Length[blocks];
A0 = Map[Together, A /. ep -> 0, {3}];
dlogFit[form_] := Module[{ls, c, eqs, sol},
   ls = DeleteDuplicates@Select[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ form], !FreeQ[#, Alternatives @@ vars] &];
   If[ls === {}, Return[If[AllTrue[form, Together[#] === 0 &], 0, $Failed]]];
   eqs = Flatten@Table[CoefficientRules[Numerator[Together[form[[v]] - Sum[c[l] D[ls[[l]], vars[[v]]]/ls[[l]], {l, Length[ls]}]]], vars][[All, 2]], {v, Length[vars]}];
   sol = Solve[Thread[eqs == 0], Table[c[l], {l, Length[ls]}]];
   If[sol === {}, $Failed, (Total[Table[c[l] Log[ls[[l]]], {l, Length[ls]}]] /. First[sol]) /. c[_] -> 0]];
tri = Select[Range[nb], Function[b, Module[{ii = blocks[[b]], e}, e = Flatten[Table[If[i =!= k && AnyTrue[Range[3], Function[v, A0[[v, i, k]] =!= 0]],
        DirectedEdge[k, i], Nothing], {i, ii}, {k, ii}]]; e === {} || AcyclicGraphQ[Graph[ii, e]]]]];
rootsOfBlock = Table[If[MemberQ[tri, b], DeleteDuplicates@Flatten@Table[With[{p = dlogFit[A0[[All, i, i]]]},
        If[p === $Failed, {}, Cases[PowerExpand[Exp[p]], Power[r_, _Rational] :> Factor[r], {0, Infinity}]]], {i, blocks[[b]]}], {}], {b, nb}];
(* coupling graph: block b -> block c (c below b) if any entry A[v, blocks[b], blocks[c]] is nonzero *)
edges = Flatten@Table[If[c < b && AnyTrue[Flatten[A[[All, blocks[[b]], blocks[[c]]]]], # =!= 0 &], DirectedEdge[b, c], Nothing], {b, nb}, {c, nb}];
g = Graph[Range[nb], edges];
below[b_] := VertexOutComponent[g, b];
sets = Table[DeleteDuplicates[Flatten[rootsOfBlock[[below[b]]]]], {b, nb}];
pr["TOOL family ", famName, ": ", nb, " sectors; sectors needing roots themselves: ", Select[Range[nb], rootsOfBlock[[#]] =!= {} &]];
grouped = GroupBy[Range[nb], Sort[sets[[#]]] &];
KeyValueMap[pr["ROOT SET (", Length[#1], " roots) ", InputForm[#1], "\n    needed by sectors ", #2, " (masters ", Flatten[blocks[[#2]]], ")"] &, grouped];
Put[<|"blocks" -> blocks, "rootsOfBlock" -> rootsOfBlock, "below" -> Table[below[b], {b, nb}], "rootSets" -> sets|>, FileNameJoin[{out, "root_sets.m"}]];
pr["DONE root sets"];
