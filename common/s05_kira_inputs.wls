(* s05 step C1: Kira configs and jobs for every final RR/RV family from step B.
   Top sector = the family's own denominators (the propagators before basis completion);
   cut lines = propagators carrying the mcut marker (set to 0, listed for Kira separately). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
dir = "/u/home/r/rushil/polarized_sidis_n3lo/common/s05_result";
kdir = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira";
$FeynCalcStartupMessages = False; $LoadAddOns = {"FeynHelpers"}; Needs["FeynCalc`"];
fam = Get[FileNameJoin[{dir, "families.m"}]];
gate["families_loaded", AssociationQ[fam]];
manifest = {};
Do[
  Module[{m2, m3, before, final, nden, cuts, topos0, sectors},
   {m2, m3} = fam[kind][[{4, 5}]];
   before = AssociationThread[ToString[#[[1]]] & /@ m2[[2]], Length[#[[2]]] & /@ m2[[2]]];
   final = m3[[2]];
   (* FCLoopBasisFindCompletion appends "C" to the names of the families it completes *)
   base[n_] := With[{x = ToString[n]}, If[KeyExistsQ[before, x], x, StringDrop[x, -1]]];
   gate[kind <> "_denominator_counts_known", And @@ (KeyExistsQ[before, base[#[[1]]]] & /@ final)];
   nden = before[base[#[[1]]]] & /@ final;
   cuts = Flatten@Position[#[[2]], _?(!FreeQ[#, mcut] &), {1}, Heads -> False] & /@ final;
   gate[kind <> "_cut_lines", And @@ (Length[#] === If[kind === "RR", 3, 2] & /@ cuts) &&
     And @@ MapThread[Max[#1] <= #2 &, {cuts, nden}]];
   topos0 = final /. mcut -> 0;
   sectors = Table[{Join[ConstantArray[1, nden[[i]]], ConstantArray[0, Length[final[[i, 2]]] - nden[[i]]]]}, {i, Length[final]}];
   KiraCreateConfigFiles[topos0, sectors, FileNameJoin[{kdir, kind}], KiraMassDimensions -> {Q2 -> 2, s -> 2, t -> 2, w -> 2},
     KiraIncomingMomenta -> {p, q, k1}];
   KiraCreateJobFile[topos0, sectors, ConstantArray[{0, 0}, Length[topos0]], FileNameJoin[{kdir, kind}]];
   manifest = Join[manifest, Table[<|"kind" -> kind, "family" -> ToString[final[[i, 1]]], "denominators" -> nden[[i]],
       "cut_indices" -> cuts[[i]], "propagators" -> Length[final[[i, 2]]]|>, {i, Length[final]}]];
   pr["TOOL ", kind, " families=", Length[final], " denominators per family=", Tally[nden]];
   ], {kind, {"RR", "RV"}}];
Export[FileNameJoin[{dir, "kira_families.json"}], manifest, "RawJSON"];
Export[FileNameJoin[{dir, "kira_inputs_checks.json"}], <|"gates" -> gates|>, "RawJSON"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE C1"];
