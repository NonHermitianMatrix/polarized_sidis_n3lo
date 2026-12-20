(* x97_discsys (2026-12-06, item 165): the subsystem of the slice system that carries the s23 discontinuity.
   h = Disc M obeys the same equation; h vanishes on every master whose sector has no populated threshold exponent below it
   (x96).  So h lives on the upper closure of the populated blocks: masters j reachable from them through B[[j, i]] != 0.
   The closure is a closed subsystem (a row outside cannot depend on a row inside, by construction of the closure).
   Output: Kfam/<fam><suf>_disc.m = <|"Idx" -> master positions, "Masters", "B" -> restricted matrix, "Pop" -> populated blocks|>.
   usage: discontinuity_subsystem.wls <fam> <suf> <populated block numbers of x92, comma separated> *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
pop = ToExpression /@ StringSplit[args[[3]], ","];
dat = Get[odir <> "Kfam/" <> fam <> suf <> "_B.m"]; B = dat["B"]; ms = dat["Masters"]; n = Length[B];
blocks = Get[odir <> "Kfam/" <> fam <> suf <> "_blocks.m"]["Blocks"];
dep = Table[Flatten[Position[B[[All, i]], x_ /; x =!= 0, {1}, Heads -> False]], {i, n}];   (* rows that depend on column i *)
set = Union @@ blocks[[pop]]; new = set;
While[new =!= {}, new = Complement[Union @@ dep[[new]], set]; set = Union[set, new]];
Bd = B[[set, set]];
facs = Union[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[Bd]]];
Print[fam, suf, ": populated blocks ", pop, " (", Length[Union @@ blocks[[pop]]], " masters) -> discontinuity subsystem of ", Length[set], " of ", n, " masters"];
Print["  diagonal blocks inside: ", Count[blocks, b_ /; SubsetQ[set, b]], "; sectors by number of lines: ",
  Sort[Tally[Count[List @@ #, _?Positive] & /@ ms[[set]]]]];
Print["  s23 factors: ", Length[Select[facs, ! FreeQ[#, s23] && FreeQ[#, eps] &]], "; factors with eps: ", InputForm[Select[facs, ! FreeQ[#, eps] &]]];
Print["  pole order at s23 = 0: ", Max[0, Map[With[{y = Together[#]}, If[y === 0, 0, Exponent[Denominator[y], s23, Min] - Exponent[Numerator[y], s23, Min]]] &, Bd, {2}]]];
Put[<|"Idx" -> set, "Masters" -> ms[[set]], "B" -> Bd, "Pop" -> pop|>, odir <> "Kfam/" <> fam <> suf <> "_disc.m"];
