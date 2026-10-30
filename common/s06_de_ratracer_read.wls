(* s06 DE via RatRacer, reader: CO[dv@j, master@k] (ratracer_A.txt of s06_de_ratracer.sh) -> A_v[i, k] with
   (v, i) = j-th entry of the amplitude map (amplitudes_DE.m of DE_MODE=amplitudes s06_de_points.wls) and master@k = the
   k-th integral of the basis file 'preferred' (matched to the map's masters by index), d -> 4 - 2 ep.
   Run: FAMILY=<family> [KIRA_DIR=<dir>] [DE_SFX=<s>] [DE_REF=<de_matrix file>] math -script common/s06_de_ratracer_read.wls
   Output: de_matrix<DE_SFX>.m (same keys as s06_de_points.wls matrix mode); with DE_REF an exact entry-by-entry check. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
dir = If[StringQ[Environment["KIRA_DIR"]], Environment["KIRA_DIR"], ffbDir];
sfx = If[StringQ[Environment["DE_SFX"]], Environment["DE_SFX"], ""];
map = Get[FileNameJoin[{out, "amplitudes_DE.m"}]];
amps = map["amps"]; ms = map["masters"]; nm = Length[ms]; vars = map["vars"];
idxOf[g_] := g[[2]];
basis = ToExpression["{" <> StringReplace[#, {___ ~~ "[" -> "", "]" ~~ ___ -> ""}] <> "}"] & /@
   Select[ReadList[FileNameJoin[{dir, "preferred"}], String], StringContainsQ[#, "["] &];
gate["basis_equals_map_masters", Sort[basis] === Sort[idxOf /@ ms]];
pos = AssociationThread[idxOf /@ ms, Range[nm]];
txt = Import[FileNameJoin[{dir, "ratracer_A.txt"}], "Text"];
entries = StringCases[txt, "CO[dv@" ~~ j : DigitCharacter .. ~~ ",master@" ~~ k : DigitCharacter .. ~~ "]" ~~ Whitespace ~~ "=" ~~ e : Shortest[__] ~~ ";" :>
    {ToExpression[j], ToExpression[k], e}];
pr["TOOL entries read: ", Length[entries], "; derivatives ", Length[amps], "; masters ", nm];
dK = Symbol["d"]; ep = Symbol["ep"];
A = ConstantArray[0, {3, nm, nm}];
Scan[With[{v = amps[[#[[1]], 1]], i = amps[[#[[1]], 2]], k = pos[basis[[#[[2]]]]]},
    A[[v, i, k]] = Together[ToExpression[#[[3]]] /. dK -> 4 - 2 ep]] &, entries];
gate["entries_complete", Length[entries] > 0 && AllTrue[entries, 1 <= #[[1]] <= Length[amps] && 1 <= #[[2]] <= nm &]];
unreduced = DeleteDuplicates@StringCases[txt, "CO[dv@" ~~ DigitCharacter .. ~~ "," ~~ x : Except[{"m", "]"}] ~~ y : Shortest[___] ~~ "]" ~~ Whitespace ~~ "=" :> x <> y];
pr["TOOL outputs on integrals that are not masters (unreduced): ", Length[unreduced], If[unreduced === {}, "", " e.g. " <> ToString[Take[unreduced, UpTo[3]]]]];
gate["no_unreduced_integrals", unreduced === {}];
kinv = Alternatives @@ vars;
mixed = Select[DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A]], !FreeQ[#, ep] && !FreeQ[#, kinv] &];
pr["TOOL mixed ep-kinematic denominator factors: ", Length[mixed]];
gate["eps_factorized_denominators", mixed === {}];
(* exact check points where no denominator of A vanishes (a random point on a pole gave 1/0 for rv126) *)
dens = DeleteDuplicates[Denominator /@ DeleteCases[Flatten[A], 0]];
regularPt[] := Module[{pt}, While[True, pt = Join[Thread[vars -> {RandomInteger[{2, 97}]/RandomInteger[{2, 89}], -RandomInteger[{2, 97}]/RandomInteger[{2, 89}],
       RandomInteger[{2, 97}]/RandomInteger[{2, 89}]}], {ep -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]}];
     If[FreeQ[dens /. pt, 0], Return[pt]]]];
pts = Table[regularPt[], {2}];
(* derivative at an exact point: the other variables are fixed first, then one derivative of a much smaller
   expression (same value as D[m, x] /. pt, without differentiating the full symbolic matrix) *)
dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt;
gate["matrix_integrability_points", And @@ Flatten@Table[
    Together[dAt[A[[a]], vars[[b]], pt] - dAt[A[[b]], vars[[a]], pt] + (A[[a]] /. pt) . (A[[b]] /. pt) - (A[[b]] /. pt) . (A[[a]] /. pt)] === ConstantArray[0, {nm, nm}],
    {a, 3}, {b, a + 1, 3}, {pt, pts}]];
If[StringQ[Environment["DE_REF"]],
  With[{ref = Get[Environment["DE_REF"]]},
    gate["identical_to_reference", ref["masters"] === ms && Count[Flatten[MapThread[Together[#1 - #2] === 0 &, {A, ref["A"]}, 3]], False] === 0]]];
lettersA = Select[DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A]], !FreeQ[#, kinv] && FreeQ[#, ep] &];
pr["TOOL symbolic A {3, ", nm, ", ", nm, "} nonzero ", Count[Flatten[A], Except[0]], "; letters ", Length[lettersA]];
Put[<|"family" -> famName, "vars" -> vars, "Q2" -> 1, "masters" -> ms, "A" -> A, "letters" -> lettersA, "Gates" -> gates, "route" -> "RatRacer"|>,
  FileNameJoin[{out, "de_matrix" <> sfx <> ".m"}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE de ratracer read"];
