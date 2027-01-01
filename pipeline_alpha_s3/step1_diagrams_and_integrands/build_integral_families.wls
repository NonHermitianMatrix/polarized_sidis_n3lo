(* x85_families (2026-12-06, item 158): census keys (x83: canonical independent line sets) -> complete nine-line families.
   Greedy cover: keys by decreasing size; a key already contained in a family (x84 findFam: relabeling T and shifts) is covered;
   otherwise it is completed to nine independent lines (added lines: directions l1, l2 at points already used by the key,
   then l1 - l2 at 0, then cube points) and becomes a new family.  P1, P2, P3 first (existing reductions and boundary data).
   output allch_e/families.m (x84 input) and allch_e/families_cover.m (key -> family) *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
cen = Get[odir <> "allch_e/census_raw.m"]; keys = cen["keys"];
keys = Select[keys, FreeQ[#, "no planar labeling"] &];
zpart[{{a_, b_}, c_}] := Join[{a^2, 2 a b, b^2}, -2 a c, -2 b c];
Ts = Select[Tuples[{-1, 0, 1}, {2, 2}], Abs[Det[#]] == 1 &];
nrm[{d_, c_}] := If[d[[1]] < 0 || (d[[1]] == 0 && d[[2]] < 0), {-d, -c}, {d, c}];
act[{d_, c_}, T_, v_] := nrm[{d . T, c - d . v}];
inFam[ls_, fl_] := Catch[Do[Module[{img = nrm[{#[[1]] . T, {0, 0, 0}}][[1]] & /@ ls, j0, cand},
      If[SubsetQ[fl[[All, 1]], img],
       j0 = SelectFirst[Range[2, Length[ls]], Det[{ls[[1, 1]], ls[[#, 1]]}] != 0 &, None];
       If[j0 === None, Throw[False, "in"]];
       cand[i_] := With[{sg = If[ls[[i, 1]] . T === img[[i]], 1, -1]}, ls[[i, 2]] - sg # & /@ Cases[fl, {img[[i]], c_} :> c]];
       Do[With[{v = Inverse[{ls[[1, 1]], ls[[j0, 1]]}] . {a, b}},
          If[AllTrue[Flatten[v], IntegerQ] && SubsetQ[fl, act[#, T, v] & /@ ls], Throw[True, "in"]]], {a, cand[1]}, {b, cand[j0]}]]], {T, Ts}];
   False, "in"];
cube = Tuples[{0, 1}, 3] /. {a_, b_, c_} :> {a, b, -c};        (* subset sums of p, q, -k *)
complete[ls_] := Module[{fl = ls, pts = Union[ls[[All, 2]]], cands},
   cands = Join[Flatten[Table[{{d, c}}, {c, pts}, {d, {{1, 0}, {0, 1}}}], 2], {{{1, -1}, {0, 0, 0}}},
     Flatten[Table[{{d, c}}, {c, cube}, {d, {{1, 0}, {0, 1}, {1, -1}}}], 2]];
   Do[If[Length[fl] < 9 && ! MemberQ[fl, cd] && MatrixRank[zpart /@ Append[fl, cd]] == Length[fl] + 1, AppendTo[fl, cd]], {cd, cands}];
   If[Length[fl] == 9, fl, $Failed]];
(* extend the existing list (stable names) when it exists *)
fams = If[FileExistsQ[odir <> "allch_e/families.m"], Get[odir <> "allch_e/families.m"], Get[odir <> "allch_e/fam_p123.wl"]];
cover = <||>; nNew = 0; nOld = Max[0, ToExpression[StringDrop[#, 1]] & /@ Select[Keys[fams], StringStartsQ[#, "F"] &]];
Do[Module[{ls = k[[All, 1]], hit},
   hit = SelectFirst[Keys[fams], inFam[ls, fams[#]] &, None];
   If[hit === None, With[{f = complete[ls]},
      If[f === $Failed, Print["cannot complete ", k]; Continue[]];
      nNew++; hit = "F" <> ToString[nOld + nNew]; fams[hit] = f]];
   cover[k] = hit], {k, SortBy[keys, -Length[#] &]}];
Print["keys ", Length[keys], " -> families ", Length[fams], " (new ", nNew, ")  [", Round[AbsoluteTime[] - t0], " s]"];
Print["keys per family: ", SortBy[Tally[Values[cover]], -#[[2]] &]];
Do[Print["  ", f, ": ", Sort[fams[f]]], {f, Keys[fams]}];
Put[fams, odir <> "allch_e/families.m"]; Put[cover, odir <> "allch_e/families_cover.m"];
