(* x83_census (2026-12-06, item 158): line sets of all raw diagrams (x81) -> canonical graph keys and partial-fraction structure.
   A line is (a l1 + b l2 - c)^2, c a lattice point of p, q, k (item 74(a): chains seeing cube points).  Every two-loop graph has
   at most three chains (directions l1, l2, l1-l2 up to relabeling).  Key = minimum over the integer relabelings T (entries
   -1,0,1, |det| = 1, image directions in {l1, l2, l1-l2}) and the shifts (one point of chain l1 and of chain l2 to 0) of the sorted
   list {direction, point, power}.  Rank of the nine-dimensional z-parts; relations sum lam_i D_i = C (C = 0: homogeneous).
   Bases (maximal independent subsets) give the partial-fraction outcomes; their canonical keys are the families needed.
   usage: x83_census.wls dir1 dir2 ...   (raw_qq_UU ...) -> allch_e/census_raw.m *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
dirs = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
ext = {pi, qi, ki};
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2}, {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
(* line -> {{a, b}, c} with c the point (coordinates in p, q, k), sign-normalised direction *)
lineOf[m_] := Module[{a = Coefficient[m, l1], b = Coefficient[m, l2], c},
   c = -(Coefficient[Expand[m - a l1 - b l2], #] & /@ ext);
   If[a < 0 || (a == 0 && b < 0), {{-a, -b}, -c}, {{a, b}, c}]];
zpart[{{a_, b_}, c_}] := Join[{a^2, 2 a b, b^2}, -2 a c, -2 b c];   (* l.c in the basis p, q, k: coordinates as row vectors *)
cst[{{a_, b_}, c_}] := c . gram . c;
dirsOK = {{1, 0}, {0, 1}, {1, -1}};
Ts = Select[Tuples[{-1, 0, 1}, {2, 2}], Abs[Det[#]] == 1 &];
nrm[{d_, c_}] := If[d[[1]] < 0 || (d[[1]] == 0 && d[[2]] < 0), {-d, -c}, {d, c}];
(* relabel l = T.l' (no shift), then shift in the new frame l' -> l' + u: point c -> c - dn.u; u fixed by putting one point of
   chain l1' (else of l1'-l2' given u2) and of chain l2' (else of l1'-l2' given u1) at the origin: covariant candidates *)
canonKey[lines_] := Module[{cands = {}},   (* lines: {{d, c}, power} *)
   Do[Module[{img0 = nrm[{#[[1]] . T, #[[2]]}] & /@ lines[[All, 1]], pw = lines[[All, 2]], p1, p2, p3, us},
      If[AllTrue[img0[[All, 1]], MemberQ[dirsOK, #] &],
       p1 = Union[Cases[img0, {{1, 0}, c_} :> c]]; p2 = Union[Cases[img0, {{0, 1}, c_} :> c]]; p3 = Union[Cases[img0, {{1, -1}, c_} :> c]];
       us = Which[p1 =!= {} && p2 =!= {}, Tuples[{p1, p2}],
         p1 =!= {}, Flatten[Table[{u1, u1 - c3}, {u1, p1}, {c3, If[p3 === {}, {{0, 0, 0}}, p3]}], 1],
         p2 =!= {}, Flatten[Table[{c3 + u2, u2}, {u2, p2}, {c3, If[p3 === {}, {{0, 0, 0}}, p3]}], 1],
         True, {{{0, 0, 0}, {0, 0, 0}}}];
       Do[AppendTo[cands, Sort[MapThread[{nrm[{#1[[1]], #1[[2]] - #1[[1]] . u}], #2} &, {img0, pw}]]], {u, us}]]], {T, Ts}];
   If[cands === {}, {"no planar labeling", Sort[lines]}, First[Sort[cands]]]];
(* rank and relations of a set of distinct lines *)
relations[ls_] := Module[{M = zpart /@ ls, ns},
   ns = NullSpace[Transpose[M]];
   {MatrixRank[M], Together[# . (cst /@ ls)] & /@ ns}];
bases[ls_, r_] := Select[Subsets[ls, {r}], MatrixRank[zpart /@ #] == r &];
data = <||>; nd = 0;
Do[Do[Module[{d = Get[f], ls, cnt},
     If[AssociationQ[d] && KeyExistsQ[d, "den"] && Total[Length /@ Values[d["num"]]] > 0,
      nd++; cnt = Tally[lineOf /@ d["den"]];
      data[{dir, d["Index"]}] = cnt]], {f, FileNames["d*.m", odir <> dir]}], {dir, dirs}];
Print["diagrams with a non-zero integrand: ", nd, "  [", Round[AbsoluteTime[] - t0], " s]"];
sets = GroupBy[Normal[data], Last -> First];      (* distinct line sets (with powers) -> diagrams *)
Print["distinct line sets: ", Length[sets]];
res = Association[KeyValueMap[Function[{ls, who}, Module[{lines = ls[[All, 1]], rel, key, bk},
       rel = relations[lines];
       key = canonKey[ls];
       bk = If[rel[[1]] < Length[lines], Union[canonKey[{#, 1} & /@ #] & /@ bases[lines, rel[[1]]]], {canonKey[{#, 1} & /@ lines]}];
       ls -> <|"who" -> who, "n" -> Length[lines], "rank" -> rel[[1]], "homog" -> Count[rel[[2]], 0], "key" -> key, "baseKeys" -> bk|>]], sets]];
Print["sets by {lines, rank}: ", SortBy[Tally[{#["n"], #["rank"]} & /@ Values[res]], First]];
Print["sets with a homogeneous relation: ", Count[Values[res], x_ /; x["homog"] > 0]];
Print["no planar labeling: ", Count[Values[res], x_ /; ! FreeQ[x["key"], "no planar labeling"]]];
keys = Union[Flatten[Values[res][[All, "baseKeys"]], 1]];
Print["distinct canonical independent keys (bases): ", Length[keys], "; by size ", Sort[Tally[Length /@ keys]]];
(* maximal keys: not contained in another key after relabeling: containment test by canonical keys of subsets is costly;
   report the ones of maximal size per chain-point-count signature *)
sig[k_] := Sort[Tally[k[[All, 1, 1]]]];
Print["chain signatures of keys (direction -> number of lines): ", Sort[Tally[sig /@ keys], #1[[2]] > #2[[2]] &][[;; Min[25, Length[Union[sig /@ keys]]]]]];
Put[<|"res" -> res, "keys" -> keys|>, odir <> "allch_e/census_raw.m"];
Print["done  [", Round[AbsoluteTime[] - t0], " s]"];
