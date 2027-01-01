(* map_to_families.wls: Maps the diagrams of one set to the integral families. *)
(* map_to_families (2026-12-24) = x84c_pfmap with the expansion done on the numerators of the raw coefficients only (see the comment in
   doDiag; measured on gg_LO and gg_L22 diagram 954: expansion and collection 205 s -> 78 s and 618 s -> 350 s, same result at a random
   point for all 36000 entries), and an optional 6th argument rev.  Output files and markers as x84c. *)
(* x84c_pfmap (2026-12-23) = x84b_pfmap with compressed, pre-bucketed output and completion markers (see the comment at the output loop);
   read by y48_famsum.wls. *)
(* x84b_pfmap (2026-12-23) = map_diagrams_to_integral_families with a stride selection of the diagrams (see the comment at the file list). *)
(* map_diagrams_to_integral_families (2026-12-06, item 158): raw diagram (x81) -> family integrals, no FeynCalc.
   (1) partial fractions of the loop lines: a null vector lam of the z-parts gives sum lam_i D_i = C;
       C != 0: 1 = sum (lam_i/C) D_i (one power fewer per term); C == 0: D_j = -sum_{i!=j} (lam_i/lam_j) D_i, 1/(D_j X) -> one
       line of the relation fewer, D_j one power more (Leinartas).  Recursion with memo on the multiset of lines.
   (2) each independent term is mapped by l = T.l' + v (T integer, |det| = 1; v lattice points) into a family of
       allch_e/families.m (list of nine lines {direction, point}); z = scalar products of l are affine in z' and z' is affine
       in the nine family propagators: numerator -> polynomial in the propagators -> index vectors.
   usage: map_diagrams_to_integral_families.wls <rawdir> [first last  (diagram numbers)]  -> pf_<rawdir>/d####.m = <|fam -> <|lab -> {{index vector, coeff}..}|>|>  *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; rdir = args[[1]];
ext = {pi, qi, ki};
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2}, {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
lineOf[m_] := Module[{a = Coefficient[m, l1], b = Coefficient[m, l2], c},
   c = -(Coefficient[Expand[m - a l1 - b l2], #] & /@ ext);
   If[a < 0 || (a == 0 && b < 0), {{-a, -b}, -c}, {{a, b}, c}]];
zpart[{{a_, b_}, c_}] := Join[{a^2, 2 a b, b^2}, -2 a c, -2 b c];
cst[{_, c_}] := c . gram . c;
form[ln_] := Append[zpart[ln], cst[ln]];             (* D = form . {z1..z9, 1}, z = (l1.l1, l1.l2, l2.l2, l1.p, l1.q, l1.k, l2.p, l2.q, l2.k) *)
(* ---- (1) partial fractions: argument = sorted list {{line, power}..}; result = list {{multiset, coefficient}..} *)
pf[ms_] := pf[ms] = Module[{ls = ms[[All, 1]], ns, lam, C, j, out},
   ns = NullSpace[Transpose[zpart /@ ls]];
   If[ns === {}, {{ms, 1}},
    lam = First[ns]; C = Together[lam . (cst /@ ls)];
    out = If[C =!= 0,
      Table[If[lam[[i]] == 0, Nothing, {lower[ms, i], lam[[i]]/C}], {i, Length[ls]}],
      j = Last[Flatten[Position[lam, x_ /; x != 0]]];
      Table[If[i == j || lam[[i]] == 0, Nothing, {raise[lower[ms, i], ls[[j]]], -lam[[i]]/lam[[j]]}], {i, Length[ls]}]];
    Normal[Merge[Flatten[Function[tm, (#[[1]] -> #[[2]] tm[[2]]) & /@ pf[tm[[1]]]] /@ out], Together[Total[#]] &]] /. Rule -> List]];
lower[ms_, i_] := Sort[DeleteCases[ReplacePart[ms, {i, 2} -> ms[[i, 2]] - 1], {_, 0}]];
raise[ms_, ln_] := Sort[ms /. {ln, p_} :> {ln, p + 1}];
(* ---- (2) families and maps *)
fams = Get[odir <> "allch_e/families.m"];           (* <|name -> {nine lines {{a,b},c}}|> *)
famForm = Map[form, fams, {2}];
famInv = Map[Inverse[#[[All, ;; 9]]] &, famForm];
Ts = Select[Tuples[{-1, 0, 1}, {2, 2}], Abs[Det[#]] == 1 &];
nrm[{d_, c_}] := If[d[[1]] < 0 || (d[[1]] == 0 && d[[2]] < 0), {-d, -c}, {d, c}];
act[{d_, c_}, T_, v_] := nrm[{d . T, c - d . v}];
(* {name, T, v} with every term line mapped onto a family line: d.v = c - sigma cF fixed by two independent lines *)
findFam[ls_] := findFam[ls] = Catch[Do[Module[{fl = fams[name], img, i0 = 1, j0, cand},
      img = nrm[{#[[1]] . T, {0, 0, 0}}][[1]] & /@ ls;
      If[SubsetQ[fl[[All, 1]], img],
       j0 = SelectFirst[Range[2, Length[ls]], Det[{ls[[1, 1]], ls[[#, 1]]}] != 0 &, None];
       If[j0 === None, Throw[{"single chain", ls}, "fam"]];
       cand[i_] := With[{sg = If[ls[[i, 1]] . T === img[[i]], 1, -1]}, ls[[i, 2]] - sg # & /@ Cases[fl, {img[[i]], c_} :> c]];
       Do[With[{v = Inverse[{ls[[i0, 1]], ls[[j0, 1]]}] . {a, b}},
          If[AllTrue[Flatten[v], IntegerQ] && SubsetQ[fl, act[#, T, v] & /@ ls], Throw[{name, T, v}, "fam"]]],
        {a, cand[i0]}, {b, cand[j0]}]]], {name, Keys[fams]}, {T, Ts}]; $Failed, "fam"];
(* z (old) as affine functions of z' (new) for l = T.l' + v: basis (l1', l2', p, q, k) *)
zOld[T_, {v1_, v2_}] := Module[{B, e1, e2},
   B = ArrayFlatten[{{{{zp[1], zp[2]}, {zp[2], zp[3]}}, {{zp[4], zp[5], zp[6]}, {zp[7], zp[8], zp[9]}}},
      {Transpose[{{zp[4], zp[5], zp[6]}, {zp[7], zp[8], zp[9]}}], gram}}];
   e1 = Join[T[[1]], v1]; e2 = Join[T[[2]], v2];
   Expand[{e1 . B . e1, e1 . B . e2, e2 . B . e2, e1 . B . {0, 0, 1, 0, 0}, e1 . B . {0, 0, 0, 1, 0}, e1 . B . {0, 0, 0, 0, 1},
    e2 . B . {0, 0, 1, 0, 0}, e2 . B . {0, 0, 0, 1, 0}, e2 . B . {0, 0, 0, 0, 1}}]];
(* random point: large random rationals (a small integer range hit zero propagators -> Indeterminate, diagrams 1634, 3733) *)
rq := RandomInteger[{-10^7, 10^7}]/RandomInteger[{10^3, 10^4}];
rpt := Join[Thread[Array[z, 9] -> Table[rq, 9]], Thread[Array[zp, 9] -> Table[rq, 9]],
   {Q2 -> 7, s -> 23, t -> -5, s23 -> 3, SUNN -> 3, Nf -> 5, cm1 -> 1/3, cm2 -> 2/7, D -> 4 - 2/11, ca -> 2/3, cb -> 3/5, cc -> 5/7}];
Dv[ln_] := form[ln] . Append[Array[z, 9], 1];
(* a difference vanishes at a non-degenerate random point (re-drawn while the point is degenerate) *)
gateOK[ex_] := Module[{v = Indeterminate, n = 0}, While[! NumericQ[v] && n < 5, v = Quiet[Together[ex /. rpt]]; n++]; v === 0];
(* ---- one diagram, with two pointwise gates: the partial fractions, and per term the map (integrand in z' = family form) *)
doDiag[d_] := Catch[Module[{ms = Sort[Tally[lineOf /@ d["den"]]], terms, acc = <||>},
    terms = pf[ms];
    If[! gateOK[Total[#[[2]]/Times @@ (Dv[#[[1]]]^#[[2]] & /@ #[[1]]) & /@ terms] - 1/Times @@ (Dv[#[[1]]]^#[[2]] & /@ ms)],
     Throw[{"partial fractions wrong", ms}, "bad"]];
    Do[Module[{tl = tm[[1]], ff, name, T, v, e, zo, zsub, fl},
       (* lines along a single direction (or none): the other loop integral is scaleless -> 0 *)
       If[tl === {} || MatrixRank[tl[[All, 1, 1]]] < 2, nZero++; Continue[]];
       ff = findFam[tl[[All, 1]]];
       If[ff === $Failed || ! FreeQ[ff, "single chain"], Throw[{"no family", tl, ff}, "bad"]];
       {name, T, v} = ff; fl = fams[name];
       e = ConstantArray[0, 9];
       Do[e[[First[First[Position[fl, act[x[[1]], T, v], {1}, 1]]]]] += x[[2]], {x, tl}];
       zo = zOld[T, v];
       zsub = Thread[Array[z, 9] -> (zo /. Thread[Array[zp, 9] -> famInv[name] . (Array[fF, 9] - famForm[name][[All, 10]])])];
       (* x84e: the raw coefficients are (expanded polynomial)/(short factored denominator); per denominator the numerators alone are
          substituted, expanded and collected (a pure polynomial), the denominator is put back on the collected coefficients *)
       Do[KeyValueMap[Function[{den, lst}, Module[{n0 = Total[(Numerator[#[[2]]] Times @@ (Array[z, 9]^#[[1]])) & /@ lst], p, cr},
            p = Expand[n0 /. zsub];
            If[p =!= 0, cr = CoefficientRules[p, Array[fF, 9]];
             (* gate: integrand at a random z' *)
             With[{fv = famForm[name] . Append[Array[zp, 9], 1]},
              If[! gateOK[(n0 /. Thread[Array[z, 9] -> zo]) / Times @@ ((Dv[#[[1]]] /. Thread[Array[z, 9] -> zo])^#[[2]] & /@ tl)
                   - Total[#[[2]] Times @@ (fv^(#[[1]] - e)) & /@ cr]], Throw[{"map wrong", name, tl}, "bad"]]];
             If[! KeyExistsQ[acc, name], acc[name] = <|"G" -> {}, "PP" -> {}|>];
             acc[[name, lab]] = Join[acc[[name, lab]], {e - #[[1]], tm[[2]] d["tree"] #[[2]]/den} & /@ cr]]]],
          GroupBy[d["num"][lab], Denominator[#[[2]]] &]], {lab, {"G", "PP"}}]],
     {tm, terms}];
    Map[Normal[Merge[Rule @@@ #, Together[Total[#]] &]] /. Rule -> List &, acc, {2}]], "bad"];
nZero = 0; files = FileNames["d*.m", odir <> rdir];
(* range by diagram number (d####.m), not by position: positions shift while x81 is still writing files *)
If[Length[args] >= 3, files = Select[files, ToExpression[args[[2]]] <= ToExpression[StringDrop[FileBaseName[#], 1]] <= ToExpression[args[[3]]] &]];
(* x84b: optional 4th and 5th argument K, i: only the diagram numbers n with Mod[n - i, K] = 0, so that the heavy diagrams (they sit
   next to each other in the list) are spread over the K tasks (chunks of the range version: 18 min to more than 5 h) *)
If[Length[args] >= 5, files = Select[files, Mod[ToExpression[StringDrop[FileBaseName[#], 1]] - ToExpression[args[[5]]], ToExpression[args[[4]]]] == 0 &]];
(* x84e: optional 6th argument rev: the list is taken from the end (a helper for a stride that another task works on from the start) *)
If[Length[args] >= 6 && args[[6]] === "rev", files = Reverse[files]];
pdir = odir <> "pf_" <> rdir <> "/"; If[! DirectoryQ[pdir], CreateDirectory[pdir]];
(* x84c: output.  The entries {family, projection, index vector} -> coefficient (the keys of the family sum) of one diagram go into nB = 16
   files d####_b<k>.wxf, k = CRC32(key) mod 16 (compressed binary: about 1/6 of the text, read without parsing); the sum part w of nw
   (nw a multiple of 16) then reads only the files with k = (w - 1) mod 16.  Every file is written under a temporary name and renamed;
   d####.done is written last, d####.zero marks a diagram with an empty numerator, so that done + zero = raw diagrams is the test of
   completeness.  A text file d####.m of x84/x84b that reads correctly is converted, not recomputed. *)
nB = 16; bkt[k_] := Mod[Hash[ToString[k, InputForm], "CRC32"], nB];
putAtomic[file_, ex_] := With[{tmp = file <> ".tmp" <> ToString[$ProcessID]}, Export[tmp, ex, "WXF", PerformanceGoal -> "Size"];
   If[FileExistsQ[file], DeleteFile[file]]; RenameFile[tmp, file]];
writeB[base_, idx_, r_] := Module[{ent},
   ent = GroupBy[Flatten[KeyValueMap[Function[{fam, rr}, Table[{fam, lab, x[[1]]} -> x[[2]], {lab, Keys[rr]}, {x, rr[lab]}]], r]], bkt[First[#]] &];
   Do[putAtomic[base <> "_b" <> ToString[b] <> ".wxf", Lookup[ent, b, {}]], {b, 0, nB - 1}];
   Put[<|"Index" -> idx, "entries" -> Total[Length /@ Values[ent]], "families" -> Keys[r]|>, base <> ".done"]];
Do[Module[{d, r, t1 = AbsoluteTime[], base = pdir <> FileBaseName[f], old},
   If[FileExistsQ[base <> ".done"] || FileExistsQ[base <> ".zero"], Continue[]];   (* done before *)
   If[FileExistsQ[base <> ".m"], old = Quiet[Get[base <> ".m"]];
    If[AssociationQ[old] && AssociationQ[old["res"]], writeB[base, old["Index"], old["res"]];
     Print["  diagram ", old["Index"], ": converted from the text file, ", Round[AbsoluteTime[] - t1, 0.1], " s"]; Continue[]]];
   d = Get[f];
   If[! AssociationQ[d] || ! KeyExistsQ[d, "num"], Print["  ", FileNameTake[f], ": raw file not readable"]; Continue[]];
   If[Total[Length /@ Values[d["num"]]] == 0, Put[d["Index"], base <> ".zero"]; Continue[]];
   r = doDiag[d];
   If[! AssociationQ[r], Print["  diagram ", d["Index"], ": FAILED ", InputForm[Short[r, 5]]]; Continue[]];
   writeB[base, d["Index"], r];
   Print["  diagram ", d["Index"], ": ", Round[AbsoluteTime[] - t1, 0.1], " s, families ", Keys[r]]], {f, files}];
Print["done; scaleless partial-fraction terms dropped: ", nZero, "  [", Round[AbsoluteTime[] - t0], " s]"];
