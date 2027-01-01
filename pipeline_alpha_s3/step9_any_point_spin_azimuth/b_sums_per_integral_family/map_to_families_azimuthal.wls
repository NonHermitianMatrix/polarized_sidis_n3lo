(* map_to_families_azimuthal.wls: The same map for the azimuthal, lepton-spin and Z, W sets. *)
(* z84_pfmap (2026-12-28) = map_large_diagrams_in_parts with the projection labels taken from the raw file and with claims (pf_<rawdir>/lock/) for dynamic workers. *)
(* map_large_diagrams_in_parts (2026-12-24) = y84_pfmap split by partial-fraction term and without the merge inside a diagram.
   Read off the heavy diagrams (Y84_COUNT on the 29 remaining ones of gg L22, HS, HA): 12 to 16 partial-fraction terms, every term with
   its own map, 4 to 24 numerator groups of 100 to 900 monomials in z: the 2.5 to 3 hours of a diagram are 150 to 400 independent
   expansions done one after another, then a merge of the terms per index vector.
   (1) env Y85_PART = "k K": only the terms number k, k + K, .. of the list are worked; the entries go to pf_<rawdir>/parts/d####_t<k>.wxf.
       env Y85_PART = "join K": the K part files of the diagram are joined, bucketed and written as x84c does (markers as before).
   (2) no merge per index vector inside the diagram: the family sums (y48b, y50, y83) group the entries of all diagrams by key anyway,
       so several entries of one diagram with the same key are summed there; the coefficients are written as the products they are.
   (3) gate A (numerator, a polynomial identity) at a point of small integers instead of large rationals.
   (4) colour is taken out before the expansion.  Read off raw_gg_L22/d1787.m (17 MB): every coefficient of a z-monomial is the expanded
       product (colour polynomial of the diagram) x (polynomial in the kinematics, D and the spin constants), e.g. (1 + cm2)(SUNN^2 - 1)^2
       times the rest: six copies of the same kinematic polynomial.  colSplit writes the numerator of a group as
       sum_b C_b(SUNN, Nf, cm1, cm2) n_b(z; kinematics, D, spin): coefficient rules in the colour variables, and the colour monomials whose
       polynomials are proportional (number ratio, all z-monomials) form one class b.  Only the n_b are substituted and expanded; the
       entries carry C_b as a factor.  Gate C: sum_b C_b n_b against the raw numerator at a point of integers.
   Without Y85_PART: the whole diagram in one process, same output.  Former header follows. *)
(* y84_pfmap (2026-12-24) = map_to_families with the expansion of the numerator done once per map (family, T, v) instead of once per
   partial-fraction term, and the final merge by denominators (see the comments in doDiag and at sumKey).  Reason: the heaviest diagrams
   of the gg sets ran 2.5 to 3 hours each in x84e; the numerator polynomial of a diagram does not depend on the term, and the affine
   substitution z -> family propagators depends on the map alone.  The pointwise gate of x84e (integrand of the term at a random point)
   is split into the same statement in two factors: gate A numerator (per map), gate B lines (per term).
   env Y84_COUNT=1: per diagram only the counts (terms, distinct maps, numerator sizes); nothing is written.  Output as x84e. *)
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
(* y84: sum of fractions by denominators (as sum_azimuthal): numerators of equal denominators are added as polynomials, the remaining
   fractions go on the common denominator built from the factor lists (memo), one Together at the end *)
facOf[den_] := facOf[den] = With[{fl = FactorList[den]}, {Times @@ (Select[fl, NumericQ[#[[1]]] &] /. {x_, e_} :> x^e), Select[fl, ! NumericQ[#[[1]]] &]}];
sumKey[vs_] := Module[{g = GroupBy[vs, Denominator -> Numerator, Total], dens, fl, fac, emax, num},
   g = DeleteCases[g, 0]; If[Length[g] == 0, Return[0]];
   dens = Keys[g]; If[Length[dens] == 1, Return[Together[g[dens[[1]]]/dens[[1]]]]];
   fl = facOf /@ dens; fac = Union[Flatten[fl[[All, 2, All, 1]]]];
   emax = Association[Table[f -> Max[Cases[Flatten[fl[[All, 2]], 1], {f, e_} :> e]], {f, fac}]];
   num = Total[Table[Expand[g[dens[[i]]]/fl[[i, 1]] Times @@ Table[f^(emax[f] - Total[Cases[fl[[i, 2]], {f, e_} :> e]]), {f, fac}]], {i, Length[dens]}]];
   Together[num/(Times @@ KeyValueMap[#1^#2 &, emax])]];
countOnly = Environment["Y84_COUNT"] === "1";
(* y85: gate A is a polynomial identity (no denominators): a point of small integers, no big rational arithmetic *)
rptA := Join[Thread[Array[zp, 9] -> RandomInteger[{-40, 40}, 9]], {Q2 -> 7, s -> 23, t -> -5, s23 -> 3, SUNN -> 3, Nf -> 5, cm1 -> 2, cm2 -> -3, D -> 11, ca -> 2, cb -> 3, cc -> 5}];
gateA[ex_] := (Expand[ex /. rptA]) === 0;
rptC := Join[Thread[Array[z, 9] -> RandomInteger[{-40, 40}, 9]], rptA];
cvC = {SUNN, Nf, cm1, cm2};
(* colSplit[{{powers, coefficient}..}] = {{C_b, n_b}..}, see (4) of the header *)
colSplit[lst_] := Module[{byMu, mus, vecs, basis = {}, cls = {}, pt = rptC, out, raw},
   byMu = GroupBy[Flatten[Function[ent, With[{num = Numerator[ent[[2]]]}, If[! PolynomialQ[num, cvC], Throw[{"colour not polynomial", ent[[1]]}, "bad"]];
         ({#[[1]], ent[[1]] -> #[[2]]}) & /@ CoefficientRules[num, cvC]]] /@ lst, 1], First -> Last];
   mus = Keys[byMu]; vecs = Merge[#, Total] & /@ Values[byMu];
   Do[Module[{vm = vecs[[im]], hit = 0, rr},
      Do[With[{vb = vecs[[basis[[ib]]]]},
        If[hit == 0 && Sort[Keys[vm]] === Sort[Keys[vb]],
         With[{k0 = First[Keys[vb]]}, With[{qv = vb[k0] /. pt}, If[qv =!= 0, rr = (vm[k0] /. pt)/qv;
            If[AllTrue[Keys[vb], Expand[vm[#] - rr vb[#]] === 0 &], hit = ib]]]]]], {ib, Length[basis]}];
      If[hit == 0, AppendTo[basis, im]; AppendTo[cls, {{mus[[im]], 1}}], AppendTo[cls[[hit]], {mus[[im]], rr}]]], {im, Length[mus]}];
   out = Table[{Total[#[[2]] Times @@ (cvC^#[[1]]) & /@ cls[[ib]]], Total[KeyValueMap[#2 Times @@ (Array[z, 9]^#1) &, vecs[[basis[[ib]]]]]]}, {ib, Length[basis]}];
   raw = Total[(Numerator[#[[2]]] Times @@ (Array[z, 9]^#[[1]])) & /@ lst];
   If[Expand[(raw - Total[#[[1]] #[[2]] & /@ out]) /. pt] =!= 0, Throw[{"colour split wrong"}, "bad"]];
   out];
partEnv = Environment["Y85_PART"]; partk = 0; partK = 0; joinK = 0;
If[StringQ[partEnv] && partEnv =!= "", With[{pp = StringSplit[partEnv]}, If[pp[[1]] === "join", joinK = ToExpression[pp[[2]]], partk = ToExpression[pp[[1]]]; partK = ToExpression[pp[[2]]]]]];
doDiag[d_] := Catch[Module[{ms = Sort[Tally[lineOf /@ d["den"]]], terms, n0s, memo = <||>, tA = 0, tS = AbsoluteTime[], nT = 0, sown, acc, tPf, out, nAll, tCol},
    terms = pf[ms]; nAll = Length[terms];
    If[! gateOK[Total[#[[2]]/Times @@ (Dv[#[[1]]]^#[[2]] & /@ #[[1]]) & /@ terms] - 1/Times @@ (Dv[#[[1]]]^#[[2]] & /@ ms)],
     Throw[{"partial fractions wrong", ms}, "bad"]];
    tPf = AbsoluteTime[] - tS;
    (* y84: the numerator polynomials in z, per projection and denominator of the raw coefficients, are built once for the diagram *)
    n0s = Association[Flatten[Table[KeyValueMap[Function[{den, lst}, {lab, den} -> colSplit[lst]],
         GroupBy[d["num"][lab], Denominator[#[[2]]] &]], {lab, Keys[d["num"]]}]]];
    tCol = AbsoluteTime[] - tS - tPf;
    If[countOnly, Module[{mks = {}}, Do[With[{tl = tm[[1]]}, If[tl === {} || MatrixRank[tl[[All, 1, 1]]] < 2, Continue[]];
         AppendTo[mks, findFam[tl[[All, 1]]]]], {tm, terms}];
      Throw[{"count", "terms" -> Length[terms], "mapped terms" -> Length[mks], "distinct maps" -> Length[Union[mks]], "numerator groups" -> Length[n0s],
        "colour classes" -> (Length /@ Values[n0s]), "colour factors" -> Union[Flatten[Values[n0s][[All, All, 1]]]], "bytes of the n_b" -> ByteCount[Values[n0s][[All, All, 2]]],
        "seconds" -> Round[AbsoluteTime[] - tS]}, "bad"]]];
    (* y85: the terms of this part *)
    If[partK > 0, terms = If[partk > Length[terms], {}, terms[[partk ;; ;; partK]]]];
    sown = Reap[Do[Module[{tl = tm[[1]], ff, name, T, v, e, zo, fl, mk, fv, t1},
       (* lines along a single direction (or none): the other loop integral is scaleless -> 0 *)
       If[tl === {} || MatrixRank[tl[[All, 1, 1]]] < 2, nZero++; Continue[]];
       ff = findFam[tl[[All, 1]]];
       If[ff === $Failed || ! FreeQ[ff, "single chain"], Throw[{"no family", tl, ff}, "bad"]];
       {name, T, v} = ff; fl = fams[name]; mk = {name, T, v};
       e = ConstantArray[0, 9];
       Do[e[[First[First[Position[fl, act[x[[1]], T, v], {1}, 1]]]]] += x[[2]], {x, tl}];
       zo = zOld[T, v]; fv = famForm[name] . Append[Array[zp, 9], 1];
       (* y84: the expansion of the numerator in the family propagators depends on the map (family, T, v) alone, not on the lines of
          the term: it is done once per map and used by every term with that map.  Gate A (per map, projection, denominator): the
          numerator at a random z'.  x84e expanded it again for every term. *)
       If[! KeyExistsQ[memo, mk], t1 = AbsoluteTime[];
        With[{zsub = Thread[Array[z, 9] -> (zo /. Thread[Array[zp, 9] -> famInv[name] . (Array[fF, 9] - famForm[name][[All, 10]])])]},
         memo[mk] = Map[Function[cn, Module[{n0 = cn[[2]], p, cr}, p = Expand[n0 /. zsub];
              cr = If[p === 0, {}, CoefficientRules[p, Array[fF, 9]]];
              If[cr =!= {} && ! gateA[(n0 /. Thread[Array[z, 9] -> zo]) - Total[#[[2]] Times @@ (fv^#[[1]]) & /@ cr]], Throw[{"map wrong (numerator)", name, T, v}, "bad"]];
              {cn[[1]], cr}]], n0s, {2}]]; tA += AbsoluteTime[] - t1];
       (* gate B (per term): the lines of the term are the family propagators with the exponents e *)
       If[! gateOK[Times @@ ((Dv[#[[1]]] /. Thread[Array[z, 9] -> zo])^#[[2]] & /@ tl) - Times @@ (fv^e)], Throw[{"map wrong (lines)", name, tl}, "bad"]];
       nT++;
       KeyValueMap[Function[{ld, ccr}, Do[With[{cfac = cc1[[1]]}, If[cc1[[2]] =!= {}, Sow[{e - #[[1]], tm[[2]] d["tree"] cfac #[[2]]/ld[[2]]} & /@ cc1[[2]], {{name, ld[[1]]}}]]], {cc1, ccr}]], memo[mk]]],
     {tm, terms}], _, Rule][[2]];
    acc = <||>;
    Do[With[{name = sw[[1, 1]], lab = sw[[1, 2]]}, If[! KeyExistsQ[acc, name], acc[name] = <||>]; acc[name] = Append[acc[name], lab -> Join @@ sw[[2]]]], {sw, sown}];
    Print["    y85: partial-fraction terms ", nAll, " (", Round[tPf, 0.1], " s), colour split ", Round[tCol, 0.1], " s, classes ", Length /@ Values[n0s], ", worked here ", nT, ", expansions and gate A ", Round[tA, 0.1],
     " s, entries ", Total[Length /@ Flatten[Values /@ Values[acc]]], ", total ", Round[AbsoluteTime[] - tS, 0.1], " s"];
    acc], "bad"];
zStop = ToExpression[Environment["Z84_STOP"] /. $Failed -> "10^9"];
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
   If[AbsoluteTime[] - t0 > zStop, Break[]];
   If[Quiet[CreateDirectory[pdir <> "lock/" <> FileBaseName[f]]] === $Failed, Continue[]];   (* z84: claimed by another worker *)
   If[FileExistsQ[base <> ".m"], old = Quiet[Get[base <> ".m"]];
    If[AssociationQ[old] && AssociationQ[old["res"]], writeB[base, old["Index"], old["res"]];
     Print["  diagram ", old["Index"], ": converted from the text file, ", Round[AbsoluteTime[] - t1, 0.1], " s"]; Continue[]]];
   d = Get[f];
   (* the raw file may still be being written by its worker (Put is not atomic): wait and read again, up to 2 minutes *)
   Do[If[AssociationQ[d] && (KeyExistsQ[d, "num"] || KeyExistsQ[d, "failed"]), Break[]]; Pause[10]; d = Quiet[Get[f]], {12}];
   If[! AssociationQ[d] || ! KeyExistsQ[d, "num"], Print["  ", FileNameTake[f], ": raw file not readable"]; Continue[]];
   If[Total[Length /@ Values[d["num"]]] == 0, Put[d["Index"], base <> ".zero"]; Continue[]];
   If[joinK > 0, Module[{pfs = Table[pdir <> "parts/" <> FileBaseName[f] <> "_t" <> ToString[i] <> ".wxf", {i, joinK}], ps},
      If[! AllTrue[pfs, FileExistsQ], Print["  diagram ", d["Index"], ": FAILED, parts missing ", Select[Range[joinK], ! FileExistsQ[pfs[[#]]] &]]; Exit[1]];
      ps = Import[#, "WXF"] & /@ pfs;
      If[! AllTrue[ps, AssociationQ], Print["  diagram ", d["Index"], ": FAILED, unreadable part"]; Exit[1]];
      r = Merge[ps, Function[ls, Merge[ls, Apply[Join]]]];
      writeB[base, d["Index"], r]; DeleteFile /@ pfs;
      Print["  diagram ", d["Index"], ": joined ", joinK, " parts, ", Total[Length /@ Flatten[Values /@ Values[r]]], " entries, ", Round[AbsoluteTime[] - t1, 0.1], " s, families ", Keys[r]]; Continue[]]];
   r = doDiag[d];
   If[! AssociationQ[r], Print["  diagram ", d["Index"], ": FAILED ", InputForm[Short[r, 5]]]; If[partK > 0, Exit[1]]; Continue[]];
   If[partK > 0, If[! DirectoryQ[pdir <> "parts"], Quiet[CreateDirectory[pdir <> "parts"]]];
    putAtomic[pdir <> "parts/" <> FileBaseName[f] <> "_t" <> ToString[partk] <> ".wxf", r];
    Print["  diagram ", d["Index"], ": part ", partk, " of ", partK, " written, ", Round[AbsoluteTime[] - t1, 0.1], " s"]; Continue[]];
   writeB[base, d["Index"], r];
   Print["  diagram ", d["Index"], ": ", Round[AbsoluteTime[] - t1, 0.1], " s, families ", Keys[r]]], {f, files}];
Print["done; scaleless partial-fraction terms dropped: ", nZero, "  [", Round[AbsoluteTime[] - t0], " s]"];
