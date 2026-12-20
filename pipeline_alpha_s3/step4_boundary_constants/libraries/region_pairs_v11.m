(* region_pairs_v11.m (2026-12-17) = region_pairs_v10.m + shiftRay (translated hard loop for the ray test), see below. *)
(* region_pairs_v10.m (2026-12-08, notes item 199) = x149_pairspec8.m + class -1 hard parts with lines on the X ray (raySpec, x165_rayspec.m).
   x149_pairspec8.m (2026-12-08, notes item 193) = x141_pairspec7.m + several three-particle cuts: the facet-verified cuts
   (okTrips = <|idx -> {{t1,t2,t3},..}|>, XTRIP lines of allch_e/trips_g.txt) each give the spec of pairspec7, the specs add; XKITE masters
   (okKites) refused here.  tripFile[fam, file] reads both. *)
If[! ValueQ[okTrips], okTrips = <||>]; If[! ValueQ[okKites], okKites = {}];
tripFile[fam_, file_] := With[{ls = StringSplit /@ Import[file, "Lines"]},
   {Association[Cases[ls, {"XTRIP", fam, ix_, pl_} :> (ToExpression["{" <> ix <> "}"] -> (Sort /@ ToExpression[pl]))]], Cases[ls, {"XKITE", fam, ix_, _} :> ToExpression["{" <> ix <> "}"]]}];
(* x141_pairspec7.m = x111_pairspec6.m + dotted cut lines in the nested type (nestSpecD, region_nested_dots.m); aexp 4 - a_cut - a_col - 2 eps.
 x111_pairspec6.m (2026-12-08, notes item 190) = pairspec5 + two-mass-easy hard box (me2Spec, x136_box2me.m).
   x111_pairspec5.m = pairspec4 + collinear numerator line in the three-particle cut (nestSpecN, region_nested_numerator.m). *)
(* x111_pairspec4 = x111_pairspec3 + class -1 two-mass-hard boxes around T_A/T_B, numerators allowed (box3Spec, region_two_mass_hard_box.m; notes item 188). *)
(* x111_pairspec3 = x111_pairspec2 + class -1 three-mass triangles T_A/T_B (tri3Spec, region_three_mass_triangle.m; notes item 187). *)
(* x111_pairspec2 = x111_pairspec + class -1 with a hard box (boxClass1, x111_box1.m; notes item 175).
   x111_pairspec (2026-12-07, notes item 174): regionSpecs of x110p_regspec.m with several X-bubble pairs: only the pairs that are
   lambda=-1 facets at the census minimum (allch_e/pairs_S.txt from x111_pairs.py) count, and their regions add.  Load after x110p_regspec.m;
   set okPairs = <|idx -> {{iA, iB}, ...}|> per family (pairFile[fam]). *)
If[! ValueQ[okPairs], okPairs = <||>];
(* x165_pairspec11 (2026-12-17, notes item 244(z)): with y1 = c_A + l the hard line i is (y2 - P_i)^2, P_i = be C - be al l (hd entry
   {be C, be al, idx}).  The ray test above assumes that the ray starts at 0, which holds when the anchor c_A = 0 (P2 kites: points 0, p, X, l),
   not for c_A = k (P3 kites: points 0, k + X, k, k + l).  The hard integral is invariant under y2 -> y2 + s; with s = be C of the line that
   links y1 and y2 (be al != 0) the points become -k, X, 0, l, the configuration of raySpec.  Applied only when the unshifted test fails. *)
shiftRay[hd_] := Module[{lk = Select[hd, #[[2]] =!= 0 &], s, hs, cnt},
   cnt[h_] := Count[h, hh_ /; MemberQ[{{0, 0, 0}, cX, -cX}, hh[[1]]] && hh[[3]] == 1];
   If[cnt[hd] == 3 || lk === {}, Return[None, Module]];
   s = lk[[1, 1]]; If[s === {0, 0, 0}, Return[None, Module]];
   hs = {#[[1]] - s, #[[2]], #[[3]]} & /@ hd;
   If[cnt[hs] == 3, hs, None]];
pairFile[fam_, file_] := Association[Cases[StringSplit /@ Import[file, "Lines"], {"XPAIR", fam, ix_, pl_} :> (ToExpression["{" <> ix <> "}"] -> ToExpression[pl])]];
(* one three-particle cut t (signs s): the class -2 spec of x141_pairspec7 (sunrise or nested), or None *)
cutSpec2[lines_, idx_, all_, t_, s_] := Module[{tr = {}, col = {}, ok = True, pre0 = (-1)^Total[idx], terms},
   acolG = 1; Do[Module[{mu = LinearSolve[Transpose[{lines[[t[[1]], 1]], lines[[t[[2]], 1]]}], lines[[i, 1]]], C, sig, cv3},
      sig = {mu[[1]] s[[1]], mu[[2]] s[[2]]}; C = lines[[i, 2]] - mu[[1]] lines[[t[[1]], 2]] - mu[[2]] lines[[t[[2]], 2]];
      Which[! SubsetQ[{-1, 0, 1}, sig], ok = False,
       C . G0 . C == 0 && Xv . C == 0,
        If[MemberQ[{{0, 0, 0}, cX, -cX}, C] && (idx[[i]] == 1 || idx[[i]] < 0),
         With[{gam = Which[C == {0, 0, 0}, 0, C == cX, 1, True, -1]}, cv3 = {sig[[1]] + gam, sig[[2]] + gam, gam};
          If[Sort[Abs[cv3]] == {0, 1, 1} && Abs[Total[cv3]] == 2, AppendTo[col, Flatten[Position[Abs[cv3], 0]][[1]]]; acolG = idx[[i]], ok = False]], ok = False],
       True, AppendTo[tr, {C, sig, idx[[i]]}]]], {i, Complement[all, t]}];
   terms = Which[! ok, AppendTo[whyNone, "class -2: line not tree/collinear"]; None,
     Length[col] > 1, AppendTo[whyNone, "class -2: several collinear lines"]; None,
     col === {}, sunSpec[tr, pre0, idx[[t]]],
     Total[idx[[t]]] != 3, nestSpecD[tr, col[[1]], pre0, acolG, idx[[t]]],
     True, If[acolG == 1, nestSpec[tr, col[[1]], pre0], nestSpecN[tr, col[[1]], pre0, acolG]]];
   If[terms === None, None, <|"cls" -> If[col === {}, "-2", "-2n"], "aexp" -> If[col === {}, 4 - 2 eps - Total[idx[[t]]], 4 - Total[idx[[t]]] - acolG - 2 eps], "terms" -> terms|>]];
regionSpecs[lines_, idx_List] := Module[{pos = Flatten[Position[idx, x_ /; x > 0]], all = Flatten[Position[idx, x_ /; x != 0]], prs, out = {}},
   whyNone = {};
   (* class -1: X-bubble pair x hard bubble *)
   prs = Select[Tuples[pos, 2], #[[1]] != #[[2]] && lines[[#[[1]], 1]] == lines[[#[[2]], 1]] && lines[[#[[2]], 2]] - lines[[#[[1]], 2]] == cX &];
   (* x111: several pairs -> only the facet-verified pairs (okPairs[idx], from x111_pairs.py); their regions add (one merged spec) *)
   If[Length[prs] > 1, If[KeyExistsQ[okPairs, idx], prs = Select[prs, MemberQ[Sort /@ okPairs[idx], Sort[#]] &], AppendTo[whyNone, "class -1: several X-bubble pairs"]; prs = {}]];
   Do[Module[{iA = pr[[1]], iB = pr[[2]], u, w, tr = {}, hd = {}, ok = True, rr, hdS},
      u = lines[[iA, 1]]; w = If[u[[1]] == 0, {1, 0}, {0, 1}];
      Do[Module[{al, be, C}, {al, be} = LinearSolve[Transpose[{u, w}], lines[[i, 1]]]; C = lines[[i, 2]] - al lines[[iA, 2]];
         If[be == 0, If[C . G0 . C == 0 && Xv . C == 0, ok = False, AppendTo[tr, {C, al, idx[[i]]}]], If[Abs[be] == 1, AppendTo[hd, {be C, be al, idx[[i]]}], ok = False]]],
       {i, DeleteCases[all, iA | iB]}];
      Which[! ok, AppendTo[whyNone, "class -1: line not tree/hard"],
       Count[hd, hh_ /; MemberQ[{{0, 0, 0}, cX, -cX}, hh[[1]]] && hh[[3]] == 1] == 3 && AssociationQ[rr = raySpec[idx, iA, iB, hd, tr]], AppendTo[out, rr],   (* x165: three hard lines on the X ray (item 199); refused -> old branches *)
       (hdS = shiftRay[hd]) =!= None && AssociationQ[rr = raySpec[idx, iA, iB, hdS, tr]], AppendTo[out, rr],   (* x165_pairspec11: the same with the hard loop translated (item 244(z)) *)
       Length[hd] == 3 && AllTrue[hd[[All, 3]], # == 1 &], With[{r = triSpec[idx, iA, iB, hd, tr]}, If[AssociationQ[r], AppendTo[out, r],
          With[{r3 = tri3Spec[idx, iA, iB, hd, tr]}, If[AssociationQ[r3], AppendTo[out, r3]]]]],
       Length[hd] == 3 && AllTrue[hd[[All, 3]], # > 0 &], With[{r3 = tri3Spec[idx, iA, iB, hd, tr]}, If[AssociationQ[r3], AppendTo[out, r3]]],
       Length[hd] == 4 && AllTrue[hd[[All, 3]], # == 1 &], With[{r = boxClass1[idx, iA, iB, hd, tr]}, If[AssociationQ[r], AppendTo[out, r],
          With[{r4 = box3Spec[idx, iA, iB, hd, tr]}, If[AssociationQ[r4], AppendTo[out, r4], With[{r5 = me2Spec[idx, iA, iB, hd, tr]}, If[AssociationQ[r5], AppendTo[out, r5]]]]]]],
       Length[hd] == 4, With[{r4 = box3Spec[idx, iA, iB, hd, tr]}, If[AssociationQ[r4], AppendTo[out, r4], With[{r5 = me2Spec[idx, iA, iB, hd, tr]}, If[AssociationQ[r5], AppendTo[out, r5]]]]],
       Length[hd] != 2 || ! AllTrue[hd[[All, 3]], # > 0 &], AppendTo[whyNone, "class -1: hard part with " <> ToString[Length[hd]] <> " lines / numerators"],
       True, Module[{aA = idx[[iA]], aB = idx[[iB]], h1 = hd[[1, 3]], h2 = hd[[2, 3]], dC = hd[[1, 1]] - hd[[2, 1]], dal = hd[[1, 2]] - hd[[2, 2]],
          ea, eb, eal = -1, ebe = -1, R = 1, facs = {}, pre, H0, H1, nH, okb = True},
         ea = 1 - aA; eb = 1 - aB; nH = 2 - h1 - h2;
         H0 = -sq[dC, 0]; H1 = -sq[dC, -dal] + sq[dC, 0];     (* -P^2 = H0 + H1 x;  (H - i0)^(nH - eps) *)
         pre = (-1)^Total[idx] Gamma[aA + aB - 2 + eps]/(Gamma[aA] Gamma[aB]) Gb[h1, h2, eps];
         Which[H0 == 0 && H1 == 0, okb = False,
          H0 == 0, ea += nH; eal -= 1; pre *= If[H1 > 0, H1^(nH - eps), (-H1)^(nH - eps) Exp[-I Pi (nH - eps)]],
          H0 + H1 == 0, eb += nH; ebe -= 1; pre *= If[H0 > 0, H0^(nH - eps), (-H0)^(nH - eps) Exp[-I Pi (nH - eps)]],
          True, If[H1 != 0 && 0 <= -H0/H1 <= 1, okb = False];
           pre *= If[H0 > 0, H0^(nH - eps), (-H0)^(nH - eps) Exp[-I Pi (nH - eps)]];
           If[H1 != 0, R *= (1 + H1 x/H0)^nH; AppendTo[facs, {-H0/H1, -1}]]];
         Do[With[{e0 = -sq[t[[1]], 0], e1 = -sq[t[[1]], -t[[2]]] + sq[t[[1]], 0]}, With[{r = specLin[e0, e1, -t[[3]]]},
            If[e0 == 0 && e1 == 0, okb = False]; If[t[[3]] > 0 && e0 (e0 + e1) < 0, okb = False]; ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]]]], {t, tr}];
         If[okb, AppendTo[out, <|"cls" -> "-1", "aexp" -> 2 - eps - aA - aB, "terms" -> {{pre, {ea, eal, eb, ebe, Together[R], facs}}}|>],
          AppendTo[whyNone, "class -1: hard momentum or tree vanishes inside (0,1)"]]]]], {pr, prs}];
   If[Length[prs] > 1, With[{c1 = Select[out, #["cls"] === "-1" &]},   (* merge the class -1 specs of several pairs (same aexp required) *)
      If[Length[c1] == Length[prs] && Length[Union[Simplify[#["aexp"]] & /@ c1]] == 1,
       out = Append[Select[out, #["cls"] =!= "-1" &], <|"cls" -> "-1", "aexp" -> c1[[1, "aexp"]], "terms" -> Join @@ (#["terms"] & /@ c1)|>],
       AppendTo[whyNone, "class -1: several pairs, not all evaluable"]; out = Select[out, #["cls"] =!= "-1" &]]]];
   (* class -2: three-particle cut, sunrise type or nested.  x149: several cuts -> only the facet-verified ones (okTrips[idx], x149_trips.py);
      their regions add (one merged spec, equal aexp required); kite masters (okKites) are refused here (kite spec separately) *)
   Module[{tri = Subsets[pos, {3}], cuts = {}, c2 = {}},
    Do[Do[If[sg[[1]] lines[[t[[1]], 1]] + sg[[2]] lines[[t[[2]], 1]] + sg[[3]] lines[[t[[3]], 1]] == {0, 0} &&
         sg[[1]] lines[[t[[1]], 2]] + sg[[2]] lines[[t[[2]], 2]] + sg[[3]] lines[[t[[3]], 2]] == cX && lines[[t[[1]], 1]] != {0, 0}, AppendTo[cuts, {t, sg}]],
      {sg, Tuples[{1, -1}, 3]}], {t, tri}];
    cuts = First /@ GatherBy[cuts, First];
    If[Length[cuts] > 1, Which[
      KeyExistsQ[okTrips, idx], cuts = Select[cuts, MemberQ[okTrips[idx], Sort[#[[1]]]] &],
      MemberQ[okKites, idx], AppendTo[whyNone, "class -2: kite region"]; cuts = {},
      True, AppendTo[whyNone, "class -2: several three-particle cuts"]; cuts = {}]];
    Do[With[{r = cutSpec2[lines, idx, all, cu[[1]], cu[[2]]]}, If[AssociationQ[r], AppendTo[c2, r]]], {cu, cuts}];
    Which[c2 === {}, Null,
     Length[c2] == 1, AppendTo[out, c2[[1]]],
     Length[c2] == Length[cuts] && Length[Union[Simplify[#["aexp"]] & /@ c2]] == 1,
      AppendTo[out, <|"cls" -> "-2", "aexp" -> c2[[1, "aexp"]], "terms" -> Join @@ (#["terms"] & /@ c2)|>],
     True, AppendTo[whyNone, "class -2: several verified cuts, not all evaluable"]]];
   out];
