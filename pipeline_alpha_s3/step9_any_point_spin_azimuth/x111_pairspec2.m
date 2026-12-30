(* x111_pairspec2 = x111_pairspec + class -1 with a hard box (boxClass1, x111_box1.m; notes item 175).
   x111_pairspec (2026-12-07, notes item 174): regionSpecs of x110p_regspec.m with several X-bubble pairs: only the pairs that are
   lambda=-1 facets at the census minimum (allch_e/pairs_S.txt from x111_pairs.py) count, and their regions add.  Load after x110p_regspec.m;
   set okPairs = <|idx -> {{iA, iB}, ...}|> per family (pairFile[fam]). *)
If[! ValueQ[okPairs], okPairs = <||>];
pairFile[fam_, file_] := Association[Cases[StringSplit /@ Import[file, "Lines"], {"XPAIR", fam, ix_, pl_} :> (ToExpression["{" <> ix <> "}"] -> ToExpression[pl])]];
regionSpecs[lines_, idx_List] := Module[{pos = Flatten[Position[idx, x_ /; x > 0]], all = Flatten[Position[idx, x_ /; x != 0]], prs, out = {}},
   whyNone = {};
   (* class -1: X-bubble pair x hard bubble *)
   prs = Select[Tuples[pos, 2], #[[1]] != #[[2]] && lines[[#[[1]], 1]] == lines[[#[[2]], 1]] && lines[[#[[2]], 2]] - lines[[#[[1]], 2]] == cX &];
   (* x111: several pairs -> only the facet-verified pairs (okPairs[idx], from x111_pairs.py); their regions add (one merged spec) *)
   If[Length[prs] > 1, If[KeyExistsQ[okPairs, idx], prs = Select[prs, MemberQ[Sort /@ okPairs[idx], Sort[#]] &], AppendTo[whyNone, "class -1: several X-bubble pairs"]; prs = {}]];
   Do[Module[{iA = pr[[1]], iB = pr[[2]], u, w, tr = {}, hd = {}, ok = True},
      u = lines[[iA, 1]]; w = If[u[[1]] == 0, {1, 0}, {0, 1}];
      Do[Module[{al, be, C}, {al, be} = LinearSolve[Transpose[{u, w}], lines[[i, 1]]]; C = lines[[i, 2]] - al lines[[iA, 2]];
         If[be == 0, If[C . G0 . C == 0 && Xv . C == 0, ok = False, AppendTo[tr, {C, al, idx[[i]]}]], If[Abs[be] == 1, AppendTo[hd, {be C, be al, idx[[i]]}], ok = False]]],
       {i, DeleteCases[all, iA | iB]}];
      Which[! ok, AppendTo[whyNone, "class -1: line not tree/hard"],
       Length[hd] == 3 && AllTrue[hd[[All, 3]], # == 1 &], With[{r = triSpec[idx, iA, iB, hd, tr]}, If[AssociationQ[r], AppendTo[out, r]]],
       Length[hd] == 4 && AllTrue[hd[[All, 3]], # == 1 &], With[{r = boxClass1[idx, iA, iB, hd, tr]}, If[AssociationQ[r], AppendTo[out, r]]],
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
   (* class -2: three-particle cut, sunrise type or nested *)
   Module[{tri = Subsets[pos, {3}], cuts = {}},
    Do[Do[If[sg[[1]] lines[[t[[1]], 1]] + sg[[2]] lines[[t[[2]], 1]] + sg[[3]] lines[[t[[3]], 1]] == {0, 0} &&
         sg[[1]] lines[[t[[1]], 2]] + sg[[2]] lines[[t[[2]], 2]] + sg[[3]] lines[[t[[3]], 2]] == cX && lines[[t[[1]], 1]] != {0, 0}, AppendTo[cuts, {t, sg}]],
      {sg, Tuples[{1, -1}, 3]}], {t, tri}];
    Which[cuts === {}, Null,
     Length[Union[cuts[[All, 1]]]] > 1, AppendTo[whyNone, "class -2: several three-particle cuts"],
     True, Module[{t = cuts[[1, 1]], s = cuts[[1, 2]], tr = {}, col = {}, ok = True, pre0 = (-1)^Total[idx], terms},
      Do[Module[{mu = LinearSolve[Transpose[{lines[[t[[1]], 1]], lines[[t[[2]], 1]]}], lines[[i, 1]]], C, sig, cv3},
         sig = {mu[[1]] s[[1]], mu[[2]] s[[2]]}; C = lines[[i, 2]] - mu[[1]] lines[[t[[1]], 2]] - mu[[2]] lines[[t[[2]], 2]];
         Which[! SubsetQ[{-1, 0, 1}, sig], ok = False,
          C . G0 . C == 0 && Xv . C == 0,
           If[MemberQ[{{0, 0, 0}, cX, -cX}, C] && idx[[i]] == 1,
            With[{gam = Which[C == {0, 0, 0}, 0, C == cX, 1, True, -1]}, cv3 = {sig[[1]] + gam, sig[[2]] + gam, gam};
             If[Sort[Abs[cv3]] == {0, 1, 1} && Abs[Total[cv3]] == 2, AppendTo[col, Flatten[Position[Abs[cv3], 0]][[1]]], ok = False]], ok = False],
          True, AppendTo[tr, {C, sig, idx[[i]]}]]], {i, Complement[all, t]}];
      terms = Which[! ok, AppendTo[whyNone, "class -2: line not tree/collinear"]; None,
        Length[col] > 1, AppendTo[whyNone, "class -2: several collinear lines"]; None,
        col === {}, sunSpec[tr, pre0, idx[[t]]],
        Total[idx[[t]]] != 3, AppendTo[whyNone, "nested: dotted cut line"]; None,
        True, nestSpec[tr, col[[1]], pre0]];
      If[terms =!= None, AppendTo[out, <|"cls" -> If[col === {}, "-2", "-2n"], "aexp" -> If[col === {}, 4 - 2 eps - Total[idx[[t]]], -2 eps], "terms" -> terms|>]]]]];
   out];
