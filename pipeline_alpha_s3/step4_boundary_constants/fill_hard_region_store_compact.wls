(* fill_hard_region_store_compact.wls (2026-12-13, notes item 226): the hard class -1 constants (three-mass triangle, two-mass-hard box) in the COMPACT form:
   term integrals from holoC (HOLO file = argument 6, default holonomic_box_values.m) as rational combinations of transport coefficients G1[{"HJ", hid, s, comp, n}];
   store keyval/vc/<name>.m, definitions keyval/hj/<hid>.def.m (numbers: numerical_transport_coefficients_for_store.wls).  All specs with tri3 or box2mh, not only the missing ones.
   From x179c_fill.wls (loads x179c_holo.m) = x179b_fill.wls (loads x179b_holo.m) = x179_fill.wls (2026-12-12, notes item 222) = fill_region_integral_store.wls with the triangle and two-mass-hard box term integrals (keys u, v, b2U_id, b2V_id)
   from the transport-matrix evaluator holoSeries (x179_holo.m); only specs without a value file are computed (old .slow markers ignored;
   new markers .slow2, and .fail with the thrown text).
   fill_region_integral_store.wls (2026-12-12, notes item 221) = x176b_fill.wls with a time limit per spec (argument 5, seconds): a spec that exceeds it leaves
   the marker keyval/v/<name>.slow and is skipped from then on; the families do not need every row (x166h storecost).
   x176b_fill.wls (notes items 218, 219) = x176_fill.wls for ALL masters with census data (list keyval/all_<fam>.txt), one file per
   master and spec number j (two specs of a master can have the same class); messages do not discard a value (count stored).
   x176_fill.wls: the region constants of the masters of one family, each distinct integral once.
   usage: x176b_fill.wls <K> <fam> <i> <n>   (masters number i mod n of keyval/all_<fam>.txt; one index list per line)
   For every spec of regionSpecs (library and order of the row driver x166f): R = specRhs at spv = 1 through eps^K, i.e. the coefficient of
   s23^(k + lam eps) of the master in units of the cut sunrise (frame-free; a driver row is R |spv|^(lam eps) spv^k).
   Output keyval/v/<fam>_<idx>_<j>.m (skipped when present: restartable).  Cheap specs first.
   Term series (multiFoldSeries, twoFoldSeries, eulerSeries, t3Series with keys u, v) are functions of their arguments alone: disk cache
   keyval/t/<md5>.m shared by all jobs, written when a call took more than 5 s.  Box keys (b2.., me2..) are session ids: not cached. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; K = ToExpression[args[[1]]]; fam = args[[2]];
ci = ToExpression[args[[3]]]; cn = ToExpression[args[[4]]]; tlim = ToExpression[args[[5]]];
Get[odir <> "eps_expansion_one_fold_endpoints.m"]; Get[odir <> "regions_leading_power.m"]; Get[odir <> "eps_expansion_two_fold.m"]; Get[odir <> "eps_expansion_three_fold.m"]; Get[odir <> "region_integrals_general.m"]; Get[odir <> "region_three_mass_triangle.m"]; Get[odir <> "region_two_mass_hard_box.m"]; Get[odir <> "bubble_box_canonical_matrix.m"]; Get[odir <> "box_two_mass_hard_all_orders.m"]; Get[odir <> "box_one_mass_all_orders.m"]; Get[odir <> "region_ray_lines.m"]; Get[odir <> "region_pairs_v10.m"]; Get[odir <> "region_nested_numerator.m"]; Get[odir <> "region_nested_dots.m"]; Get[odir <> "region_two_mass_easy_box.m"]; Get[odir <> "region_hard_box_collinear.m"]; okPairs = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"]; Get[odir <> "region_factorized_masters.m"]; DownValues[specRhsF] = DownValues[specRhs] /. specRhs -> specRhsF; Clear[specRhs];
Get[odir <> "region_kite_collinear.m"]; Get[odir <> "kite_rows.m"]; Get[odir <> "bubble_words_fix.m"]; Get[odir <> "box_words_fast.m"]; Get[odir <> "kite_rows_general.m"];   (* x163: 0^0 in the x126 bubble words and jets *)   (* x110ze: F42 m43 kite region (notes item 176) *)
specRhs[sp_, lam_, k_, spv_, K_] := If[KeyExistsQ[sp, "kiteS"], kiteRhsG[lam, k, spv, K, sp["ksgn"], sp["kiteS"]], If[KeyExistsQ[sp, "kite"], kiteRhs[lam, k, spv, K, Lookup[sp, "kfac", -4]], If[KeyExistsQ[sp, "twinRhs"], With[{r = Expand[sp["twinRhs"]]}, Total[Table[eps^o Coefficient[r, eps, o], {o, Exponent[r, eps, Min], K}]]],
   specRhsF[sp, lam, k, spv, K]]]]; Get[odir <> "region_eikonal_soft_v2.m"]; Get[odir <> "region_eikonal_soft_kite.m"]; Get[odir <> "region_eikonal_inner_pole.m"]; Get[odir <> "region_nested_two_trees.m"]; tfTwo = MemberQ[args, "tf2"]; DownValues[specRhsSlow] = DownValues[specRhsF] /. specRhsF -> specRhsSlow; If[! MemberQ[args, "slowrhs"], Get[odir <> "fast_region_right_hand_side.m"];
  (* x166c: x158 replaced specRhsF as a whole and so dropped the "2fe" (x111_box1b) and "prod" (x111_factspec) wrappers; its fast function
     is the BASE of that chain (same term types as x110q's specRhs): install it as specRhsB0 and rebuild specRhsF from the saved chain *)
  DownValues[specRhsB0] = DownValues[specRhsF] /. specRhsF -> specRhsB0; DownValues[specRhsF] = DownValues[specRhsSlow] /. specRhsSlow -> specRhsF];   (* x158: order-by-order assembly of the rhs series *)
cacheHits = 0;
cacheWrap[f_Symbol, f0_Symbol, okQ_] := (DownValues[f0] = DownValues[f] /. f -> f0; Clear[f];
   f[a___] := If[! okQ[{a}], f0[a], Module[{file = odir <> "keyval/t/" <> IntegerString[Hash[ToString[{SymbolName[f], a}, InputForm], "MD5"], 16] <> ".m", tt},
       If[FileExistsQ[file], cacheHits++; Get[file],
        tt = AbsoluteTiming[f0[a]];
        If[tt[[1]] > 5, With[{tmp = file <> ".tmp" <> ToString[$ProcessID]}, Put[tt[[2]], tmp]; Quiet[RenameFile[tmp, file, OverwriteTarget -> True]]]];
        tt[[2]]]]]);
cacheWrap[multiFoldSeries, multiFoldSeriesRaw, True &]; cacheWrap[twoFoldSeries, twoFoldSeriesRaw, True &]; cacheWrap[eulerSeries, eulerSeriesRaw, True &];
Get[odir <> If[Length[args] >= 6, args[[6]], "holonomic_box_values.m"]]; holoN = 0;
DownValues[t3SeriesRaw] = DownValues[t3Series] /. t3Series -> t3SeriesRaw; Clear[t3Series];
t3Series[a_, al_, b_, be_, rho_, facs_, key_, kk_] := If[MemberQ[{"u", "v"}, key] || hoBoxQ[key], holoN++; holoC[a, al, b, be, rho, facs, key, kk], t3SeriesRaw[a, al, b, be, rho, facs, key, kk]];
defDone = <||>;
putDefs[] := Do[If[! KeyExistsQ[defDone, h], defDone[h] = True; With[{file = odir <> "keyval/hj/" <> h <> ".def.m"},
     If[! FileExistsQ[file], With[{tmp = file <> ".tmp" <> ToString[$ProcessID]}, Put[hoDefs[h], tmp]; Quiet[RenameFile[tmp, file, OverwriteTarget -> True]]]]]], {h, Keys[hoDefs]}];
fl = Get[odir <> "allch_e/families.m"][fam];
okPairs = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"];
piv = ToExpression["{" <> # <> "}"] & /@ Select[Import[odir <> "keyval/all_" <> fam <> ".txt", "Lines"], StringLength[#] > 0 &];
piv = piv[[Select[Range[Length[piv]], Mod[#, cn] == Mod[ci, cn] &]]];
work = {}; refused = {};
Do[Module[{sps = Quiet[regionSpecs[fl, idx]]},
   If[sps === {}, AppendTo[refused, {idx, Union[whyNone]}]];
   Do[If[AnyTrue[{"box2mh", "tri3"}, KeyExistsQ[sps[[j]], #] &], AppendTo[work, {2, Length[sps[[j]]["terms"]], idx, sps[[j]], j}]], {j, Length[sps]}]], {idx, piv}];
work = SortBy[work, {#[[1]], #[[2]]} &];
stamp[fam, " chunk ", ci, "/", cn, ": masters ", Length[piv], ", specs ", Length[work], " (expensive ", Count[work, {2, __}], "), without spec ", Length[refused]];
Print["   refused: ", InputForm[refused]];
Do[Module[{idx = w[[3]], sp = w[[4]], lam, k, file, tt, nm0 = Length[$MessageList]},
   lam = Switch[sp["cls"], "-1", -1, "-3", -3, "-4", -4, _, -2]; k = Round[(sp["aexp"] - lam eps) /. eps -> 0];
   file = odir <> "keyval/vc/" <> fam <> "_" <> StringRiffle[ToString /@ idx, "."] <> "_" <> ToString[w[[5]]] <> ".m";
   If[! FileExistsQ[file] && ! FileExistsQ[file <> ".slow2"] && ! FileExistsQ[file <> ".fail"],
    tt = AbsoluteTiming[TimeConstrained[Catch[Expand[Total[Table[specRhs[Append[sp, "terms" -> {tm}], lam, k, 1, K], {tm, sp["terms"]}]]]], tlim, $TimedOut]];
    If[StringQ[tt[[2]]], Put[<|"fam" -> fam, "idx" -> idx, "j" -> w[[5]], "cls" -> sp["cls"], "thrown" -> tt[[2]]|>, file <> ".fail"];
     stamp["   ", InputForm[idx], " class ", sp["cls"], " keys ", Complement[Keys[sp], {"cls", "aexp", "terms"}], ": thrown ", tt[[2]]]; Continue[]];
    If[tt[[2]] === $TimedOut, Put[<|"fam" -> fam, "idx" -> idx, "j" -> w[[5]], "cls" -> sp["cls"], "limit" -> tlim, "nterms" -> Length[sp["terms"]]|>, file <> ".slow2"];
     stamp["   ", InputForm[idx], " class ", sp["cls"], " terms ", Length[sp["terms"]], " keys ", Complement[Keys[sp], {"cls", "aexp", "terms"}], ": over ", tlim, " s, skipped"]; Continue[]];
    stamp["   ", InputForm[idx], " class ", sp["cls"], " k = ", k, " terms ", Length[sp["terms"]], " keys ", Complement[Keys[sp], {"cls", "aexp", "terms"}], ": ", Round[tt[[1]]],
     " s, lowest order ", If[tt[[2]] === 0, "-", Exponent[tt[[2]], eps, Min]], ", messages ", Length[$MessageList] - nm0, ", cache hits ", cacheHits, ", holo calls ", holoN, ", leaves ", LeafCount[tt[[2]]], ", MB ", Round[MaxMemoryUsed[]/2.^20]];
    Put[<|"fam" -> fam, "idx" -> idx, "j" -> w[[5]], "cls" -> sp["cls"], "lam" -> lam, "k" -> k, "aexp" -> sp["aexp"], "K" -> K, "time" -> tt[[1]], "msgs" -> Length[$MessageList] - nm0, "method" -> "holoC",
      "value" -> tt[[2]]|>, file]; putDefs[]]], {w, work}];
stamp["done ", fam, " chunk ", ci, "/", cn];
