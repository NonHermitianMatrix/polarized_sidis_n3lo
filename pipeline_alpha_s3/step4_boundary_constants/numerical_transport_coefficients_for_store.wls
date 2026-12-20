(* numerical_transport_coefficients_for_store.wls (2026-12-13, notes item 226): numerical values of all transport coefficients that the compact store keyval/vc uses.
   usage: numerical_transport_coefficients_for_store.wls <i> <n> [holo file]   (definitions number i mod n of keyval/hj/*.def.m; output keyval/hj/<hid>.num.m:
   Association {s, component, order} -> value, 20 digits; poles and orders = the union over the store, extra poles are added on rerun). *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ci = ToExpression[args[[1]]]; cn = ToExpression[args[[2]]];
fam = "F29"; K = 3;
Get[odir <> "eps_expansion_one_fold_endpoints.m"]; Get[odir <> "regions_leading_power.m"]; Get[odir <> "eps_expansion_two_fold.m"]; Get[odir <> "eps_expansion_three_fold.m"]; Get[odir <> "region_integrals_general.m"]; Get[odir <> "region_three_mass_triangle.m"]; Get[odir <> "region_two_mass_hard_box.m"]; Get[odir <> "bubble_box_canonical_matrix.m"]; Get[odir <> "box_two_mass_hard_all_orders.m"]; Get[odir <> "box_one_mass_all_orders.m"]; Get[odir <> "region_ray_lines.m"]; Get[odir <> "region_pairs_v10.m"]; Get[odir <> "region_nested_numerator.m"]; Get[odir <> "region_nested_dots.m"]; Get[odir <> "region_two_mass_easy_box.m"]; Get[odir <> "region_hard_box_collinear.m"]; okPairs = pairFile[fam, odir <> "allch_e/pairs_S.txt"]; {okTrips, okKites} = tripFile[fam, odir <> "allch_e/trips_g.txt"]; Get[odir <> "region_factorized_masters.m"]; DownValues[specRhsF] = DownValues[specRhs] /. specRhs -> specRhsF; Clear[specRhs];
Get[odir <> "region_kite_collinear.m"]; Get[odir <> "kite_rows.m"]; Get[odir <> "bubble_words_fix.m"]; Get[odir <> "box_words_fast.m"]; Get[odir <> "kite_rows_general.m"];   (* x163: 0^0 in the x126 bubble words and jets *)   (* x110ze: F42 m43 kite region (notes item 176) *)
specRhs[sp_, lam_, k_, spv_, K_] := If[KeyExistsQ[sp, "kiteS"], kiteRhsG[lam, k, spv, K, sp["ksgn"], sp["kiteS"]], If[KeyExistsQ[sp, "kite"], kiteRhs[lam, k, spv, K, Lookup[sp, "kfac", -4]], If[KeyExistsQ[sp, "twinRhs"], With[{r = Expand[sp["twinRhs"]]}, Total[Table[eps^o Coefficient[r, eps, o], {o, Exponent[r, eps, Min], K}]]],
   specRhsF[sp, lam, k, spv, K]]]]; Get[odir <> "region_eikonal_soft_v2.m"]; Get[odir <> "region_eikonal_soft_kite.m"]; Get[odir <> "region_eikonal_inner_pole.m"]; Get[odir <> "region_nested_two_trees.m"]; tfTwo = MemberQ[args, "tf2"]; DownValues[specRhsSlow] = DownValues[specRhsF] /. specRhsF -> specRhsSlow; If[! MemberQ[args, "slowrhs"], Get[odir <> "fast_region_right_hand_side.m"];
  (* x166c: x158 replaced specRhsF as a whole and so dropped the "2fe" (x111_box1b) and "prod" (x111_factspec) wrappers; its fast function
     is the BASE of that chain (same term types as x110q's specRhs): install it as specRhsB0 and rebuild specRhsF from the saved chain *)
  DownValues[specRhsB0] = DownValues[specRhsF] /. specRhsF -> specRhsB0; DownValues[specRhsF] = DownValues[specRhsSlow] /. specRhsSlow -> specRhsF];   (* x158: order-by-order assembly of the rhs series *)
Get[odir <> If[Length[args] >= 3, args[[3]], "holonomic_box_values.m"]]; Get[odir <> "transport_coefficients_numerical.m"];
need = Union[Flatten[Table[Cases[Get[f]["value"], G1[{"HJ", h_, s_, q_, n_}] :> {h, s, n}, Infinity], {f, FileNames["*.m", odir <> "keyval/vc"]}], 1]];
byh = GroupBy[need, First]; hids = Sort[Keys[byh]];
stamp["store uses ", Length[need], " (transport, pole, order) triples of ", Length[hids], " transports"];
Do[Module[{h = hids[[i]], def, poles, kn, file, old, r, tt},
   file = odir <> "keyval/hj/" <> h <> ".num.m"; def = Get[odir <> "keyval/hj/" <> h <> ".def.m"];
   poles = Union[byh[h][[All, 2]]]; kn = Max[byh[h][[All, 3]]];
   old = If[FileExistsQ[file], Get[file], <||>];
   If[AllTrue[poles, KeyExistsQ[old, {#, 1, kn}] &], stamp[h, ": present"],
    tt = AbsoluteTiming[hjNum[def, poles, kn]]; r = tt[[2]];
    stamp[h, " ", InputForm[def["tag"]], " twist ", InputForm[{def["al"], def["be"], def["facs"]}], ": dim ", Length[First[Values[def["Nt"]]]], ", poles ", Length[poles], ", orders 0..", kn, ": ", Round[tt[[1]]], " s, max |value| ",
     N[Max[Abs[Values[r]]], 4], ", numeric ", AllTrue[Values[r], NumericQ]];
    If[AllTrue[Values[r], NumericQ], With[{tmp = file <> ".tmp" <> ToString[$ProcessID]}, Put[r, tmp]; Quiet[RenameFile[tmp, file, OverwriteTarget -> True]]]]]], {i, Select[Range[Length[hids]], Mod[#, cn] == Mod[ci, cn] &]}];
stamp["done ", ci, "/", cn];
