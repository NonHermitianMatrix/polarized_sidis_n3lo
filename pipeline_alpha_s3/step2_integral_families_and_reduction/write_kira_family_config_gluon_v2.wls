(* x87h_kira_family (2026-12-18) = x87g_kira_family with the numerator margin only for target rank <= 4: the margin of item 161 serves the
   s23-derivatives of the masters (low rank); on the rank 5 and 6 gg targets it spread rank 7 seeds to all subsectors (F115 gg: Kira killed at 128 GB).
   Seeds for F115 gg: 295k -> 155k (gq: 168k, 26 GB).  A seed set that is too small shows up in x89g as masters outside the production set. *)
(* x87g_kira_family (2026-12-18, notes item 245) = x87_kira_family for the gluon channels: directory kf/<fam><GF_TAG>/ (environment GF_TAG), family sums from the
   directories of the environment variable GF_FS (comma separated, relative to allch_e/).  The production kf/<fam>/ and Kfam/ are not touched. *)
(* x87_kira_family (2026-12-06, item 159): Kira export (run_initiate: input) of the IBP system of one family of
   allch_e/families.m, seeds per sector from the integrals of that family in every allch_e/fs_*/<fam>.m (all channels,
   spins, projections, colour monomials): Pareto-maximal (dots, numerator power) pairs, as m04.  Then (stage 2, after
   run_kira_export_ibp_system.sh) x88 writes the AMP equations.  Lines {{a,b},c}: momentum a k1 + b k2 - c.(p1,p2,p3), p1 = p, p2 = q, p3 = k.
   usage: write_kira_family_config_quark.wls <fam>   -> kf/<fam>/{config, job.yaml, targets} *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]];
fl = Get[odir <> "allch_e/families.m"][fam];
gtag = Environment["GF_TAG"]; If[! StringQ[gtag] || gtag === "", Print["GF_TAG not set"]; Exit[2]];
fsf = Select[(odir <> "allch_e/" <> # <> "/" <> fam <> ".m") & /@ StringSplit[Environment["GF_FS"], ","], FileExistsQ];
allI = Union @@ (Union[Cases[Get[#], {i : {__Integer}, _} /; Length[i] == 9 :> i, Infinity]] & /@ fsf);
Print[fam, ": files ", Length[fsf], ", integrals ", Length[allI]];
(* pass >= 2 (item 164): the s23-derivatives of the masters of the previous pass (der.eqns, x90) become targets and seed points
   too; a master with a dot gives a derivative with two, beyond the margin below (F9: 16 such integrals) *)
derF = odir <> "kf/" <> fam <> gtag <> "/der.eqns";
derI = If[FileExistsQ[derF], Union[ToExpression["{" <> # <> "}"] & /@ StringCases[Import[derF, "Text"], fam <> "[" ~~ x : Shortest[__] ~~ "]" :> x]], {}];
If[derI =!= {}, Print["  + ", Length[Complement[derI, allI]], " derivative integrals of the previous pass"]; allI = Union[allI, derI]];
If[allI === {}, Exit[0]];
momStr[{{a_, b_}, c_}] := Module[{e = a k1 + b k2 - c . {p1, p2, p3}}, StringReplace[ToString[e, InputForm], " " -> ""]];
sec[a_] := Flatten[Position[a, _?Positive, {1}]];
ds[a_] := {Total[Select[a, Positive] - 1], -Total[Select[a, Negative]]};
pareto[l_] := Select[Union[l], Function[x, NoneTrue[Union[l], # =!= x && #[[1]] >= x[[1]] && #[[2]] >= x[[2]] &]]];
(* margin of one dot and one numerator power (2026-12-06, item 161): seeds exactly at the targets' (r, s) leave the (r+1, s+1)
   integrals of their own IBP equations unreduced, which then pose as masters (F9: 240 "masters", dotted 8-line sectors) *)
spec = Flatten[Function[g, With[{sc = g[[1, 1]]}, {Total[2^(sc - 1)], Length[sc] + #[[1]] + 1, #[[2]] + If[#[[2]] <= 4, 1, 0], #[[1]] + 1} & /@ pareto[g[[All, 2]]]]] /@ GatherBy[{sec[#], ds[#]} & /@ allI, First], 1];
Print["sectors ", Length[Union[spec[[All, 1]]]], "; seed specifications ", Length[spec], "; max r, s, d: ", Max /@ Transpose[spec[[All, 2 ;;]]]];
k = odir <> "kf/" <> fam <> gtag <> "/"; If[! DirectoryQ[k <> "config"], CreateDirectory[k <> "config", CreateIntermediateDirectories -> True]];
str[a_] := fam <> "[" <> StringRiffle[ToString /@ a, ","] <> "]";
Export[k <> "targets", StringRiffle[str /@ allI, "\n"] <> "\n", "Text"];
Export[k <> "config/integralfamilies.yaml", "integralfamilies:\n  - name: " <> fam <> "\n    loop_momenta: [k1, k2]\n    top_level_sectors: [511]\n    propagators:\n" <>
   StringJoin[("      - [ \"" <> momStr[#] <> "\", 0]\n") & /@ fl], "Text"];
Export[k <> "config/kinematics.yaml", "kinematics:\n  incoming_momenta: [p1, p2, p3]\n  outgoing_momenta: []\n  momentum_conservation: []\n  kinematic_invariants:\n    - [qq, 2]\n    - [s, 2]\n    - [t, 2]\n    - [s23, 2]\n  scalarproduct_rules:\n    - [ [p1, p1], 0]\n    - [ [p2, p2], -qq]\n    - [ [p3, p3], 0]\n    - [ [p1, p2], (qq+s)/2]\n    - [ [p1, p3], (qq+s-s23+t)/2]\n    - [ [p2, p3], (-qq-t)/2]\n  symbol_to_replace_by_one: qq\n", "Text"];
Export[k <> "job.yaml", "jobs:\n  - reduce_sectors:\n      reduce:\n" <>
   StringJoin[("        - {topologies: [" <> fam <> "], sectors: [" <> ToString[#[[1]]] <> "], r: " <> ToString[#[[2]]] <> ", s: " <> ToString[#[[3]]] <> ", d: " <> ToString[#[[4]]] <> "}\n") & /@ spec] <>
   "      select_integrals:\n        select_mandatory_list:\n          - \"targets\"\n      run_initiate: input\n      integral_ordering: 2\n", "Text"];
Print["written ", k];
