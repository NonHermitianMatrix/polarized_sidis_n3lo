(* write_amplitude_equations_transversity.wls: Writes the amplitude of a family as equations for Ratracer (transversity, flavour change). *)
(* write_amplitude_equations_transversity (2026-12-23) = y08_xxsetup with stage 2 writing the coefficients of sum_transversity as they are (no Together) and as many
   digits in the AMP label as the number of equations needs.  Former header follows. *)
(* y08_xxsetup (2026-12-23, notes 245(i)): write_kira_family_config_quark (stage 1) and write_ratracer_equations_quark (stage 2) for ONE family and ONE
   family-sum directory allch_e/fs_<tag>/, written to its own directory kf/<fam>_<suf>/ (the directories kf/<fam>/ of the UU run
   are not touched).  Used for the transversity block: tag = qq_XX, suf = xx.  The Kira family keeps the name <fam>, so the
   integrals and the production masters have the same names as in the UU run.
   usage: y08_xxsetup.wls <fam> <stage 1|2> <tag> <suf> *)
odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
fam = args[[1]]; stage = args[[2]]; tag = args[[3]]; suf = args[[4]];
k = odir <> "kf/" <> fam <> "_" <> suf <> "/"; fsf = odir <> "allch_e/fs_" <> tag <> "/" <> fam <> ".m";
If[! FileExistsQ[fsf], Print[fam, ": no family sum for ", tag]; Exit[3]];
r = Get[fsf];
str[a_] := fam <> "[" <> StringRiffle[ToString /@ a, ","] <> "]";
If[stage === "1",
 fl = Get[odir <> "allch_e/families.m"][fam];
 allI = Union[Cases[r, {i : {__Integer}, _} /; Length[i] == 9 :> i, Infinity]];
 Print[fam, " ", tag, ": integrals ", Length[allI]];
 If[allI === {}, Exit[3]];
 momStr[{{a_, b_}, c_}] := Module[{e = a k1 + b k2 - c . {p1, p2, p3}}, StringReplace[ToString[e, InputForm], " " -> ""]];
 sec[a_] := Flatten[Position[a, _?Positive, {1}]];
 ds[a_] := {Total[Select[a, Positive] - 1], -Total[Select[a, Negative]]};
 pareto[l_] := Select[Union[l], Function[x, NoneTrue[Union[l], # =!= x && #[[1]] >= x[[1]] && #[[2]] >= x[[2]] &]]];
 (* margin of one dot and one numerator power, as x87 (item 161) *)
 spec = Flatten[Function[g, With[{sc = g[[1, 1]]}, {Total[2^(sc - 1)], Length[sc] + #[[1]] + 1, #[[2]] + 1, #[[1]] + 1} & /@ pareto[g[[All, 2]]]]] /@ GatherBy[{sec[#], ds[#]} & /@ allI, First], 1];
 Print["sectors ", Length[Union[spec[[All, 1]]]], "; seed specifications ", Length[spec], "; max r, s, d: ", Max /@ Transpose[spec[[All, 2 ;;]]]];
 If[! DirectoryQ[k <> "config"], CreateDirectory[k <> "config", CreateIntermediateDirectories -> True]];
 Export[k <> "targets", StringRiffle[str /@ allI, "\n"] <> "\n", "Text"];
 Export[k <> "config/integralfamilies.yaml", "integralfamilies:\n  - name: " <> fam <> "\n    loop_momenta: [k1, k2]\n    top_level_sectors: [511]\n    propagators:\n" <>
   StringJoin[("      - [ \"" <> momStr[#] <> "\", 0]\n") & /@ fl], "Text"];
 Export[k <> "config/kinematics.yaml", "kinematics:\n  incoming_momenta: [p1, p2, p3]\n  outgoing_momenta: []\n  momentum_conservation: []\n  kinematic_invariants:\n    - [qq, 2]\n    - [s, 2]\n    - [t, 2]\n    - [s23, 2]\n  scalarproduct_rules:\n    - [ [p1, p1], 0]\n    - [ [p2, p2], -qq]\n    - [ [p3, p3], 0]\n    - [ [p1, p2], (qq+s)/2]\n    - [ [p1, p3], (qq+s-s23+t)/2]\n    - [ [p2, p3], (-qq-t)/2]\n  symbol_to_replace_by_one: qq\n", "Text"];
 Export[k <> "job.yaml", "jobs:\n  - reduce_sectors:\n      reduce:\n" <>
   StringJoin[("        - {topologies: [" <> fam <> "], sectors: [" <> ToString[#[[1]]] <> "], r: " <> ToString[#[[2]]] <> ", s: " <> ToString[#[[3]]] <> ", d: " <> ToString[#[[4]]] <> "}\n") & /@ spec] <>
   "      select_integrals:\n        select_mandatory_list:\n          - \"targets\"\n      run_initiate: input\n      integral_ordering: 2\n", "Text"];
 Print["written ", k]; Exit[0]];
(* stage 2: AMP[i] = Sum c_a FAM[a], one equation per (projection, colour monomial); integrals of trivial sectors dropped *)
nts = ToExpression[First[StringSplit[#]]] & /@ Select[StringSplit[Import[k <> "sectormappings/" <> fam <> "/nonTrivialSector", "Text"], "\n"], StringLength[StringTrim[#]] > 0 &];
Print[fam, ": non-trivial sectors ", Length[nts]];
secid[a_] := Total[2^(Flatten[Position[a, _?Positive, {1}]] - 1)];
live[a_] := MemberQ[nts, secid[a]];
cstr[c_] := StringReplace[ToString[c, InputForm, PageWidth -> Infinity], {" " -> "", "\n" -> ""}];
okQ[c_] := Complement[Union[Cases[c, _Symbol, {0, Infinity}]], {s, t, s23, d}] === {};
block[head_, terms_] := StringRiffle[Prepend[(str[#[[1]]] <> "*(" <> cstr[#[[2]]] <> ")") & /@ terms, head <> "*(-1)"], "\n"];
rows = {}; dropped = 0;
KeyValueMap[Function[{lab, mons}, KeyValueMap[Function[{mono, lst}, Module[{tm = Select[lst, live[#[[1]]] &]},
      dropped += Length[lst] - Length[tm];
      (* y12: the coefficients are written as they are (sums of polynomials over simple denominators), no common denominator *)
      tm = {#[[1]], #[[2]] /. {Q2 -> 1, D -> d}} & /@ tm;
      tm = DeleteCases[tm, {_, 0}];
      If[! AllTrue[tm[[All, 2]], okQ], Print["unexpected symbol in ", {tag, lab, mono}]; Exit[1]];
      If[tm =!= {}, AppendTo[rows, {{tag, lab, mono}, tm}]]]], mons]], r];
nd = Max[3, IntegerLength[Length[rows]]];
amap = rows[[All, 1]];
eqs = MapIndexed[block["AMP[" <> StringRiffle[ToString /@ IntegerDigits[#2[[1]], 10, nd], ","] <> "]", #1[[2]]] &, rows];
Print["AMP equations ", Length[eqs], " (projection, colour monomial); integrals in trivial sectors dropped ", dropped];
If[eqs === {}, Exit[3]];
Export[k <> "extra.eqns", StringRiffle[eqs, "\n\n"] <> "\n\n", "Text"];
Put[amap, k <> "amp_map.m"];
Print["written ", k, "extra.eqns, ", Round[FileByteCount[k <> "extra.eqns"]/10.^6, 0.01], " MB"];
