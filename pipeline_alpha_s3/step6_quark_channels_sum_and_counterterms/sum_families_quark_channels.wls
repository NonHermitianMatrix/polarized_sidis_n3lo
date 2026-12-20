(* x206g_sum (2026-12-17, notes item 244(z)) = x206f_sum with argument 5 = comma-separated families that read their _sl transport even
   when a numerator basis _sl_nb.m exists (its _slnb chain not finished yet).  usage: sum_families_quark_channels.wls ye out ovr tag slF *)
(* x206f_sum (2026-12-17, notes item 244(z)) = x206e_sum with argument 4 = tag: a family reads <transport file>.<tag> when it exists
   (x200v at 240 digits, tag v240), else its production file; the families without it are listed.  usage: sum_families_quark_channels_v1.wls ye out ovr tag *)
(* x206e_sum (2026-12-16, notes item 244(z)) = x206d_sum with the planar families P1, P2, P3 in the sum: x206-x206d read only F*_sl_disc.m,
   so the planar families (all leading-colour integrals, item 126, and their full-colour coefficients) were missing from every key. *)
(* x206d_sum (2026-12-16) = x206c_sum with the override fixed (pick0 is the original definition).
   x206c_sum (2026-12-16, notes item 244(w)) = x206b_sum with arguments [ye] [output file in Kfam/] [comma-separated families whose
   .x200r transport is used instead of the current one]; defaults reproduce x206b.  usage: x206c_sum.wls [ye] [out] [F13,F40,..] *)
(* x206b_sum (2026-12-14, notes item 242(t)) = x206_sum with (1) the Put fixed: the inner Select used #2 of the outer pure function
   (Function::slotn), so the "ser" lists of sum206.m were not truncated correctly; (2) per family the lowest exact order over its keys
   ("famExact"), printed sorted, i.e. the families that limit each key.
   x206_sum (2026-12-14, notes item 240(c)): step 6a, the sum over families per amplitude structure at y_e (item 231(f)):
   Omega_key = Sum_F omega_F,key (x200* output Kfam/<F><suf>_tr200.m; suffix _slnb for the numerator-basis families, else _sl),
   exact through the lowest exact order of the contributing families.  Lists the families with a discontinuity system and no result.
   Output Kfam/sum206.m = <|key -> <|"exactTo", "ser" -> {{o, value}..}, "fams"|>, "missing" -> {..}|>.
   usage: x206_sum.wls [ye = 1/3] *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ye = If[Length[args] >= 1, ToExpression[args[[1]]], 1/3];
out = If[Length[args] >= 2, args[[2]], "sum206.m"]; ovr = If[Length[args] >= 3, StringSplit[args[[3]], ","], {}];   (* x206c *)
fams = SortBy[StringReplace[FileNameTake /@ Join[FileNames["F*_sl_disc.m", odir <> "Kfam"], FileNames["P*_sl_disc.m", odir <> "Kfam"]], "_sl_disc.m" -> ""], {StringTake[#, 1], ToExpression[StringDrop[#, 1]]} &];   (* x206e: P1-P3 included *)
slF = If[Length[args] >= 5, StringSplit[args[[5]], ","], {}];   (* x206g *)
pick0[F_] := Which[! MemberQ[slF, F] && FileExistsQ[odir <> "Kfam/" <> F <> "_sl_nb.m"],If[FileExistsQ[#], #, None] &[odir <> "Kfam/" <> F <> "_slnb_tr200.m"],
   True, If[FileExistsQ[#], #, None] &[odir <> "Kfam/" <> F <> "_sl_tr200.m"]];
tag = If[Length[args] >= 4, args[[4]], ""]; noTag = {};   (* x206f *)
pick[F_] := With[{f = pick0[F]}, Which[f === None, None, MemberQ[ovr, F], f <> ".x200r", tag =!= "" && FileExistsQ[f <> "." <> tag], f <> "." <> tag, True, If[tag =!= "", AppendTo[noTag, F]]; f]];   (* x206d: override; x206c assigned pick0 = pick (the symbol), so pick recursed and no family was read *)
Print["x206e: output Kfam/", out, "; families read from their .x200r transport: ", ovr, "; forced _sl (x206g): ", slF];
tot = <||>; missing = {}; famExact = <||>;
Do[With[{f = pick[F]}, If[f === None, AppendTo[missing, F],
    With[{om = Get[f]["res"][ye]["omega"]},
     (* item 242: "qq_UU_v3" (14 families) is an exact copy of "qq_UU" (all 124 blocks identical, logs_x01/v3cmp.py): dropped *)
     KeyValueMap[Function[{key, v}, If[key[[1]] =!= "qq_UU_v3", Module[{old = Lookup[tot, Key[key], <|"exactTo" -> Infinity, "ser" -> <||>, "fams" -> {}|>], s},
         s = old["ser"]; Do[s[o[[1]]] = Lookup[s, o[[1]], 0] + o[[2]], {o, v["ser"]}];
         tot[key] = <|"exactTo" -> Min[old["exactTo"], v["exactTo"]], "ser" -> s, "fams" -> Append[old["fams"], F]|>;
         famExact[F] = Min[Lookup[famExact, F, Infinity], v["exactTo"]]]]], om]]]], {F, fams}];
Print["x206f: families without a .", tag, " transport (production file used): ", noTag];
Print["families with a discontinuity system: ", Length[fams], "; with a transport result: ", Length[fams] - Length[missing], "; missing: ", missing];
Do[With[{v = tot[key]}, Print[key, ": ", Length[v["fams"]], " families, exact through eps^", v["exactTo"], "; ",
    Table[{o, N[v["ser"][o], 12]}, {o, Select[Sort[Keys[v["ser"]]], # <= v["exactTo"] &]}]]], {key, Keys[tot]}];
Print["lowest exact order per family (over its keys): ", Normal[Sort[famExact]]];
Put[Join[Association[KeyValueMap[Function[{k, v}, k -> <|"exactTo" -> v["exactTo"], "ser" -> Select[Sort[Normal[v["ser"]]], First[#] <= v["exactTo"] &], "fams" -> v["fams"]|>], tot]],
   <|"missing" -> missing, "famExact" -> famExact|>], odir <> "Kfam/" <> out];
