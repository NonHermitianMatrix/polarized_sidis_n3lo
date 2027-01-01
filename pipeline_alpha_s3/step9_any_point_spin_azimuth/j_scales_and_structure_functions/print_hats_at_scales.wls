(* print_hats_at_scales.wls: Prints the results for given scales. *)
(* print_hats_at_scales (2026-12-28): numbers from hatmu_<pt>.m at given scales.  usage: print_hats_at_scales.wls <s> <t> <s23> <muF^2/Q^2> <muR^2/Q^2> [digits] *)
D0 = "/path/to/workdir/detector_test/nnlo/"; args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
pt = StringReplace[StringRiffle[ToString[InputForm[ToExpression[#]]] & /@ args[[1 ;; 3]], "_"], {"/" -> "o", "-" -> "m"}];
{mf, mr} = ToExpression /@ args[[4 ;; 5]]; dg = If[Length[args] >= 6, ToExpression[args[[6]]], 14]; h = Get[D0 <> "hatmu_" <> pt <> ".m"];
num[x_] := StringReplace[ToString[N[x, dg], InputForm], {RegularExpression["`[0-9.]*"] -> "", "*^" -> "e"}];
mon[e_] := With[{f = MapThread[If[#2 == 0, Nothing, #1 <> If[#2 == 1, "", "^" <> ToString[#2]]] &, {{"Nf", "cm1", "cm2"}, e}]}, If[f === {}, "1", StringRiffle[f, " "]]];
Print["F-hat_1, F-hat_2 at O(alphaS^3), units alphaS(muR)^3 eq^2, Q = 1, N = 3, muF^2 = ", mf, ", muR^2 = ", mr];
Do[Print["== ", b]; Do[Do[Print[StringPadRight[ch, 6], r, "  ", StringPadRight[mon[c[[1]]], 10], num[c[[2]]]],
     {c, SortBy[CoefficientRules[Expand[h[b][ch][r] /. {SUNN -> 3, LF -> Log[N[mf, 60]], LR -> Log[N[mr/mf, 60]]}], {Nf, cm1, cm2}], First]}], {ch, Keys[h[b]]}, {r, {"F1", "F2"}}], {b, Select[Keys[h], ! StringStartsQ[#, "NLO"] &]}];
