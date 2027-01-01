(* print_hats.wls: Prints F1 and F2 from a result file. *)
(* print_hats (2026-12-23) = y17_show with plain-text output: one line per channel, structure function and monomial of Nf, cm1, cm2
   (closed quark loops: no photon -> Nf, one photon -> 1 + cm1, two photons -> 1 + cm2), N = 3; the hat518 file keeps N symbolic.
   usage: print_hats.wls <hat file in nnlo/> [digits = 20] *)
odir = "/path/to/workdir/detector_test/nnlo/"; args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
h = Get[odir <> args[[1]]]; dg = If[Length[args] >= 2, ToExpression[args[[2]]], 20];
num[x_] := StringReplace[ToString[N[x, dg], InputForm], {RegularExpression["`[0-9.]*"] -> "", "*^" -> "e"}];
mon[e_] := With[{f = DeleteCases[MapThread[If[#2 == 0, Nothing, #1 <> If[#2 == 1, "", "^" <> ToString[#2]]] &, {{"Nf", "cm1", "cm2"}, e}], Nothing]}, If[f === {}, "1", StringRiffle[f, " "]]];
Print["F-hat_1, F-hat_2 at O(alphaS^3), units alphaS^3 eq^2, Q = mu = 1, N = 3"];
Print["point (s, t, s23) = (", StringRiffle[ToString[InputForm[#]] & /@ h["point"], ", "], "); boundary tag: ", If[h["boundaryTag"] === "", "stored", h["boundaryTag"]],
  "; largest relative pole residual: ", num[SetPrecision[Max[Values[h["poleResidual"]]], 3]]];
Do[With[{cr = CoefficientRules[Expand[Together[h["hats"][ch][r] /. SUNN -> 3]], {Nf, cm1, cm2}]},
   Do[Print[StringPadRight[ch, 6], r, "  ", StringPadRight[mon[c[[1]]], 10], num[c[[2]]]], {c, SortBy[cr, First]}]], {ch, Keys[h["hats"]]}, {r, {"F1", "F2"}}];
