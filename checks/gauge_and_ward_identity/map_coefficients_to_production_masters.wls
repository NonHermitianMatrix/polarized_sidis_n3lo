(* map_coefficients_to_production_masters (2026-12-18, notes item 246) = x246w_gK with a fourth argument <y>: the coefficients of the input were reduced at
   s23 = y (omega at y_e needs K only there), so the production coefficients are compared at s23 = y.
   usage: map_coefficients_to_production_masters.wls <fam> <tags> <out> <y>
   x246w_gK (2026-12-18, notes item 246) = gluon_amplitude_coefficients with a third argument <out>: output Kfam_g/<fam><out>_sl.m (the gluon file
   Kfam_g/<fam>_sl.m is not written), and a certificate: for every key {"qqbar_WI", "G" | "PP", monomial} the coefficients are
   compared with the production key {"qqbar_UU", same, same} of Kfam/<fam>_sl.m on the production master list.
   usage: x246w_gK.wls <fam> <tag1,tag2,..> <out>
   gluon_amplitude_coefficients (2026-12-18, notes item 245): amplitude coefficients of the gluon channels on the production master list of a family.
   Input Kfam_g/<fam><tag>_sl.m for the tags given (x89g), production Kfam/<fam>_sl.m, cut table logs_x01/family_lists/cut_sets.txt
   (x359: lines "<fam> dep <n> <cut> ..", a cut = three line numbers whose F-monomial has a coefficient proportional to s23).
   A master outside the production list whose positive lines contain no cut has no normal threshold at s23 = 0 (the cut
   criterion of x357, as for the production masters outside the discontinuity system): dropped, listed under "dropped".
   Output Kfam_g/<fam>_sl.m = <|"Masters" -> production list, "K" -> <|key -> coefficients on that list|>,
   "newK" -> <|key -> {{master, coefficient}..}|> (masters outside the production list WITH a cut: they need their own values),
   "dropped" -> masters outside the production list without a cut|>.
   usage: gluon_amplitude_coefficients.wls <fam> <tag1,tag2,..> *)
odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; tags = StringSplit[args[[2]], ","]; outn = args[[3]]; ypt = ToExpression[args[[4]]];
cl = SelectFirst[StringSplit /@ StringSplit[Import[odir <> "logs_x01/family_lists/cut_sets.txt", "Text"], "\n"], Length[#] >= 1 && First[#] === fam &, None];
If[cl === None, Print["FAIL: family not in the cut table"]; Exit[1]];
cuts = If[Length[cl] > 3, (ToExpression /@ Characters[#]) & /@ Drop[cl, 3], {}];
cutQ[m_] := With[{p = Flatten[Position[List @@ m, _?Positive, {1}, Heads -> False]]}, AnyTrue[cuts, SubsetQ[p, #] &]];
pf = odir <> "Kfam/" <> fam <> "_sl.m";
pfile = If[FileExistsQ[pf], Get[pf], <|"Masters" -> {}, "K" -> <||>|>]; prod = pfile["Masters"]; pos = Association[Thread[prod -> Range[Length[prod]]]];
KA = <||>; newK = <||>; used = {}; dropped = {};
Do[With[{f = odir <> "Kfam_g/" <> fam <> tg <> "_sl.m"}, If[FileExistsQ[f], Module[{g = Get[f], ms, ip, inew},
     ms = g["Masters"]; ip = Flatten[Position[ms, m_ /; KeyExistsQ[pos, m], {1}, Heads -> False]]; inew = Complement[Range[Length[ms]], ip];
     dropped = Union[dropped, Select[ms[[inew]], ! cutQ[#] &]]; inew = Select[inew, cutQ[ms[[#]]] &];
     AppendTo[used, tg];
     KeyValueMap[Function[{key, kv}, Module[{v = ConstantArray[0, Length[prod]]},
         If[KeyExistsQ[KA, key], Print["FAIL: key twice ", InputForm[key]]; Exit[1]];
         Do[v[[pos[ms[[i]]]]] = kv[[i]], {i, ip}]; KA[key] = v;
         With[{nw = Select[Table[{ms[[i]], kv[[i]]}, {i, inew}], #[[2]] =!= 0 &]}, If[nw =!= {}, newK[key] = nw]]]], g["K"]]]]], {tg, tags}];
Put[<|"Masters" -> prod, "K" -> KA, "newK" -> newK, "dropped" -> dropped|>, odir <> "Kfam_g/" <> fam <> outn <> "_sl.m"];
cert = Select[Keys[KA], #[[1]] === "qqbar_WI" && MemberQ[{"G", "PP"}, #[[2]]] &];
pk[key_] := {"qqbar_UU", key[[2]], key[[3]]};
same = Count[cert, key_ /; KeyExistsQ[pfile["K"], pk[key]] && AllTrue[Together[KA[key] - (pfile["K"][pk[key]] /. s23 -> ypt)], # === 0 &]];
only = Select[Keys[pfile["K"]], #[[1]] === "qqbar_UU" && ! KeyExistsQ[KA, {"qqbar_WI", #[[2]], #[[3]]}] && AnyTrue[pfile["K"][#], # =!= 0 &] &];
Print[fam, ": certificate G, PP at s23 = ", ypt, ", coefficients free of s23 ", FreeQ[Values[KA], s23], ": keys here ", Length[cert], ", identical to the production key ", same, ", different or absent in production ",
  Length[cert] - same, " ", InputForm[Select[cert, ! (KeyExistsQ[pfile["K"], pk[#]] && AllTrue[Together[KA[#] - (pfile["K"][pk[#]] /. s23 -> ypt)], # === 0 &]) &]],
  "; non-zero production q qbar keys absent here ", Length[only], " ", InputForm[only], "; QP keys ", Count[Keys[KA], k_ /; k[[2]] === "QP"]];
Print[fam, ": tags ", used, "; cuts ", cuts, "; keys ", Length[KA], "; production masters ", Length[prod], "; masters outside that list without a cut (dropped) ",
  Length[dropped], "; keys with coefficients on other masters ", Length[newK], "; those masters ", InputForm[Union[Flatten[Values[newK][[All, All, 1]]]]]];
