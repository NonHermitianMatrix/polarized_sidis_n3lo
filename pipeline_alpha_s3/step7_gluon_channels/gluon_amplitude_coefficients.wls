(* x246_gK (2026-12-18, notes item 245): amplitude coefficients of the gluon channels on the production master list of a family.
   Input Kfam_g/<fam><tag>_sl.m for the tags given (x89g), production Kfam/<fam>_sl.m, cut table logs_x01/family_lists/cut_sets.txt
   (x359: lines "<fam> dep <n> <cut> ..", a cut = three line numbers whose F-monomial has a coefficient proportional to s23).
   A master outside the production list whose positive lines contain no cut has no normal threshold at s23 = 0 (the cut
   criterion of x357, as for the production masters outside the discontinuity system): dropped, listed under "dropped".
   Output Kfam_g/<fam>_sl.m = <|"Masters" -> production list, "K" -> <|key -> coefficients on that list|>,
   "newK" -> <|key -> {{master, coefficient}..}|> (masters outside the production list WITH a cut: they need their own values),
   "dropped" -> masters outside the production list without a cut|>.
   usage: gluon_amplitude_coefficients.wls <fam> <tag1,tag2,..> *)
odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; tags = StringSplit[args[[2]], ","];
cl = SelectFirst[StringSplit /@ StringSplit[Import[odir <> "logs_x01/family_lists/cut_sets.txt", "Text"], "\n"], Length[#] >= 1 && First[#] === fam &, None];
If[cl === None, Print["FAIL: family not in the cut table"]; Exit[1]];
cuts = If[Length[cl] > 3, (ToExpression /@ Characters[#]) & /@ Drop[cl, 3], {}];
cutQ[m_] := With[{p = Flatten[Position[List @@ m, _?Positive, {1}, Heads -> False]]}, AnyTrue[cuts, SubsetQ[p, #] &]];
pf = odir <> "Kfam/" <> fam <> "_sl.m";
prod = If[FileExistsQ[pf], Get[pf]["Masters"], {}]; pos = Association[Thread[prod -> Range[Length[prod]]]];
KA = <||>; newK = <||>; used = {}; dropped = {};
Do[With[{f = odir <> "Kfam_g/" <> fam <> tg <> "_sl.m"}, If[FileExistsQ[f], Module[{g = Get[f], ms, ip, inew},
     ms = g["Masters"]; ip = Flatten[Position[ms, m_ /; KeyExistsQ[pos, m], {1}, Heads -> False]]; inew = Complement[Range[Length[ms]], ip];
     dropped = Union[dropped, Select[ms[[inew]], ! cutQ[#] &]]; inew = Select[inew, cutQ[ms[[#]]] &];
     AppendTo[used, tg];
     KeyValueMap[Function[{key, kv}, Module[{v = ConstantArray[0, Length[prod]]},
         If[KeyExistsQ[KA, key], Print["FAIL: key twice ", InputForm[key]]; Exit[1]];
         Do[v[[pos[ms[[i]]]]] = kv[[i]], {i, ip}]; KA[key] = v;
         With[{nw = Select[Table[{ms[[i]], kv[[i]]}, {i, inew}], #[[2]] =!= 0 &]}, If[nw =!= {}, newK[key] = nw]]]], g["K"]]]]], {tg, tags}];
Put[<|"Masters" -> prod, "K" -> KA, "newK" -> newK, "dropped" -> dropped|>, odir <> "Kfam_g/" <> fam <> "_sl.m"];
Print[fam, ": tags ", used, "; cuts ", cuts, "; keys ", Length[KA], "; production masters ", Length[prod], "; masters outside that list without a cut (dropped) ",
  Length[dropped], "; keys with coefficients on other masters ", Length[newK], "; those masters ", InputForm[Union[Flatten[Values[newK][[All, All, 1]]]]]];
