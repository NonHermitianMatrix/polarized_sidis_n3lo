(* x420_gplug (2026-12-19, notes 245(g)): gluon-amplitude coefficients on masters that are not production masters of their own family
   (Kfam_g/<A>_sl.m "newK", x246_gK) are moved onto the identical integrals of families with stored class matrices.  Map file lines
   A|index vector in A|B|suffix of B|index vector in B (x419_gmap.py: l -> M l + s, |det M| = 1, so A[v] = B[w] exactly).
   Output per target B: Kfam_g/<B>_from<A>_sl.m = <|"Masters" -> production list of B, "K" -> <|key -> coefficients|>|>, the kfile format of
   x200gch_transport.  Prints the newK masters of A that have no image (they need their own values).
   usage: move_gluon_coefficients_to_shared_masters.wls <A> <map file> *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; famA = args[[1]];
mp = Select[StringSplit[#, "|"] & /@ StringSplit[Import[odir <> args[[2]], "Text"], "\n"], Length[#] == 5 && #[[1]] === famA &];
toM[f_, s_] := ToExpression[f <> "[" <> s <> "]"];
img = Association[Table[toM[famA, r[[2]]] -> {r[[3]], toM[r[[3]], r[[5]]]}, {r, mp}]];
nk = Get[odir <> "Kfam_g/" <> famA <> "_sl.m"]["newK"];
unplaced = Union[Select[Flatten[Values[nk][[All, All, 1]]], ! KeyExistsQ[img, #] &]];
Do[Module[{prod = Get[odir <> "Kfam/" <> B <> "_sl.m"]["Masters"], pos, KB = <||>, miss = {}},
   pos = Association[Thread[prod -> Range[Length[prod]]]];
   KeyValueMap[Function[{key, lst}, Module[{v = ConstantArray[0, Length[prod]], hit = False},
       Do[With[{im = img[e[[1]]]}, If[! MissingQ[im] && im[[1]] === B,
           If[KeyExistsQ[pos, im[[2]]], v[[pos[im[[2]]]]] += e[[2]]; hit = True, AppendTo[miss, im[[2]]]]]], {e, lst}];
       If[hit, KB[key] = v]]], nk];
   If[miss =!= {}, Print["FAIL: images not production masters of ", B, ": ", InputForm[Union[miss]]]; Exit[1]];
   Put[<|"Masters" -> prod, "K" -> KB|>, odir <> "Kfam_g/" <> B <> "_from" <> famA <> "_sl.m"];
   Print["x420 ", famA, " -> ", B, ": keys ", Length[KB], "; masters placed ", Count[Values[img][[All, 1]], B]]],
  {B, Union[mp[[All, 3]]]}];
Print["x420 ", famA, ": targets ", Union[mp[[All, 3]]], "; newK masters without image ", Length[unplaced], " ", InputForm[unplaced]];
