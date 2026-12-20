(* x95c_export (2026-12-19, notes 245(h)) = x95b_export for the families on the command line only, output allch_e/export_step3_sl_<ctag>.txt
   (the shared export_step3_sl.txt is not touched).  usage: export_blocks_for_region_census.wls <ctag> <fam1> <fam2> ... *)
(* x95b_export (2026-12-06, item 166): plain-text export for the local region finder (x96) and the square-root census.
   For every family with x92 (_blocks.m) and x93 (_letters.m) output:
     EXP <fam> <block> <lines of the sector, comma separated> <eps-dependent exponents>   -- one per exponent block
     SQRT <fam> <block> <size> <factor> <a values>                                       -- blocks with a half-integer residue
   usage: x95b_export.wls [suf]  -> allch_e/export_step3<suf>.txt *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; suf = "_sl"; ctag = args[[1]]; fams = Drop[args, 1];
done = Select[fams, FileExistsQ[odir <> "Kfam/" <> # <> suf <> "_blocks.m"] && FileExistsQ[odir <> "Kfam/" <> # <> suf <> "_letters.m"] &];
abOf[pr_] := {(pr[[2]] - pr[[1]])/4, (11 pr[[1]] - 7 pr[[2]])/4};
out = OpenWrite[odir <> "allch_e/export_step3" <> suf <> "_" <> ctag <> ".txt"]; nexp = 0; nsq = 0;
Do[Module[{rows = Get[odir <> "Kfam/" <> F <> suf <> "_blocks.m"]["Rows"], lt = Get[odir <> "Kfam/" <> F <> suf <> "_letters.m"]},
   Do[If[! StringQ[r[[9]]], With[{ex = Select[lam /. Solve[r[[9]] == 0, lam], ! FreeQ[#, eps] &]},
       (* an entangled block can mix sectors: all its sectors, separated by ";" *)
       If[ex =!= {}, nexp++; WriteString[out, "EXP ", F, " ", r[[1]], " ",
          StringRiffle[StringRiffle[ToString /@ #, ","] & /@ Union[Flatten[Position[List @@ #, _?Positive]] & /@ r[[4]]], ";"], " ",
          StringReplace[ToString[InputForm[Union[ex]]], " " -> ""], "\n"]]]], {r, rows}];
   Do[Do[If[ListQ[row[[4]]], With[{as = Union[Flatten[Table[Round[Re[abOf[pr][[1]]], 1/1000], {pr, row[[4]]}]]]},
        If[AnyTrue[as, ! IntegerQ[#] &], nsq++; WriteString[out, "SQRT ", F, " ", row[[1]], " ", row[[2]], " ",
           StringReplace[ToString[InputForm[f]], " " -> ""], " ", StringReplace[ToString[InputForm[as]], " " -> ""], "\n"]]]], {row, lt[f]}], {f, Keys[lt]}]],
  {F, done}];
Close[out];
Print["families ", Length[done], "; exponent blocks ", nexp, "; (block, factor) pairs with half-integer residues ", nsq];
