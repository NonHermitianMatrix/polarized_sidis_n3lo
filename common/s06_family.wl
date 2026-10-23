(* s06_family.wl: family settings shared by the s06 pipeline scripts (Get from each; no FeynCalc needed).
   FAMILY (environment) selects the family, e.g. FAMILY=rr154; it must be a family of s05_result/masters.json.
   Defines: famName, kind (RR|RV), famRec (masters.json record), kiraSrc (s05 Kira directory), ffbDir (Kira directory of
   the d-factorizing basis), out (results: s06_result/fam/<family>), topSector (Kira b-string), topSectorInt (integer:
   Kira reads the leftmost digit as propagator 1, so the digits are reversed), nLines (lines of the top sector). *)
root = "/u/home/r/rushil/polarized_sidis_n3lo"; work = "/u/scratch/r/rushil/polarized_sidis_n3lo_work";
famName = Environment["FAMILY"];
If[!StringQ[famName], WriteString["stdout", "FAMILY not set\n"]; Exit[1]];
famRec = SelectFirst[Import[root <> "/common/s05_result/masters.json", "RawJSON"]["families"], #["family"] === famName &];
If[MissingQ[famRec], WriteString["stdout", "FAMILY ", famName, " not in masters.json\n"]; Exit[1]];
kind = famRec["kind"];
kiraSrc = FileNameJoin[{work, "s05_kira", kind, famName}];
ffbDir = FileNameJoin[{work, "s06_ffb", famName}];
out = FileNameJoin[{root, "common", "s06_result", "fam", famName}];
Quiet[CreateDirectory[out, CreateIntermediateDirectories -> True]];
topSector = First[StringCases[Import[FileNameJoin[{kiraSrc, "config", "integralfamilies.yaml"}], "Text"],
    "top_level_sectors: [" ~~ b : ("b" ~~ ("0" | "1") ..) ~~ "]" :> b]];
topSectorInt = FromDigits[Reverse[ToExpression /@ Characters[StringDrop[topSector, 1]]], 2];
nLines = StringCount[topSector, "1"];
