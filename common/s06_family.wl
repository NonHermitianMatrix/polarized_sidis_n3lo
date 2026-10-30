(* s06_family.wl: family settings shared by the s06 pipeline scripts (Get from each; no FeynCalc needed).
   FAMILY (environment) selects the family, e.g. FAMILY=rr154; it must be a family of s05_result/masters.json.
   Defines: famName, kind (RR|RV), famRec (masters.json record), kiraSrc (s05 Kira directory), ffbDir (Kira directory of
   the d-factorizing basis), out (results: s06_result/fam/<family>), topSector (Kira b-string), topSectorInt (integer:
   Kira reads the leftmost digit as propagator 1, so the digits are reversed), nLines (lines of the top sector).
   SECTOR=<id>: per-sector mode (below). *)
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
(* SECTOR=<id> (PLAN §12): one distinct sector of s06_result/sec/sector_list.m on its maximal cut. FAMILY must be its
   representative family; masters = the sector masters; Kira directory s06_sec/<id>/<family>; results s06_result/sec/<id> *)
If[StringQ[Environment["SECTOR"]],
  secRec = SelectFirst[Get[FileNameJoin[{root, "common", "s06_result", "sec", "sector_list.m"}]], #["id"] === Environment["SECTOR"] &];
  If[MissingQ[secRec] || secRec["family"] =!= famName, WriteString["stdout", "SECTOR ", Environment["SECTOR"], " not found or not in FAMILY ", famName, "\n"]; Exit[1]];
  famRec = Append[famRec, "masters" -> If[StringQ[Environment["SECTOR_NMASTERS"]], ToExpression[Environment["SECTOR_NMASTERS"]], Length[secRec["masters"]]]];   (* masters on the cut (s06_sector_de.sh) *)
  ffbDir = FileNameJoin[{work, "s06_sec", Environment["SECTOR"], famName}];
  out = FileNameJoin[{root, "common", "s06_result", "sec", Environment["SECTOR"]}]; Quiet[CreateDirectory[out, CreateIntermediateDirectories -> True]]];
(* S06_SUB=<name>: a closed subsystem (s06_subsystem.wls, decision D19) in out/sub_<name>; the canonical-form steps
   read and write there unchanged *)
If[StringQ[Environment["S06_SUB"]], out = FileNameJoin[{out, "sub_" <> Environment["S06_SUB"]}]; Quiet[CreateDirectory[out]]];
topSector = First[StringCases[Import[FileNameJoin[{kiraSrc, "config", "integralfamilies.yaml"}], "Text"],
    "top_level_sectors: [" ~~ b : ("b" ~~ ("0" | "1") ..) ~~ "]" :> b]];
topSectorInt = FromDigits[Reverse[ToExpression /@ Characters[StringDrop[topSector, 1]]], 2];
nLines = StringCount[topSector, "1"];
