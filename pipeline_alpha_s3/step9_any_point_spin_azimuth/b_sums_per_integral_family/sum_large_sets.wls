(* sum_large_sets.wls: The same for large sets: integrals without a cut are dropped when the files are read. *)
(* sum_large_sets (2026-12-24) = sum_linear_gluon_helicity with the cut imposed at reading: an entry whose integral has no cut set of its family
   (logs_x01/family_lists/cut_sets.txt) among its positive lines is not kept; such integrals vanish on the cut and decouple from the others
   in the reduction (notes of 2026-12-24 09:15; F30: 86 per cent of the block integrals).  The test comes before the CRC of the key.
   A family without a line in cut_sets.txt is kept whole; a family with no cut set is dropped.  Output as y48b (same merge). *)
(* sum_linear_gluon_helicity (2026-12-23) = y48_famsum with per-family part files, so that the merge holds one family at a time.
   y48_famsum (2026-12-23) = y11_famsum reading the bucket files of x84c_pfmap.wls (part w reads 1/16 of the data, binary, instead of
   parsing every text file in every part), parts written and merged in binary; sums, colour split and the family files are unchanged.
   usage: sum_linear_gluon_helicity.wls <ch> <spin> <w> <nw>  (nw a multiple of 16)  |  sum_linear_gluon_helicity.wls <ch> <spin> merge <nw>;  FS_TAG: suffix of the
   output directory (comparison runs). *)
(* y11_famsum (2026-12-23, notes 245(i)) = x86_famsum for a spin block whose insertion is polynomial in spin constants (XX: ca, cb, cc of
   x81): the constants are NOT substituted; they are split off like the colour factors (monomial key = exponents of SUNN, Nf, cm1, cm2,
   ca, cb, cc), so the coefficients stay as small as in UU.  The numbers ca, cb, cc are inserted at the point in the assembly (y11_assemble).
   Output allch_e/fs_<ch>_<spin>_sm/.  Former header follows. *)
(* x86_famsum (2026-12-06, item 159): sum of the family integrands of one channel/spin (x84 output pf_raw_<ch>_<spin>/) per family,
   projection and colour monomial.  Colour: every coefficient times the channel normalisation (2N for an initial quark,
   (N^2-1)(D-2) for an initial gluon, i.e. the inverse of the average) is a polynomial in N, 1/N, Nf, cm1, cm2 over a
   colour-free denominator; it is split into monomials so that each reduction has kinematics and d only.
   usage: x86_famsum.wls <ch> <spin> [w nw]   part w of nw  -> allch_e/fs_<ch>_<spin>/part_<w>.m
          x86_famsum.wls <ch> <spin> merge nw               -> allch_e/fs_<ch>_<spin>/<family>.m = <|lab -> <|monomial -> {{index, coeff}..}|>|>,
   with the normalisation stored in allch_e/fs_<ch>_<spin>/norm.m.  Without [w nw]: everything in one process (= nw 1 + merge).
   v1: 436 s reading, ~10^4 s serial loop.  v2: ParallelMap over subkernels stalled: the 472k keys (12 GB) must be serialised
   through MathLink before any subkernel starts (16 idle subkernels after 25 min).  v3: no data transfer at all; part w keeps
   only the keys with CRC32(key) mod nw = w-1, reads the files itself, sums and splits them; one merge writes the families. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; ch = args[[1]]; sp = args[[2]];
If[Length[args] < 4, Print["usage: sum_large_sets.wls <ch> <spin> <w> <nw> | <ch> <spin> merge <nw>"]; Exit[2]];
mode = If[args[[3]] === "merge", "merge", "part"];
nw = If[mode === "all", 1, ToExpression[args[[4]]]]; w = If[mode === "part", ToExpression[args[[3]]], 1];
out = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "_sm" <> If[StringQ[Environment["FS_TAG"]], Environment["FS_TAG"], ""] <> "/";
If[! DirectoryQ[out], CreateDirectory[out, CreateIntermediateDirectories -> True]];
nrm = If[MemberQ[{"gq", "gg"}, ch], (SUNN^2 - 1) (D - 2), 2 SUNN];
cvars = {SUNN, Nf, cm1, cm2, ca, cb, cc};
If[mode =!= "merge",
  (* XX: the spin constants of x81 are rational in the kinematics (x73b, item 154); substituted after the sum *)
  bq = (Q2 + s - s23 + t)/(Q2 + s); aq = (-(Q2 + t)/2 + bq Q2)/((Q2 + s)/2);
  QE = (Q2^2 + Q2 s - 2 Q2 s23 + Q2 t - s t)/(2 (Q2 + s)); kT2 = (QE^2 - (Q2 + t)^2/4)/Q2;
  alU = Together[(-(Q2 + t)/(2 QE))/kT2]; beU = 1/QE;
  spinR = {};
  (* y48: bucket files of x84c_pfmap; completeness = done + zero markers against the raw diagrams *)
  pfd = odir <> "pf_raw_" <> ch <> "_" <> sp <> "/";
  raw = FileNames["d*.m", odir <> "raw_" <> ch <> "_" <> sp];
  nd = Length[FileNames["d*.done", pfd]]; nz = Length[FileNames["d*.zero", pfd]];
  If[Mod[nw, 16] != 0, Print["FAIL: the number of parts must be a multiple of 16"]; Exit[1]];
  files = FileNames["d*_b" <> ToString[Mod[w - 1, 16]] <> ".wxf", pfd];
  Print[ch, " ", sp, ": ", nd, " mapped + ", nz, " empty of ", Length[raw], " raw diagrams; part ", w, " of ", nw, ", ", Length[files], " bucket files"];
  If[nd + nz != Length[raw] || Length[files] != nd, Print["FAIL: map incomplete"]; Exit[1]];
  mine[k_] := Mod[Hash[ToString[k, InputForm], "CRC32"], nw] == w - 1;
  cutSets = Association[(#[[1]] -> (Function[cstr, ToExpression /@ Characters[cstr]] /@ Drop[#, 3])) & /@
     Select[StringSplit /@ StringSplit[Import[odir <> "logs_x01/family_lists/cut_sets.txt", "Text"], "\n"], Length[#] >= 3 &]];
  If[Length[cutSets] < 100 || ! AllTrue[Flatten[Values[cutSets]], IntegerQ[#] && 1 <= # <= 9 &], Print["FAIL: cut sets not read"]; Exit[1]];
  cutQ[fam_, iv_] := With[{cs = Lookup[cutSets, fam, None]}, cs === None || AnyTrue[cs, Function[cset, AllTrue[cset, iv[[#]] > 0 &]]]];
  nRead = 0; nCut = 0;
  pairs = Reap[Do[With[{d = Import[f, "WXF"]}, If[! ListQ[d], Print["FAIL: unreadable ", f]; Exit[1]]; nRead += Length[d];
      Scan[If[cutQ[#[[1, 1]], #[[1, 3]]], nCut++; If[mine[First[#]], Sow[#]]] &, d]], {f, files}]][[2]];
  Print["entries read ", nRead, ", on integrals with a cut ", nCut, "  [", Round[AbsoluteTime[] - t0], " s]"];
  acc = GroupBy[If[pairs === {}, {}, First[pairs]], First -> Last]; Clear[pairs];
  Print["family integrals (with projection) in this part: ", Length[acc], "  [", Round[AbsoluteTime[] - t0], " s]"];
  (* coefficient -> {colour exponents -> coefficient}; "ERR" if colour sits in a denominator *)
  split[c_] := Catch[Module[{x = Together[nrm c], n, dd, cr},
     n = Numerator[x]; dd = Denominator[x];
     (* move powers of N from the denominator *)
     With[{k = Exponent[dd, SUNN]}, If[k > 0, If[! PolynomialQ[dd/SUNN^k, SUNN] || ! FreeQ[Together[dd/SUNN^k], SUNN], Throw[{"ERR", dd}, "sp"]];
        dd = Together[dd/SUNN^k]; n = n SUNN^-k]];
     If[! FreeQ[dd, SUNN | Nf | cm1 | cm2], Throw[{"ERR", dd}, "sp"]];
     cr = CoefficientRules[Expand[n SUNN^8], cvars];
     (#[[1]] - PadRight[{8}, Length[cvars]]) -> Together[#[[2]]/dd] & /@ cr], "sp"];
  work[{k_, vs_}] := With[{c = Together[Together[Total[vs]] /. spinR]}, If[c === 0, Nothing, {k, split[c]}]];
  done = work /@ KeyValueMap[List, acc]; Clear[acc];
  errs = Select[done, MatchQ[#[[2]], {"ERR", _}] &];
  If[errs =!= {}, Print["colour in a denominator: ", InputForm[errs[[1, 2, 2]]]]; Exit[1]];
  Print["sums and colour split: ", Length[done], " non-zero  [", Round[AbsoluteTime[] - t0], " s]"];
  (* y48b: the part writes one file per family (parts/<family>_p<w>.wxf) and a marker; the merge then works family by family *)
  If[! DirectoryQ[out <> "parts"], Quiet[CreateDirectory[out <> "parts"]]];
  KeyValueMap[Function[{fam, its}, With[{pf = out <> "parts/" <> fam <> "_p" <> ToString[w] <> ".wxf"}, Export[pf <> ".tmp", its, "WXF", PerformanceGoal -> "Size"];
      If[FileExistsQ[pf], DeleteFile[pf]]; RenameFile[pf <> ".tmp", pf]]], GroupBy[done, #[[1, 1]] &]];
  Put[{w, nw, Length[done]}, out <> "parts/done_p" <> ToString[w] <> ".m"];
  Print["part written  [", Round[AbsoluteTime[] - t0], " s]"]; Exit[0]];
mk = Table[out <> "parts/done_p" <> ToString[i] <> ".m", {i, nw}];
If[! AllTrue[mk, FileExistsQ], Print["FAIL: missing parts ", Select[mk, ! FileExistsQ[#] &]]; Exit[1]];
mkv = Get /@ mk; If[Union[mkv[[All, 2]]] =!= {nw}, Print["FAIL: parts of a different run"]; Exit[1]];
pfl = FileNames["*_p*.wxf", out <> "parts"]; fms = Union[StringReplace[FileNameTake[#], RegularExpression["_p[0-9]+\\.wxf$"] -> ""] & /@ pfl];
Print["merge: ", Total[mkv[[All, 3]]], " non-zero family integrals from ", nw, " parts, ", Length[fms], " families  [", Round[AbsoluteTime[] - t0], " s]"];
nAll = 0;
Do[Module[{its, res},
   its = Join @@ (Import[#, "WXF"] & /@ Select[pfl, StringMatchQ[FileNameTake[#], fam ~~ "_p" ~~ DigitCharacter .. ~~ ".wxf"] &]);
   nAll += Length[its];
   res = Association[KeyValueMap[Function[{lab, its2}, lab -> GroupBy[Flatten[Function[it, ({#[[1]], {it[[1, 3]], #[[2]]}} & /@ it[[2]])] /@ its2, 1], First -> Last]],
      GroupBy[its, #[[1, 2]] &]]];
   Put[res, out <> fam <> ".m"];
   Print["  ", fam, ": ", Total[Length /@ Flatten[Values /@ Values[res], 1]], " entries, monomials ", Union @@ (Keys /@ Values[res])]], {fam, fms}];
If[nAll != Total[mkv[[All, 3]]], Print["FAIL: ", nAll, " family integrals read, ", Total[mkv[[All, 3]]], " written by the parts"]; Exit[1]];
Put[<|"norm" -> nrm, "vars" -> cvars|>, out <> "norm.m"];
DeleteFile /@ Join[pfl, mk];
Print["done  [", Round[AbsoluteTime[] - t0], " s]"];
