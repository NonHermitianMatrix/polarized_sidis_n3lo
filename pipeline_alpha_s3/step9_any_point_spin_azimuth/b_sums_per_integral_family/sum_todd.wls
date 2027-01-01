(* sum_todd.wls: Integrand of each family, T-odd terms. *)
(* sum_todd (2026-12-23, notes: T-odd blocks, second part) = sum_linear_gluon_helicity with the sign weights of the T-odd blocks (see the comment at
   "y50: T-odd weights"); input set <spin> (HS, HA, HM), output allch_e/fs_<ch>_<TODD_OUT>_sm. *)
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
If[Length[args] < 4, Print["usage: TODD_OUT=<name> sum_todd.wls <ch> <spin> <w> <nw> | <ch> <spin> merge <nw>"]; Exit[2]];
mode = If[args[[3]] === "merge", "merge", "part"];
nw = If[mode === "all", 1, ToExpression[args[[4]]]]; w = If[mode === "part", ToExpression[args[[3]]], 1];
(* y50: environment TODD_OUT = name of the weighted set (TS for gg HS, TA for gg HA, TM for gq/qg HM): the output directory carries
   that name, the input is the set <spin> *)
spo = Environment["TODD_OUT"]; If[! StringQ[spo] || spo === "", Print["TODD_OUT not set"]; Exit[2]];
out = odir <> "allch_e/fs_" <> ch <> "_" <> spo <> "_sm/";
If[! DirectoryQ[out], CreateDirectory[out, CreateIntermediateDirectories -> True]];
nrm = If[MemberQ[{"gq", "gg"}, ch], (SUNN^2 - 1) (D - 2), 2 SUNN];
cvars = {SUNN, Nf, cm1, cm2, ca, cb, cc};
If[mode =!= "merge",
  (* XX: the spin constants of x81 are rational in the kinematics (x73b, item 154); substituted after the sum *)
  bq = (Q2 + s - s23 + t)/(Q2 + s); aq = (-(Q2 + t)/2 + bq Q2)/((Q2 + s)/2);
  QE = (Q2^2 + Q2 s - 2 Q2 s23 + Q2 t - s t)/(2 (Q2 + s)); kT2 = (QE^2 - (Q2 + t)^2/4)/Q2;
  alU = Together[(-(Q2 + t)/(2 QE))/kT2]; beU = 1/QE;
  spinR = {};
  (* y50: T-odd weights.  Diagrams with one 2-cut of type L or R: bucket files of x84c_pfmap, every entry times sigma (+1 L, -1 R) if the
     first family pair is complete in the index vector, times -sigma if the second is, dropped otherwise.  Diagrams with two 2-cuts
     (LR, AL, AR): the files of x84d_pfmap in pf_raw_<ch>_<spin>_dc (already weighted).  All other diagrams do not contribute. *)
  pfd = odir <> "pf_raw_" <> ch <> "_" <> sp <> "/"; pfc = odir <> "pf_raw_" <> ch <> "_" <> sp <> "_dc/";
  If[Mod[nw, 16] != 0, Print["FAIL: the number of parts must be a multiple of 16"]; Exit[1]];
  cutL = Association[(With[{p = StringSplit[#, ":"]}, ToExpression[p[[1]]] -> StringCases[If[Length[p] > 1, p[[2]], ""], l : ("L" | "R" | "A") ~~ "{" :> l]]) & /@
     Select[StringSplit[Import[odir <> "orient/cuts_" <> ch <> ".txt", "Text"], "\n"], StringLength[#] > 0 &]];
  one = Select[cutL, MatchQ[#, {"L"} | {"R"}] &]; two = Select[cutL, MemberQ[{{"L", "R"}, {"A", "L"}, {"A", "R"}}, Sort[#]] &];
  dn[n_] := "d" <> IntegerString[n, 10, 4];
  miss = Join[Select[Keys[one], ! FileExistsQ[pfd <> dn[#] <> ".done"] && ! FileExistsQ[pfd <> dn[#] <> ".zero"] &],
    Select[Keys[two], ! FileExistsQ[pfc <> dn[#] <> ".done"] && ! FileExistsQ[pfc <> dn[#] <> ".zero"] &]];
  Print[ch, " ", sp, " -> ", spo, ": diagrams with one cut ", Length[one], ", with two ", Length[two], "; part ", w, " of ", nw];
  If[miss =!= {}, Print["FAIL: map incomplete for ", Length[miss], " diagrams, e.g. ", Take[miss, UpTo[5]]]; Exit[1]];
  fams = Get[odir <> "allch_e/families.m"]; cXp = {1, 1, -1};
  famPairs[name_] := famPairs[name] = With[{fl = fams[name]}, Select[Subsets[Range[9], {2}], fl[[#[[1]], 1]] == fl[[#[[2]], 1]] && MemberQ[{cXp, -cXp}, fl[[#[[2]], 2]] - fl[[#[[1]], 2]]] &]];
  wgt[name_, iv_] := With[{fp = famPairs[name]}, Which[fp === {}, 0, iv[[fp[[1, 1]]]] > 0 && iv[[fp[[1, 2]]]] > 0, 1,
      Length[fp] > 1 && iv[[fp[[2, 1]]]] > 0 && iv[[fp[[2, 2]]]] > 0, -1, True, 0]];
  mine[k_] := Mod[Hash[ToString[k, InputForm], "CRC32"], nw] == w - 1;
  bk = "_b" <> ToString[Mod[w - 1, 16]] <> ".wxf";
  pairs = Reap[
     Do[If[FileExistsQ[pfd <> dn[n] <> ".done"], With[{d = Import[pfd <> dn[n] <> bk, "WXF"], sg = If[one[n] === {"L"}, 1, -1]},
         If[! ListQ[d], Print["FAIL: unreadable ", dn[n], bk]; Exit[1]];
         Scan[If[mine[First[#]], With[{x = wgt[#[[1, 1]], #[[1, 3]]]}, If[x != 0, Sow[#[[1]] -> sg x #[[2]]]]]] &, d]]], {n, Keys[one]}];
     Do[If[FileExistsQ[pfc <> dn[n] <> ".done"], With[{d = Import[pfc <> dn[n] <> bk, "WXF"]},
         If[! ListQ[d], Print["FAIL: unreadable ", dn[n], bk, " (two cuts)"]; Exit[1]]; Scan[If[mine[First[#]], Sow[#]] &, d]]], {n, Keys[two]}]][[2]];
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
