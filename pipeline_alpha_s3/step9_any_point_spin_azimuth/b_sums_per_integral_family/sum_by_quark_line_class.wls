(* sum_by_quark_line_class.wls: The same for the flavour classes of quark-quark scattering (needed for Z and W). *)
(* z_cls2 (2026-12-28) = z_cls with the sum of a key of z_famsum2.wls (cut first, colour split before the gcd).  Former header follows. *)
(* z_cls (2026-12-28) = sum_azimuthal for the classes of quark-quark diagrams (tag2.m): ch = qp, qpb (q -> q', qbar') | qqS, qbS (p and k1 on one trace, both photons on the same side
   of k1), read from the maps pf_raw_qq_<spin>, pf_raw_qqbar_<spin>.  usage as sum_azimuthal.  Former header follows. *)
(* sum_azimuthal (2026-12-24) = sum_linear_gluon_helicity with the sum of a key done by denominators.
   Read off the bucket files (profile, env Y83_PROFILE): a value is one fraction per diagram, (expanded numerator)/(product of a few
   kinematic factors), and the many diagrams of one key share few distinct denominators.  So
     (1) the numerators of equal denominators are added as polynomials (no gcd),
     (2) the few remaining fractions are put on the common denominator built from the factor lists of the distinct denominators
         (FactorList once per distinct denominator, memo over the whole part),
     (3) one Together at the end cancels what cancels.
   y48b did Together[Total[vs]] on all fractions of the key at once.  The colour split and the output are unchanged.
   env Y83_PROFILE = n: statistics of the part, then the n keys with the most terms and n evenly spaced keys by both methods with
   the times and the difference at a random point; nothing is written. *)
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
If[Length[args] < 4, Print["usage: sum_by_quark_line_class.wls <ch> <spin> <w> <nw> | <ch> <spin> merge <nw>"]; Exit[2]];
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
  {src, cty} = Switch[ch, "qp", {"qq", "pp"}, "qpb", {"qqbar", "pp"}, "qqS", {"qq", "x"}, "qbS", {"qqbar", "x"}, _, Print["FAIL: class"]; Exit[1]];
  tg2 = Get[odir <> "tag2.m"][src]; pfd = odir <> "pf_raw_" <> src <> "_" <> sp <> "/";
  (* weight of a diagram: pp with both photons on the open lines: 1, cm1, cm2 for 0, 1, 2 photons on the k1 line (cm1 = r, cm2 = r^2; one photon on a closed loop: zero by Furry's theorem, left out);
     one trace: both photons on the same chain *)
  wt2[x_] := Which[cty === "pp" && x[[1]] === "pp" && x[[2]] + x[[3]] == 2, {1, cm1, cm2}[[x[[3]] + 1]], cty === "x" && x[[1]] === "x" && MemberQ[{{2, 0}, {0, 2}}, Rest[x]], 1, True, 0];
  sel = Select[wt2 /@ tg2, # =!= 0 &]; nm4[i_] := "d" <> IntegerString[i, 10, 4];
  If[Mod[nw, 16] != 0, Print["FAIL: the number of parts must be a multiple of 16"]; Exit[1]];
  miss = Select[Keys[sel], ! FileExistsQ[pfd <> nm4[#] <> ".done"] && ! FileExistsQ[pfd <> nm4[#] <> ".zero"] &];
  If[miss =!= {}, Print["FAIL: map incomplete, ", Length[miss], " diagrams missing"]; Exit[1]];
  files = Select[{pfd <> nm4[#] <> "_b" <> ToString[Mod[w - 1, 16]] <> ".wxf", sel[#]} & /@ Keys[sel], FileExistsQ[First[#]] &];
  Print[ch, " ", sp, ": ", Length[sel], " diagrams of the class in ", src, "; part ", w, " of ", nw, ", ", Length[files], " bucket files"];
  If[Length[files] != Count[Keys[sel], _?(FileExistsQ[pfd <> nm4[#] <> ".done"] &)], Print["FAIL: bucket files missing"]; Exit[1]];
  wmul[1, c_] := c; wmul[g_, c_] := Expand[g Numerator[c]]/Denominator[c];   (* keep the form expanded numerator / denominator *)
  cutsOf[fam_] := cutsOf[fam] = With[{ln = Select[StringSplit[Import[odir <> "logs_x01/family_lists/cut_sets.txt", "Text"], "\n"], StringStartsQ[#, fam <> " "] &]},
     If[ln === {}, None, Function[st, ToExpression /@ Characters[st]] /@ Drop[StringSplit[First[ln]], 3]]];
  cutQ[{fam_, _, a_}] := cutsOf[fam] === None || AnyTrue[cutsOf[fam], Function[cs, AllTrue[cs, Function[ln, a[[ln]] > 0]]]];
  mine[k_] := Mod[Hash[ToString[k, InputForm], "CRC32"], nw] == w - 1;
  pairs = Reap[Do[With[{d = Import[f[[1]], "WXF"], wf = f[[2]]}, If[! ListQ[d], Print["FAIL: unreadable ", f]; Exit[1]]; Scan[If[cutQ[First[#]] && mine[First[#]], Sow[First[#] -> wmul[wf, Last[#]]]] &, d]], {f, files}]][[2]];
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
  facOf[den_] := facOf[den] = With[{fl = FactorList[den]}, {Times @@ (Select[fl, NumericQ[#[[1]]] &] /. {x_, e_} :> x^e), Select[fl, ! NumericQ[#[[1]]] &]}];
  slow = {};
  work[{k_, vs_}] := Module[{g = GroupBy[vs, Denominator -> Numerator, Total], dens, fl, fac, emax, num, kN, dk, cr},
     g = DeleteCases[g, 0]; If[Length[g] == 0, Return[Nothing]];
     dens = Keys[g]; fl = facOf /@ dens; fac = Union[Flatten[fl[[All, 2, All, 1]]]];
     emax = Association[Table[f -> Max[Cases[Flatten[fl[[All, 2]], 1], {f, e_} :> e]], {f, fac}]];
     num = Total[Table[Expand[g[dens[[i]]]/fl[[i, 1]] Times @@ Table[f^(emax[f] - Total[Cases[fl[[i, 2]], {f, e_} :> e]]), {f, fac}]], {i, Length[dens]}]];
     kN = Lookup[emax, SUNN, 0]; dk = Times @@ KeyValueMap[#1^#2 &, KeyDrop[emax, SUNN]];
     If[! FreeQ[dk, Alternatives @@ cvars], Return[{k, {"ERR", dk}}]];
     cr = CoefficientRules[Expand[nrm num], cvars];
     cr = DeleteCases[(#[[1]] - PadRight[{kN}, Length[cvars]]) -> TimeConstrained[Together[#[[2]]/dk], 300, AppendTo[slow, {k, #[[1]], ByteCount[#[[2]]]}]; #[[2]]/dk] & /@ cr, _ -> 0];
     If[cr === {}, Nothing, {k, cr}]];
  If[StringQ[Environment["Y83_PROFILE"]] && Environment["Y83_PROFILE"] =!= "", Module[{np = ToExpression[Environment["Y83_PROFILE"]], kv = KeyValueMap[List, acc], ord, pick, alld, rpt, tO = 0, tN = 0, bad = 0, lens},
     lens = Length /@ kv[[All, 2]];
     Print["terms per key: total ", Total[lens], ", min ", Min[lens], ", median ", Median[lens], ", max ", Max[lens]];
     Print["a value: ", InputForm[Short[kv[[1, 2, 1]], 6]]];
     Print["its denominator: ", InputForm[Denominator[kv[[1, 2, 1]]]], "; numerator head ", Head[Numerator[kv[[1, 2, 1]]]], ", terms ", Length[Numerator[kv[[1, 2, 1]]]]];
     alld = Tally[Flatten[Map[Denominator, kv[[All, 2]], {2}]]];
     Print["distinct denominators in the part: ", Length[alld], "  [", Round[AbsoluteTime[] - t0], " s]"];
     Print["the ten most frequent: ", InputForm[Take[SortBy[alld, -#[[2]] &], UpTo[10]]]];
     Print["factors of all denominators with the highest power: ", InputForm[Normal[Merge[Flatten[(Rule @@@ facOf[#][[2]]) & /@ alld[[All, 1]]], Max]]]];
     Print["distinct denominators per key: median ", Median[Length[Union[Denominator /@ #]] & /@ kv[[All, 2]]], ", max ", Max[Length[Union[Denominator /@ #]] & /@ kv[[All, 2]]]];
     Print["numerator sizes (terms): median ", Median[Flatten[Map[Length[Numerator[#]] &, kv[[All, 2]], {2}]]], ", max ", Max[Flatten[Map[Length[Numerator[#]] &, kv[[All, 2]], {2}]]]];
     ord = Ordering[lens, All, Greater]; pick = Union[Take[ord, UpTo[np]], ord[[Round[Range[1, Length[ord], Max[1, Length[ord]/np]]]]]];
     rpt = {Q2 -> 7, s -> 23/3, t -> -5/7, s23 -> 3/11, SUNN -> 3, Nf -> 5, cm1 -> 1/3, cm2 -> 2/7, D -> 4 - 2/11, ca -> 2/3, cb -> 3/5, cc -> 5/7};
     Do[Module[{vs = kv[[ii, 2]], a, b2, ta, tb},
        {tb, b2} = AbsoluteTiming[sumKey[vs]]; {ta, a} = AbsoluteTiming[Together[Total[vs]]];
        tO += ta; tN += tb; If[! TrueQ[((a - b2) /. rpt) == 0], bad++];
        If[ta > 20 || tb > 20, Print["  key ", kv[[ii, 1]], ": terms ", Length[vs], ", denominators ", Length[Union[Denominator /@ vs]], ", old ", Round[ta, 0.1], " s, new ", Round[tb, 0.1], " s"]]], {ii, pick}];
     Print["profile on ", Length[pick], " of ", Length[kv], " keys (", Total[lens[[pick]]], " of ", Total[lens], " terms): old ", Round[tO], " s, new ", Round[tN], " s; keys that differ at the random point: ", bad, "  [", Round[AbsoluteTime[] - t0], " s]"];
     Exit[0]]];
  acc = KeySelect[acc, cutQ]; Print["with a cut: ", Length[acc], "; colour variables in the keys: ", ! FreeQ[Keys[acc], SUNN]];
  If[Environment["Z_CMP"] === "1", (* comparison with y83 on 12 keys *)
   old[vs_] := split[Together[Total[vs]]]; Do[Module[{kk = Keys[acc][[ii]], a, b}, a = work[{kk, acc[kk]}]; b = old[acc[kk]];
      Print["  key ", kk, ": ", If[a === Nothing, b, Union[Together[Last /@ Normal[Merge[{Association[a[[2]]], Association[-# & /@ Association[b]]}, Total]]]]]]], {ii, Round[Range[1, Length[acc], Length[acc]/12]]}]; Exit[0]];
  np = 0; done = Function[kv, np++; If[Mod[np, 500] == 0, Print["  ", np, " keys  [", Round[AbsoluteTime[] - t0], " s]"]]; work[kv]] /@ KeyValueMap[List, acc]; Clear[acc];
  Print["coefficients kept uncancelled: ", slow];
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
