(* sum_flavour_change_helicity.wls: The same with longitudinal polarization. *)
(* sum_flavour_change_helicity (2026-12-27): only the label cc is refused; 32 diagrams have one photon on a closed quark loop (cm1), which cancels between the two
   directions of the loop (Furry); sum_flavour_change_helicity_at_point stops if cm1 or cm2 is left.  sum_flavour_change_helicity = sum_flavour_change (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files
   cm1 = r, cm2 = r^2; two-loop family sums cc = r (ca, cb are the spin constants of the helicity set).  Former header follows. *)
(* sum_flavour_change = sum_transversity for both channels at once (projection label "qp|G" etc.); usage: qo UU part|merge as sum_transversity (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop
   and counterterm files cm1 = r and cm2 = r^2 (these channels have no other flavour sums), in the two-loop family sums ca = r. *)
(* sum_transversity (2026-12-23, notes 245(i)): family sums of a spin block by polynomial bookkeeping only.
   Read off the mapped files pf_raw_<ch>_<spin>/d####.m: every coefficient is  number x (expanded polynomial in SUNN, Nf, cm1, cm2, the
   spin constants ca, cb, cc, D and the invariants) / (SUNN^k x a few label-free factors).  So nothing has to be brought over a common
   denominator: the numerator is split by label monomial (CoefficientRules), numerators with the same label-free denominator are added
   (polynomial addition), and a coefficient is written as the sum over its denominators.  Each file is read once:
     sum_transversity.wls <ch> <spin> part  <w> <nw>        files w, w + nw, ..  -> allch_e/fs_<ch>_<spin>_sm/parts/<family>_<w>.m, done_<w>.m
     sum_transversity.wls <ch> <spin> merge <g> <nw> <ng>   families g, g + ng, .. -> allch_e/fs_<ch>_<spin>_sm/<family>.m (format of x86:
                                                       <|lab -> <|monomial -> {{index, coeff}..}|>|>, monomial = exponents of SUNN, Nf,
                                                       cm1, cm2, ca, cb, cc), merged_<g>.m; group 1 writes norm.m at its end.
   Q2 = 1 from the start (the row setup sets it anyway). *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
{ch, sp, mode} = args[[1 ;; 3]]; w = ToExpression[args[[4]]]; nw = ToExpression[args[[5]]];
out = odir <> "allch_e/fs_" <> ch <> "_" <> sp <> "_sm/"; pdir = out <> "parts/";
Quiet[CreateDirectory[pdir, CreateIntermediateDirectories -> True]];
nrm = If[MemberQ[{"gq", "gg"}, ch], (SUNN^2 - 1) (D - 2), 2 SUNN];
cvars = {SUNN, Nf, cm1, cm2, ca, cb, cc}; off = PadRight[{8}, Length[cvars]];
If[mode === "part",
 files = Join[Sort[FileNames["d*.m", odir <> "pf_raw_qp_HH"]], Sort[FileNames["d*.m", odir <> "pf_raw_qpb_HH"]]]; tags = Get[odir <> "tag2.m"];
 mine = files[[w ;; ;; nw]];
 Print[ch, " ", sp, ": ", Length[files], " mapped diagrams; part ", w, " of ", nw, ": ", Length[mine], " files"];
 split[c_] := Module[{dd = Denominator[c], n = Numerator[c], k, d0, e},
    k = Exponent[dd, SUNN]; d0 = dd /. SUNN -> 1;
    If[! FreeQ[d0, Nf | cm1 | cm2 | ca | cb | cc] || Expand[dd - SUNN^k d0] =!= 0, Print["FAIL: colour or spin constant in a denominator: ", InputForm[dd]]; Exit[1]];
    e = Expand[n nrm SUNN^(8 - k)];
    If[e === 0, Return[{}, Module]];
    If[! PolynomialQ[e, cvars], Print["FAIL: not a polynomial in the labels: ", InputForm[Short[e, 3]]]; Exit[1]];
    ({#1 - off, d0, #2} &) @@@ CoefficientRules[e, cvars]];
 acc = <||>; bad = 0;
 Do[With[{d = Get[f] /. Q2 -> 1, cn = If[StringContainsQ[f, "raw_qpb_HH"], "qpb", "qp"]}, With[{wt = cc^tags[If[cn === "qp", "qq", "qqbar"]][d["Index"]][[3]]}, If[! AssociationQ[d["res"]] || ! FreeQ[d["res"], cc], bad++,
     KeyValueMap[Function[{fam, r}, KeyValueMap[Function[{lab, lst}, Do[Do[With[{key = {fam, cn <> "|" <> lab, x[[1]], pc[[1]], pc[[2]]}},
            acc[key] = Lookup[acc, Key[key], 0] + pc[[3]]], {pc, split[wt x[[2]]]}], {x, lst}]], r]], d["res"]]]]], {f, mine}];
 If[bad > 0, Print["FAIL: ", bad, " diagrams without a family map"]; Exit[1]];
 stamp["terms (family, projection, integral, monomial, denominator): ", Length[acc]];
 acc = DeleteCases[acc, 0];
 byF = GroupBy[Normal[acc], #[[1, 1]] &];
 KeyValueMap[Function[{fam, lst}, Put[(Rest[#[[1]]] -> #[[2]]) & /@ lst, pdir <> fam <> "_" <> ToString[w] <> ".m"]], byF];
 Put[Length[acc], pdir <> "done_" <> ToString[w] <> ".m"];
 stamp["part written: ", Length[byF], " families, ", Length[acc], " non-zero terms"]; Exit[0]];
If[mode =!= "merge", Print["mode part or merge"]; Exit[1]];
ng = ToExpression[args[[6]]];
If[! AllTrue[Range[nw], FileExistsQ[pdir <> "done_" <> ToString[#] <> ".m"] &], Print["FAIL: parts missing"]; Exit[1]];
fams = DeleteCases[Union[StringReplace[FileNameTake[#], RegularExpression["_[0-9]+\\.m$"] -> ""] & /@ FileNames["*.m", pdir]], "done" | "merged"];
mine = fams[[w ;; ;; ng]];
Print[ch, " ", sp, ": ", Length[fams], " families; group ", w, " of ", ng, ": ", mine];
Do[Module[{all, tot, c, res},
   all = Join @@ (Get /@ Select[Table[pdir <> fam <> "_" <> ToString[i] <> ".m", {i, nw}], FileExistsQ]);
   tot = DeleteCases[Merge[all, Total], 0];
   (* coefficient of (projection, integral, monomial): sum over the label-free denominators *)
   c = Merge[KeyValueMap[(Most[#1] -> #2/Last[#1]) &, tot], Total];
   res = Association[KeyValueMap[Function[{lab, rl}, lab -> GroupBy[rl, (#[[1, 3]] &) -> ({#[[1, 2]], #[[2]]} &)]], GroupBy[Normal[c], #[[1, 1]] &]]];
   Put[res, out <> fam <> ".m"];
   stamp["  ", fam, ": ", Length[all], " terms read, ", Length[c], " coefficients, monomials per projection ", Length /@ res, ", denominators ", Length[Union[Keys[tot][[All, 4]]]]]], {fam, mine}];
Put[mine, pdir <> "merged_" <> ToString[w] <> ".m"];
If[w == 1, Put[<|"norm" -> nrm, "vars" -> cvars|>, out <> "norm.m"]];
stamp["done"];
