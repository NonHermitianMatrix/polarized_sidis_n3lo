(* write_amplitude_equations.wls: The same for all other sets. *)
(* write_amplitude_equations (2026-12-24) = write_ratracer_equations_gluon with the cut applied before the work per coefficient, and timings. *)
(* write_ratracer_equations_gluon (2026-12-18, notes item 245) = write_ratracer_equations_quark for the gluon channels: directory kf/<fam><GF_TAG>/ (environment GF_TAG), family sums from the
   directories of the environment variable GF_FS (comma separated, relative to allch_e/).  The production kf/<fam>/ and Kfam/ are not touched. *)
(* write_ratracer_equations_quark (2026-12-06, item 159): m12 for one family of allch_e/families.m: the exported system kf/<fam>/input_kira
   is extended by AMP[i] = Sum c_a FAM[a], one equation per (channel, spin, projection, colour monomial) found in
   allch_e/fs_*/<fam>.m; families ordered FAM < AMP, so the outputs are the coefficients of AMP in the masters of the
   elimination.  Integrals of trivial sectors (Kira: not in nonTrivialSector) are dropped (scaleless).  Q2 = 1, D -> d.
   usage: write_ratracer_equations_quark.wls <fam>  -> kf/<fam>/{extra.eqns, amp_map.m}
   Labels AMP[h,t,u] = decimal digits of i (Ratracer rejects family indices >= 100: "integer out of range"). *)
odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; gtag = Environment["GF_TAG"]; If[! StringQ[gtag] || gtag === "", Print["GF_TAG not set"]; Exit[2]]; k = odir <> "kf/" <> fam <> gtag <> "/";
nts = ToExpression[First[StringSplit[#]]] & /@ Select[StringSplit[Import[k <> "sectormappings/" <> fam <> "/nonTrivialSector", "Text"], "\n"], StringLength[StringTrim[#]] > 0 &];
Print[fam, ": non-trivial sectors ", Length[nts]];
secid[a_] := Total[2^(Flatten[Position[a, _?Positive, {1}]] - 1)];
(* x88h: the cut sets of the family (cut_sets.txt: <fam> dep <n> <set> .., a set = digits of line numbers); an integral without a cut set
   among its positive lines vanishes on the cut and is dropped here, before Together and the string step.  Family without a line: kept whole. *)
cutL = With[{ln = Select[StringSplit[Import[odir <> "logs_x01/family_lists/cut_sets.txt", "Text"], "\n"], StringStartsQ[#, fam <> " "] &]},
   If[ln === {}, None, Function[st, ToExpression /@ Characters[st]] /@ Drop[StringSplit[First[ln]], 3]]];
Print[fam, ": cut sets ", cutL];
cutQ[a_] := cutL === None || AnyTrue[cutL, Function[cs, AllTrue[cs, Function[ln, a[[ln]] > 0]]]];
live[a_] := MemberQ[nts, secid[a]] && cutQ[a];
tGet = 0; tTog = 0; tStr = 0; nAll = 0;
str[a_] := fam <> "[" <> StringRiffle[ToString /@ a, ","] <> "]";
cstr[c_] := StringReplace[ToString[c, InputForm, PageWidth -> Infinity], {" " -> "", "\n" -> ""}];
okQ[c_] := Complement[Union[Cases[c, _Symbol, {0, Infinity}]], {s, t, s23, d}] === {};
block[head_, terms_] := StringRiffle[Prepend[(str[#[[1]]] <> "*(" <> cstr[#[[2]]] <> ")") & /@ terms, head <> "*(-1)"], "\n"];
fsf = Select[(odir <> "allch_e/" <> # <> "/" <> fam <> ".m") & /@ StringSplit[Environment["GF_FS"], ","], FileExistsQ];
amap = {}; eqs = {}; dropped = 0;
Do[Module[{tag = StringReplace[FileNameTake[DirectoryName[f]], "fs_" -> ""], r},
   tGet += First[AbsoluteTiming[r = Get[f];]];
   KeyValueMap[Function[{lab, mons}, KeyValueMap[Function[{mono, lst}, Module[{tm = Select[lst, live[#[[1]]] &]},
        dropped += Length[lst] - Length[tm]; nAll += Length[lst];
        tTog += First[AbsoluteTiming[tm = {#[[1]], Together[#[[2]] /. {Q2 -> 1, D -> d}]} & /@ tm;]];
        tm = DeleteCases[tm, {_, 0}];
        If[! AllTrue[tm[[All, 2]], okQ], Print["unexpected symbol in ", {tag, lab, mono}]; Exit[1]];
        If[tm =!= {}, AppendTo[amap, {tag, lab, mono}]; tStr += First[AbsoluteTiming[AppendTo[eqs, block["AMP[" <> StringRiffle[ToString /@ IntegerDigits[Length[amap], 10, 3], ","] <> "]", tm]];]]]]], mons]], r]], {f, fsf}];
Print["AMP equations ", Length[eqs], " (channel/spin, projection, colour monomial); terms read ", nAll, ", dropped (trivial sector or no cut) ", dropped];
Print["seconds: read ", Round[tGet], ", Together ", Round[tTog], ", strings ", Round[tStr]];
Export[k <> "extra.eqns", StringRiffle[eqs, "\n\n"] <> "\n\n", "Text"];
Put[amap, k <> "amp_map.m"];
Print["written ", k, "extra.eqns, ", Round[FileByteCount[k <> "extra.eqns"]/10.^6, 0.01], " MB"];
