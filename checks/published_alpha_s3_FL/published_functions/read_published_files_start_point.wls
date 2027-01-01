(* read_published_files_start_point.wls: the same at the start point of the solution *)
(* read_published_files_start_point.wls = read_published_files.wls at the start point P = (8/13, 2/7) *)
(* read_published_files.wls (2026-12-31): F_L data of arXiv:2612.41861 (Zenodo 25620535, read as data) at x = 20/81, z = 323/405.  Own reader: every block is opened
   under HoldComplete and released only if all its symbols are in the allowed list; the package files are not executed.
   Output cl3/pub/: rows.m (per component: {j, colour monomial, coefficient}), VA.m (V and A terms), summary printed. *)
$HistoryLength = 0; base = "/path/to/workdir/detector_test/nnlo/cl3/"; dat = base <> "zenodo_25620535/x/SIDIS/Data/"; out = base <> "pub/P/"; If[! DirectoryQ[out], CreateDirectory[out]];
x0 = 8/13; z0 = 2/7; t0 = AbsoluteTime[];
txt = Import[dat <> "SIDIS.wl", "Text"];
index = Association[StringCases[txt, "\"" ~~ k : (WordCharacter | "_") .. ~~ "\"->{\"" ~~ f : LetterCharacter .. ~~ "\"," ~~ i : DigitCharacter .. ~~ "," ~~ n : DigitCharacter .. ~~ ",\"" :> (k -> {f, FromDigits[i], FromDigits[n]})]];
Print["index entries ", Length[index]];
allowed = {"HoldComplete", "List", "Association", "Rule", "Plus", "Times", "Power", "Rational", "Complex", "Log", "Pi", "Zeta", "Sqrt", "I", "PolyLog", "Re", "Im", "Conjugate", "GPL", "G", "xp", "zp", "x", "z", "w", "v", "a", "i0", "CF", "CA", "TF", "nf", "NR", "dabc2", "SIDISFrobInt", "EulerGamma", "E", "ByteArray", "NumericArray", "Null", "True", "False"};
readBlock[key_] := readBlock[key] = Module[{f, i, n, s, b, h, sy},
   {f, i, n} = index[key]; s = OpenRead[dat <> f <> ".wxf", BinaryFormat -> True]; SetStreamPosition[s, i]; b = ReadByteArray[s, n]; Close[s];
   h = BinaryDeserialize[b, HoldComplete];
   sy = Union[Cases[h, q_Symbol :> SymbolName[Unevaluated[q]], {1, Infinity}, Heads -> True]];
   If[Complement[sy, allowed] =!= {}, Print["block ", key, ": symbols outside the list: ", Complement[sy, allowed]]; Throw[$Failed, "sym"]];
   ReleaseHold[h]];
comps = {"qqNS", "qqPS", "qq_eSum", "qqbar", "qqp1", "qqp2", "qqp3", "qqbarp1", "qqbarp2", "qqbarp3", "qg", "qgPS", "qg_eSum", "gq", "gqPS", "gq_eSum", "gg", "gg_eSum2"};
expandPoly[{w_, gaps_, v_}, a_, b_] := With[{e = Accumulate[gaps]}, Total[v (a^Quotient[e, w]) (b^Mod[e, w])]];
only = Environment["Y201_COMP"]; If[StringQ[only], comps = StringSplit[only, ","]];
Do[Catch[Module[{dim, cs, fs, ds, ps, es, fac, den, num, r, V, A, js},
   {dim, cs, fs, ds, ps, es} = readBlock[c <> "__FL"]; If[dim =!= 9153, Print["dimension"]; Throw[0, "sym"]];
   fac = expandPoly[#, x0, z0] & /@ fs; den = Function[d, Times @@ (fac[[First[#]]]^Last[#] & /@ d)] /@ ds; num = expandPoly[#, x0, z0] & /@ ps;
   If[MemberQ[den, 0], Print[c, ": a denominator vanishes at the point"]];
   r = Function[t, {t[[1]], t[[2]], num[[t[[3]]]] t[[5]]/(den[[t[[4]]]] t[[6]])}] /@ es;
   r = Function[g, {g[[1, 1]], cs[[g[[1, 2]]]], Total[g[[All, 3]]]}] /@ GatherBy[r, Most]; r = Select[r, #[[3]] =!= 0 &]; js = Union[r[[All, 1]]];
   V = If[KeyExistsQ[index, "V" <> c <> "_FL"], readBlock["V" <> c <> "_FL"], 0]; A = If[KeyExistsQ[index, "A" <> c <> "_FL"], readBlock["A" <> c <> "_FL"], 0];
   Put[<|"comp" -> c, "colours" -> cs, "rows" -> r|>, out <> "rows_" <> c <> ".m"]; Put[<|"V" -> V, "A" -> A|>, out <> "VA_" <> c <> ".m"];
   Print[c, ": terms ", Length[es], ", functions ", Length[js], " (two-variable ", Count[js, _?(# < 9153 &)], ", coupled ", Count[js, _?(# >= 9153 &)], "), colours ", cs, "; V leaves ", LeafCount[V], ", A leaves ", LeafCount[A],
     "; letters/functions in V, A: ", Union[Cases[{V, A}, h_Symbol[___] :> SymbolName[h], Infinity]], "; FrobInt in V, A: ", Take[Union[Cases[{V, A}, _SIDISFrobInt, Infinity]], UpTo[6]], ", GPL words ", Length[Union[Cases[{V, A}, _GPL, Infinity]]], "  [", Round[AbsoluteTime[] - t0], " s]"]], "sym"], {c, comps}];
Print["done"];
