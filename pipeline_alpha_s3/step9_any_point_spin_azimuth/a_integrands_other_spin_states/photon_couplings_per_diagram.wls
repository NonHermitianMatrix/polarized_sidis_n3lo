(* photon_couplings_per_diagram.wls: Marks for every two-loop diagram which quark lines the two photons couple to. *)
(* photon_couplings_per_diagram = ct_input_fermion_chain_types for the two-loop diagrams: {type, photons on the p line, photons on the k1 line} (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop
   and counterterm files cm1 = r and cm2 = r^2 (these channels have no other flavour sums), in the two-loop family sums ca = r. *)
(* ct_input_fermion_chain_types (2026-12-19, notes 245(h)): fermion-chain type of every one-loop forward diagram of qq and qqbar (as3_step0/e51_amps1(_qqbar).m),
   for the flavour sums of the gluon-channel counterterms.  The two chains end on {pi, po, ki, ko}.  Type "pp": the chain that starts at pi ends
   at po (incoming quark and detected quark on separate lines; the detected flavour can be any d, its charge sits on the other chain);
   type "x": the chain from pi ends at ko (qq) or ki (qqbar) (same line, or identical-flavour exchange; flavour u only).
   nPi = number of photon vertices on the chain through pi (0, 1, 2).
   output nnlo/tag1.m = <|ch -> <|Index -> {type, nPi}|>|>  *)
$HistoryLength = 0;
PrependTo[$Path, "/path/to/MathematicaApplications"]; $FeynCalcStartupMessages = False; Needs["FeynCalc`"];
here = "/path/to/workdir/detector_test/as3_step0/"; odir = "/path/to/workdir/detector_test/nnlo/";
momOf[sp_] := First[Cases[{First[sp]}, Momentum[v_Symbol, ___] :> v, Infinity]];
photonIndex[amp_, ep_] := Cases[amp, Pair[LorentzIndex[mu_, ___], Momentum[ep, ___]] :> mu, Infinity];
tagTerm[tm_] := Module[{chains, pc, kc, ends, ph},
   chains = Cases[tm, d_DOT /; Head[First[d]] === Spinor && Head[Last[d]] === Spinor, Infinity];
   kc = Select[chains, ! MemberQ[{momOf[First[#]], momOf[Last[#]]}, pi] &]; pc = Select[chains, MemberQ[{momOf[First[#]], momOf[Last[#]]}, pi] &];
   If[Length[chains] != 2 || Length[pc] != 1, Return[{"bad", Length[chains], Length[pc]}, Module]];
   pc = First[pc]; ends = Sort[{momOf[First[pc]], momOf[Last[pc]]}];
   ph = Join[photonIndex[tm, Polarization[qi, I]], photonIndex[tm, Polarization[qo, -I]]];
   If[Length[ph] != 2, Return[{"bad photons", ph}, Module]];
   {If[ends === Sort[{pi, po}], "pp", "x"], Count[ph, mu_ /; ! FreeQ[pc, LorentzIndex[mu, ___]]], Count[ph, mu_ /; ! FreeQ[kc, LorentzIndex[mu, ___]]]}];
tagDiag[amp_] := Module[{tms = If[Head[amp] === Plus, List @@ amp, {amp}], tg},
   tg = Union[tagTerm /@ tms]; If[Length[tg] == 1, First[tg], {"mixed", tg}]];
res = <||>;
Do[Module[{all = Get[here <> If[ch === "qq", "e40_amps.m", "e40_amps_" <> ch <> ".m"]], tg},
   tg = Association[(#["Index"] -> tagDiag[#["Amp"]]) & /@ all];
   Print[ch, ": ", Length[tg], " diagrams; counts ", InputForm[Counts[Values[tg]]]];
   If[! AllTrue[Values[tg], MatchQ[#, {"pp" | "x", 0 | 1 | 2, 0 | 1 | 2}] &], Print["FAIL: ", InputForm[Select[tg, ! MatchQ[#, {"pp" | "x", 0 | 1 | 2, 0 | 1 | 2}] &]]]; Exit[1]];
   res[ch] = tg], {ch, {"qq", "qqbar"}}];
Put[res, odir <> "tag2.m"];
(* links to the raw diagrams of type pp: the q -> q' (raw_qp_UU) and q -> qbar' (raw_qpb_UU) amplitudes *)
Do[Module[{src = odir <> "raw_" <> c[[1]] <> "_UU/", dst = odir <> "raw_" <> c[[2]] <> "_UU/", n = 0, miss = 0},
   If[! DirectoryQ[dst], CreateDirectory[dst]];
   KeyValueMap[Function[{i, tg}, If[tg[[1]] === "pp", With[{f = "d" <> IntegerString[i, 10, 4] <> ".m"},
        If[! FileExistsQ[src <> f], miss++, If[! FileExistsQ[dst <> f], Run["ln -s " <> src <> f <> " " <> dst <> f]]; n++]]]], res[c[[1]]]];
   Print[c[[2]], ": ", n, " links, raw files missing ", miss]; If[miss > 0, Print["FAIL: missing raw files"]; Exit[1]]], {c, {{"qq", "qp"}, {"qqbar", "qpb"}}}];
Print["done"];
