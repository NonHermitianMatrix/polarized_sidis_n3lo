(* sum_ward_identity_over_families.wls: sum of the Ward-identity terms over all families *)
(* x251d_wisum (2026-12-18) = sum_ward_identity_over_families with a message handler: on the first message the stack goes to stderr (unbuffered; stdout of a
   -script run is buffered and was lost when wiytot 5509810 was killed after Part::partw messages) and the run stops; progress per family on stderr. *)
(* sum_ward_identity_over_families (2026-12-18, notes item 246) = x251b_wisum with the file tag _wiy (reduction at s23 = 1/3, x253_wiy.sh) instead of _wip.
   x251b_wisum (2026-12-18, notes item 246) = x251_wisum for the reductions with the production IBP system (x252_wip.sh): files
   Kfam_g/<fam>_wip_sl.m, Kfam_g/<fam>_wipK_sl.m, marker kf/<fam>_wip/none.txt for a family without integrals of the channel.
   x251_wisum (2026-12-18, notes item 246): Ward-identity sum.  Per family of the list <list> (lines fam|suf|transport file|g264|digits)
   the result of transport_gluon_channels with tag wi, Kfam/<fam><suf>_tr200.m.wi; keys {"qqbar_WI", lab, monomial}.
   (1) certificate: for lab = G, PP the family value against the stored value of the key {"qqbar_UU", lab, monomial} in the
       transport file the class matrices were read from (same masters, same constants): largest difference per family;
   (2) QP: sum over families per key, Re(Omega/i) and Im(Omega/i) per order up to eps^0, numbers printed in InputForm (accuracy tags
       kept: 0``-n is unknown, not zero); exact zeros are the Chop of x200 at 10^-(digits - 15);
   (3) per family the QP keys with monomial {p, 0, 0, 0}, p = -2, 0, 2;
   (4) families not summed, and the families with a cut and no stored transport that have QP coefficients on masters with a cut.
   usage: x251_wisum.wls <list> <cut table> <all cut families file> <out in Kfam_g> *)
Internal`AddHandler["Message", Function[m, If[Last[m], WriteString["stderr", "MSG ", ToString[m, InputForm] ~ StringTake ~ UpTo[600], "\nSTACK ", ToString[Stack[_], InputForm] ~ StringTake ~ UpTo[4000], "\n"]; Exit[3]]]];
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; ye = 1/3;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
rows = StringSplit[#, "|", All] & /@ Select[StringSplit[Import[odir <> args[[1]], "Text"], "\n"], StringLength[#] > 0 &];
cutT = Association[(First[#] -> If[Length[#] > 3, (ToExpression /@ Characters[#]) & /@ Drop[#, 3], {}]) & /@ Select[StringSplit /@ StringSplit[Import[odir <> args[[2]], "Text"], "\n"], Length[#] >= 1 &]];
cutFams = Select[StringSplit[Import[odir <> args[[3]], "Text"], "\n"], StringLength[#] > 0 &];
show[x_] := ToString[InputForm[N[x, 20]]];
tot = <||>; done = {}; notDone = {}; cert = {}; per = <||>;
Do[Module[{F = r[[1]], suf = r[[2]], tf = r[[3]], f, om, st}, WriteString["stderr", "fam ", F, " mem ", Round[MemoryInUse[]/10.^9, 0.1], " GB\n"];
   f = odir <> "Kfam/" <> F <> suf <> "_tr200.m.wi";
   If[! FileExistsQ[f],
    AppendTo[notDone, {F, Which[FileExistsQ[odir <> "kf/" <> F <> "_wiy/none.txt"], "no integrals of this channel",
        ! FileExistsQ[odir <> "Kfam_g/" <> F <> "_wiy_sl.m"], "reduction not finished",
        FileExistsQ[odir <> "Kfam_g/" <> F <> "_wiyK_sl.m"] && Length[Get[odir <> "Kfam_g/" <> F <> "_wiyK_sl.m"]["newK"]] > 0, "coefficients on masters with a cut outside the production list",
        True, "omega stage not finished"]}],
    om = Get[f]["res"][ye]["omega"]; st = Get[odir <> "Kfam/" <> tf]["res"][ye]["omega"]; AppendTo[done, F];
    Module[{w = 0, n = 0, nabs = 0},
     KeyValueMap[Function[{key, v}, If[ListQ[key] && key[[1]] === "qqbar_WI" && MemberQ[{"G", "PP"}, key[[2]]],
         With[{pk = {"qqbar_UU", key[[2]], key[[3]]}}, If[! KeyExistsQ[st, pk], nabs++,
           With[{s1 = Association[Rule @@@ v["ser"]], s2 = Association[Rule @@@ st[pk]["ser"]]}, n++;
            Do[w = Max[w, Abs[N[Lookup[s1, j, 0] - Lookup[s2, j, 0], 20]]/Max[1, Abs[N[Lookup[s2, j, 0], 20]]]], {j, Select[Union[Keys[s1], Keys[s2]], # <= Min[v["exactTo"], st[pk]["exactTo"]] &]}]]]]]], om];
     AppendTo[cert, {F, n, nabs, w}]];
    KeyValueMap[Function[{key, v}, If[ListQ[key] && key[[1]] === "qqbar_WI" && key[[2]] === "QP",
        Module[{old = Lookup[tot, Key[key], <|"exactTo" -> Infinity, "ser" -> <||>, "fams" -> {}|>], s},
         s = old["ser"]; Do[s[o[[1]]] = Lookup[s, o[[1]], 0] + o[[2]], {o, v["ser"]}];
         tot[key] = <|"exactTo" -> Min[old["exactTo"], v["exactTo"]], "ser" -> s, "fams" -> Append[old["fams"], F]|>;
         If[MemberQ[{{-2, 0, 0, 0}, {0, 0, 0, 0}, {2, 0, 0, 0}}, key[[3]]], per[key] = Append[Lookup[per, Key[key], {}], {F, v["exactTo"], v["ser"]}]]]]], om]]], {r, rows}];
Print["== families of the list: ", Length[rows], "; summed: ", Length[done], " ", done];
Print["== not summed: ", InputForm[notDone]];
Print["== (1) certificate G, PP (family value against the stored q qbar value of the same transport file):"];
Print["   families compared ", Count[cert, c_ /; c[[2]] > 0], "; keys compared ", Total[cert[[All, 2]]], "; keys without a stored counterpart ", Total[cert[[All, 3]]],
  "; largest |difference|/max(1, |stored|) over all families ", show[Max[Append[cert[[All, 4]], 0]]]];
Do[If[! TrueQ[c[[4]] < 10^-20] || c[[3]] > 0, Print["   ", c[[1]], ": keys ", c[[2]], ", without counterpart ", c[[3]], ", largest difference ", show[c[[4]]]]], {c, cert}];
Print["== (2) QP sum per key: {order, Re(Omega/i), Im(Omega/i)}"];
Do[With[{v = tot[key]}, Print[InputForm[key], ": ", Length[v["fams"]], " families, exact through eps^", v["exactTo"]];
   Do[Print["     eps^", o, If[o > v["exactTo"], " (beyond the exact order)", ""], ": Re ", show[Re[v["ser"][o]/I]], "   Im ", show[Im[v["ser"][o]/I]]], {o, Select[Sort[Keys[v["ser"]]], # <= 0 &]}];
   Print["     families: ", v["fams"]]], {key, SortBy[Keys[tot], {#[[3, 2]], #[[3, 3]], #[[3, 4]], #[[3, 1]]} &]}];
Print["== (3) per family, keys {qqbar_WI, QP, {p, 0, 0, 0}}, p = -2, 0, 2: {order, Re(omega/i), Im(omega/i)}"];
Do[Print[InputForm[key], ":"]; Do[Print["   ", r[[1]], " exactTo ", r[[2]], ": ", StringRiffle[("{" <> ToString[#[[1]]] <> ", " <> ToString[InputForm[N[Re[#[[2]]/I], 10]]] <> ", " <> ToString[InputForm[N[Im[#[[2]]/I], 10]]] <> "}") & /@ Select[r[[3]], #[[1]] <= 0 && #[[2]] =!= 0 &], " "]], {r, per[key]}],
  {key, SortBy[Keys[per], #[[3, 1]] &]}];
Print["== (4) families with an s23 cut and no stored transport:"];
Do[With[{f = odir <> "Kfam_g/" <> F <> "_wiy_sl.m"}, WriteString["stderr", "cutfam ", F, "\n"]; If[! MemberQ[rows[[All, 1]], F],
    If[! FileExistsQ[f], Print["   ", F, ": ", If[FileExistsQ[odir <> "kf/" <> F <> "_wiy/none.txt"], "no integrals of this channel", "not reduced"]],
     Module[{g = Get[f], cm, nq},
      cm = Flatten[Position[g["Masters"], m_ /; With[{p = Flatten[Position[List @@ m, _?Positive, {1}, Heads -> False]]}, AnyTrue[Lookup[cutT, F, {}], SubsetQ[p, #] &]], {1}, Heads -> False]];
      nq = Count[Keys[g["K"]], key_ /; key[[2]] === "QP" && AnyTrue[g["K"][key][[cm]], # =!= 0 &]];
      Print["   ", F, ": masters ", Length[g["Masters"]], ", of these with a cut ", Length[cm], "; QP keys with a coefficient on a master with a cut: ", nq,
       If[nq > 0, "  NOT DONE (no discontinuity system)", "  (no contribution)"]]]]]], {F, cutFams}];
Put[<|"tot" -> tot, "per" -> per, "done" -> done, "notDone" -> notDone, "cert" -> cert|>, odir <> "Kfam_g/" <> args[[4]]];
Print["done"];
