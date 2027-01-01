(* sum_gauge_parameter_over_families.wls: sum of the gauge-parameter terms over all families *)
(* x399_xisum (2026-12-19, notes item 244(aw)): sum of the gauge-parameter term over families.  Rows of logs_x01/family_lists/wi_tr_v2.txt
   (fam|suf|transport|..); family omega Kfam/<fam><suf>_tr200.m.xi (check_gauge_parameter_transport.sh om).  Per key {qqbar_UU_XI, proj, monomial}: the sum of
   Re(omega/i) per order (exact through the smallest exactTo), and for the odd sector (raw N^-2, N^0, N^2, nf^0, no cm) every family entry
   at the orders <= -1.  Families without an .xi file are listed with the reason. *)
odir = "/path/to/workdir/detector_test/nnlo/";
rows = StringSplit[#, "|", All] & /@ Select[StringSplit[Import[odir <> "logs_x01/family_lists/wi_tr_v2.txt", "Text"], "\n"], StringLength[#] > 0 &];
tot = <||>; per = <||>; done = {}; notDone = {};
Do[Module[{F = r[[1]], f, om},
   f = odir <> "Kfam/" <> F <> r[[2]] <> "_tr200.m.xi";
   If[! FileExistsQ[f],
    AppendTo[notDone, {F, Which[! FileExistsQ[odir <> "Kfam_g/" <> F <> "_xi_sl.m"], If[FileExistsQ[odir <> "kf/" <> F <> "_xi/targets"], "reduction not finished", "no integrals"],
       True, "omega stage not done"]}],
    om = With[{x = Get[f]}, x["res"][First[Keys[x["res"]]]]["omega"]]; AppendTo[done, F];
    KeyValueMap[Function[{key, v}, If[ListQ[key] && key[[1]] === "qqbar_UU_XI",
       Module[{old = Lookup[tot, Key[key], <|"exactTo" -> Infinity, "ser" -> <||>|>], s},
        s = old["ser"]; Do[s[o[[1]]] = Lookup[s, o[[1]], 0] + o[[2]], {o, v["ser"]}];
        tot[key] = <|"exactTo" -> Min[old["exactTo"], v["exactTo"]], "ser" -> s|>;
        If[MemberQ[{-2, 0, 2}, key[[3, 1]]] && key[[3, 2 ;; 4]] === {0, 0, 0},
         per[key] = Append[Lookup[per, Key[key], {}], {F, Select[{#[[1]], N[Re[#[[2]]/I], 10]} & /@ v["ser"], #[[1]] <= -1 && #[[2]] != 0 &]}]]]]], om]]], {r, rows}];
Print["== summed ", Length[done], " of ", Length[rows], " families; not summed: ", InputForm[notDone]];
Print["== sum per key: {order, Re(Omega/i)} for orders <= 0"];
Do[With[{v = tot[key]}, Print[InputForm[key], " exactTo ", v["exactTo"], ": ",
    InputForm[Select[{#, N[Re[v["ser"][#]/I], 12]} & /@ Sort[Keys[v["ser"]]], #[[1]] <= 0 &]]]], {key, SortBy[Keys[tot], {#[[2]], #[[3]]} &]}];
Print["== odd sector, family entries at orders <= -1"];
Do[Print[InputForm[key]]; Do[If[e[[2]] =!= {}, Print["   ", e[[1]], ": ", InputForm[e[[2]]]]], {e, per[key]}], {key, SortBy[Keys[per], {#[[2]], #[[3]]} &]}];
Put[<|"tot" -> tot, "per" -> per, "done" -> done, "notDone" -> notDone|>, odir <> "Kfam_g/xi_sum.m"];
Print["x399 done"];
