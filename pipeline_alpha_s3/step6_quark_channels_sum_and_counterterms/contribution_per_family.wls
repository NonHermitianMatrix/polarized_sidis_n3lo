(* x316_famcontrib (2026-12-17, notes item 244(z)): per family the contribution to the keys that fail the pole check, in counterterm
   units (x206h: Re(omega/i)/(-4 X(eps)), key N^a -> N^(a-1)).  Files picked as in x206g_sum (pick0/pick copied unchanged; tag v240,
   families slF read from _sl).  Keys: no cm, given Nf power; orders eps^-4 .. eps^-1.  At the leading order of each family the value is
   tested for rationality (denominator <= 10^6 within 10^-25).  usage: contribution_per_family.wls [nf = 0] [slF = F21,F37] *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; nfP = If[Length[args] >= 1, ToExpression[args[[1]]], 0];
slF = If[Length[args] >= 2, StringSplit[args[[2]], ","], {"F21", "F37"}]; ovr = {}; tag = "v240"; ye = 1/3;
fams = SortBy[StringReplace[FileNameTake /@ Join[FileNames["F*_sl_disc.m", odir <> "Kfam"], FileNames["P*_sl_disc.m", odir <> "Kfam"]], "_sl_disc.m" -> ""], {StringTake[#, 1], ToExpression[StringDrop[#, 1]]} &];
pick0[F_] := Which[! MemberQ[slF, F] && FileExistsQ[odir <> "Kfam/" <> F <> "_sl_nb.m"],If[FileExistsQ[#], #, None] &[odir <> "Kfam/" <> F <> "_slnb_tr200.m"],
   True, If[FileExistsQ[#], #, None] &[odir <> "Kfam/" <> F <> "_sl_tr200.m"]];
pick[F_] := With[{f = pick0[F]}, Which[f === None, None, MemberQ[ovr, F], f <> ".x200r", tag =!= "" && FileExistsQ[f <> "." <> tag], f <> "." <> tag, True, f]];
Xe = (1 - 2 eps) (1 - 3 eps) (1 - 3 eps/2) Gamma[1 - 2 eps] Gamma[1 - 3 eps]/(Exp[2 EulerGamma eps] Gamma[1 - eps]^3);
yv = Table[N[Coefficient[Normal[Series[1/(-4 Xe), {eps, 0, 12}]], eps, m], 80], {m, 0, 12}];
conv[ser_] := Module[{s = Association[Rule @@@ ser], js, jmin}, js = Sort[Keys[s]]; If[js === {}, Return[<||>]]; jmin = First[js];
   Association[Table[j -> Sum[Re[Lookup[s, j - m, 0]/I] yv[[m + 1]], {m, 0, j - jmin}], {j, jmin, Max[js]}]]];
ratQ[x_] := With[{r = Rationalize[x, 10^-25]}, If[Head[r] === Rational || Head[r] === Integer, If[Denominator[r] <= 10^6, r, "irr"], "irr"]];
tab = <||>;
Do[With[{f = pick[F]}, If[f =!= None, With[{om = Get[f]["res"][ye]["omega"]},
     KeyValueMap[Function[{key, v}, If[ListQ[key] && key[[1]] =!= "qq_UU_v3" && key[[3, 2]] == nfP && key[[3, 3]] == 0 && key[[3, 4]] == 0,
        With[{k2 = {key[[1]], key[[2]], key[[3, 1]] - 1}, cv = conv[v["ser"]]},
         If[Length[cv] > 0 && Max[Abs[Values[KeySelect[cv, # <= -1 &]]]] > 10^-30,
          tab[k2] = Append[Lookup[tab, Key[k2], {}], {F, Table[Lookup[cv, j, 0], {j, -4, -1}], v["exactTo"]}]]]]], om]]]], {F, fams}];
Do[With[{rows = tab[k]}, Print["== ", k, " (N^", k[[3]], ", Nf^", nfP, "): ", Length[rows], " families; totals eps^-4..-1 ", N[Total[rows[[All, 2]]], 12]];
   Do[With[{lo = SelectFirst[Range[4], Abs[r[[2, #]]] > 10^-30 &]},
     Print["   ", r[[1]], " exactTo ", r[[3]], ": ", N[r[[2]], 14], "; leading eps^", lo - 5, " ", ratQ[r[[2, lo]]]]], {r, rows}]], {k, Sort[Keys[tab]]}];
