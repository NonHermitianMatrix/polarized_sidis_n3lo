(* c02b_n1 (2026-12-20): c02 parts (b), (c) on the actual stored digits (SetPrecision 60; the significance tags hide the sums).
   For gg keys: S(p, {Nf,cm1,cm2}, j) = Sum_a omega_a at N = 1 must vanish (colour); relative to the largest |omega_a|. *)
$HistoryLength = 0; od = "/u/scratch/r/rushil/detector_test/nnlo/";
sp[x_] := SetPrecision[x, 60];
n1tab[o_Association, ks_List] := Module[{acc = <||>, mx = <||>, k2},
   Do[Do[k2 = {k[[2]], Rest[k[[3]]], e[[1]]}; acc[k2] = Lookup[acc, Key[k2], 0] + sp[e[[2]]]; mx[k2] = Max[Lookup[mx, Key[k2], 0], Abs[sp[e[[2]]]]], {e, Select[o[k]["ser"], #[[1]] <= 0 &]}], {k, ks}];
   Table[{k2, N[Abs[acc[k2]], 3], N[Abs[acc[k2]]/Max[mx[k2], 10^-200], 3]}, {k2, Keys[acc]}]];
om = Get[od <> "Kfam/sumg.m"];
Print["(b) sumg.m gg: {p, {Nf,cm1,cm2}, eps order}, |S|, |S|/max:"];
Do[Print["   ", InputForm[r]], {r, n1tab[om, Select[Keys[om], ListQ[#] && #[[1]] === "gg_UU" &]]}];
files = Join[FileNames["*_tr200.m.gch", od <> "Kfam/"], FileNames["*_tr200.m.gch_*", od <> "Kfam/"]];
Print["(c) per file (raw omega), gg entries with |S|/max > 1e-12:"];
Do[Module[{o = Get[f]["res"][1/3]["omega"], ks, r},
    ks = Select[Keys[o], #[[1]] === "gg_UU" &];
    If[ks =!= {}, r = Select[n1tab[o, ks], #[[3]] > 10^-12 &]; If[r =!= {}, Print["   ", FileNameTake[f], ": ", InputForm[r]]]]], {f, files}];
Print["done"];
