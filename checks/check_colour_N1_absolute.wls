(* c02c (2026-12-20): absolute N = 1 residual per file at eps^0 (and eps^-1), gg keys, {Nf,cm1,cm2} = {0,0,0}, G and PP, real digits.
   |S_f| is a lower bound of the numerical noise of the family's keys (errors common to all colour keys, e.g. a wrong master, cancel in S_f). *)
$HistoryLength = 0; od = "/u/scratch/r/rushil/detector_test/nnlo/";
sp[x_] := SetPrecision[x, 60];
files = Join[FileNames["*_tr200.m.gch", od <> "Kfam/"], FileNames["*_tr200.m.gch_*", od <> "Kfam/"]];
rows = {};
Do[Module[{o = Get[f]["res"][1/3]["omega"], r},
    r = Table[Module[{ks = Select[Keys[o], #[[1]] === "gg_UU" && #[[2]] === p && Rest[#[[3]]] === {0, 0, 0} &], v},
       v = Table[Lookup[Association[Rule @@@ o[k]["ser"]], j, 0], {k, ks}, {j, {-1, 0}}];
       If[ks === {}, Nothing, {p, N[Abs[Total[sp[v[[All, 2]]]]], 3], N[Max[Abs[sp[v[[All, 2]]]]], 3], N[Abs[Total[sp[v[[All, 1]]]]], 3], Length[ks],
          N[Min[Precision /@ v[[All, 2]]], 3]}]], {p, {"G", "PP"}}];
    If[r =!= {}, AppendTo[rows, {FileNameTake[f], r}]]], {f, files}];
Print["per file: {p, |S(eps^0)|, max|omega_a(eps^0)|, |S(eps^-1)|, keys, min precision tag eps^0}; sorted by |S(eps^0)| of PP:"];
Do[Print["   ", r[[1]], ": ", InputForm[r[[2]]]], {r, Take[Reverse[SortBy[rows, Max[Cases[#[[2]], {"PP", s_, ___} :> s]] &]], UpTo[25]]}];
Print["sum over files of S(eps^0): G ", N[Total[Flatten[Cases[rows[[All, 2]], {"G", s_, ___} :> s, Infinity]]], 3]];
Print["done"];
