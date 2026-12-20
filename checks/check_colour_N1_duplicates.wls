(* c02d (2026-12-20): x431 adds ser entries with equal order (s[j] = s[j] + v); c02c took the last.  Per file and gg key: duplicated orders;
   and the N = 1 residual at eps^0 computed the x431 way (sum of duplicates), {Nf,cm1,cm2} = {0,0,0}, G and PP. *)
$HistoryLength = 0; od = "/u/scratch/r/rushil/detector_test/nnlo/";
sp[x_] := SetPrecision[x, 60];
files = Join[FileNames["*_tr200.m.gch", od <> "Kfam/"], FileNames["*_tr200.m.gch_*", od <> "Kfam/"]];
tot = <|"G" -> 0, "PP" -> 0|>;
Do[Module[{o = Get[f]["res"][1/3]["omega"], dups, r},
    dups = Select[Keys[o], ! DuplicateFreeQ[o[#]["ser"][[All, 1]]] &];
    If[dups =!= {}, Print["   ", FileNameTake[f], ": keys with duplicated orders ", Length[dups], ", e.g. ", InputForm[First[dups]], " orders ", InputForm[o[First[dups]]["ser"][[All, 1]]]]];
    r = Table[Module[{ks = Select[Keys[o], #[[1]] === "gg_UU" && #[[2]] === p && Rest[#[[3]]] === {0, 0, 0} &], v},
       v = Total[Flatten[Table[Cases[o[k]["ser"], {0, x_} :> sp[x]], {k, ks}]]]; tot[p] += v; {p, N[Abs[v], 3]}], {p, {"G", "PP"}}];
    If[Max[r[[All, 2]]] > 10^-10, Print["   ", FileNameTake[f], ": x431-way N=1 residual at eps^0 ", InputForm[r]]]], {f, files}];
Print["total over files (x431 way, raw eps^0): ", N[tot, 4]];
Print["done"];
