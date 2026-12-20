(* c02e (2026-12-20): rebuild the gg keys of sumg.m with the code of x431 (sum + 1/X conversion) from the current files; compare per key with
   the stored sumg.m (eps^-1, eps^0) and give the N = 1 residual of both. *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/Kfam/"; ye = 1/3;
files = Join[FileNames["*_tr200.m.gch", odir], FileNames["*_tr200.m.gch_*", odir]];
tot = <||>;
Do[With[{om = Get[f]["res"][ye]["omega"]},
   KeyValueMap[Function[{key, v}, If[key[[1]] === "gg_UU", Module[{old = Lookup[tot, Key[key], <|"exactTo" -> Infinity, "ser" -> <||>|>], s},
      s = old["ser"]; Do[s[o[[1]]] = Lookup[s, o[[1]], 0] + o[[2]], {o, v["ser"]}];
      tot[key] = <|"exactTo" -> Min[old["exactTo"], v["exactTo"]], "ser" -> s|>]]], om]], {f, files}];
nY = 16; Xe = (1 - 2 eps) (1 - 3 eps) (1 - 3 eps/2) Gamma[1 - 2 eps] Gamma[1 - 3 eps]/(Exp[2 EulerGamma eps] Gamma[1 - eps]^3);
yg = Table[N[SeriesCoefficient[1/(-4 Xe (1 - eps)), {eps, 0, m}], 80], {m, 0, nY}];
conv[v_, yv_] := Module[{s = v["ser"], js, jmin}, js = Sort[Keys[s]]; jmin = First[js];
   <|"exactTo" -> v["exactTo"], "ser" -> Table[j -> I Sum[Re[Lookup[s, j - m, 0]/I] yv[[m + 1]], {m, 0, j - jmin}], {j, jmin, v["exactTo"]}]|>];
re = Association[KeyValueMap[#1 -> conv[#2, yg] &, tot]];
st = Get[odir <> "sumg.m"];
sp[x_] := SetPrecision[x, 60];
Print["gg keys: rebuilt ", Length[re], ", stored ", Length[Select[Keys[st], ListQ[#] && #[[1]] === "gg_UU" &]]];
Do[With[{a = Association[re[k]["ser"]], b = Association[Lookup[st, Key[k], <|"ser" -> {}|>]["ser"]]},
    Do[With[{d = Abs[sp[Lookup[a, j, 0]] - sp[Lookup[b, j, 0]]]}, If[d > 10^-12 Max[1, Abs[sp[Lookup[a, j, 0]]]],
       Print["   ", InputForm[k], " eps^", j, ": rebuilt ", N[sp[Lookup[a, j, 0]], 15], " stored ", N[sp[Lookup[b, j, 0]], 15], "; exactTo ", re[k]["exactTo"], " / ", Lookup[st, Key[k], <||>]["exactTo"]]]], {j, {-1, 0}}]], {k, Keys[re]}];
Do[Print["N=1 residual eps^0, ", p, ": rebuilt ", N[Abs[Total[sp[Lookup[Association[re[#]["ser"]], 0, 0]] & /@ Select[Keys[re], #[[2]] === p && Rest[#[[3]]] === {0, 0, 0} &]]], 4],
    "  stored ", N[Abs[Total[sp[Lookup[Association[st[#]["ser"]], 0, 0]] & /@ Select[Keys[re], #[[2]] === p && Rest[#[[3]]] === {0, 0, 0} &]]], 4]], {p, {"G", "PP"}}];
Print["done"];
