(* x431b_gsum (2026-12-20, notes 245(i)) = x431 with the stored values taken at their written digits (SetPrecision 60): the significance tags of low-tag entries (F15 gg PP, tag 0.9, digits good to 1e-14 by x458) made the 1/X conversion truncate them (N = 1 colour test of gg PP eps^0 off by 2.7).
   x431_gsum (2026-12-19, notes 245(h)): gluon channels, step 6a + units (x206g + x206h in one): Omega_key = sum of every Kfam/*_tr200.m.gch
   (own K row of a family, x246c / x422 / x430) and every Kfam/*_tr200.m.gch_<A> (coefficients of family A placed on identical integrals of
   the target, x421), exact through the lowest exact order of the contributing files.
   Units (x206h, item 244(z)): the gluon family sums carry the channel norm of x86g: 2N for qg, (D-2)(N^2-1) for gq, gg; the step-4 row
   normalization gives -2 X(eps) for every channel.  qg: Omega' = Re(Omega/i)/(-4 X), key N^a -> N^(a-1) (as x206h).  gq, gg:
   Omega' = Re(Omega/i)/(-4 X (1 - eps)), key unchanged, and the physical value is Sum_a N^a Omega'_a/(N^2 - 1) ("den").
   Stored as I Omega' (x206h convention).  usage: x431_gsum.wls [out = sumg.m] *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/Kfam/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; out = If[Length[args] >= 1, args[[1]], "sumg.m"]; ye = 1/3;
files = Join[FileNames["*_tr200.m.gch", odir], FileNames["*_tr200.m.gch_*", odir]];
lab[f_] := StringReplace[FileNameTake[f], {"_tr200.m.gch_" -> "<-", "_tr200.m.gch" -> ""}];
Print["files: ", Length[files], ": ", StringRiffle[lab /@ files, " "]];
tot = <||>;
Do[With[{om = Get[f]["res"][ye]["omega"]},
   KeyValueMap[Function[{key, v}, Module[{old = Lookup[tot, Key[key], <|"exactTo" -> Infinity, "ser" -> <||>, "fams" -> {}|>], s},
      s = old["ser"]; Do[s[o[[1]]] = Lookup[s, o[[1]], 0] + SetPrecision[o[[2]], 60], {o, v["ser"]}];
      tot[key] = <|"exactTo" -> Min[old["exactTo"], v["exactTo"]], "ser" -> s, "fams" -> Append[old["fams"], lab[f]]|>]], om]], {f, files}];
Print["keys: ", Length[tot], "; channels ", Union[Keys[tot][[All, 1]]]];
nY = 16; Xe = (1 - 2 eps) (1 - 3 eps) (1 - 3 eps/2) Gamma[1 - 2 eps] Gamma[1 - 3 eps]/(Exp[2 EulerGamma eps] Gamma[1 - eps]^3);
yq = Table[N[SeriesCoefficient[1/(-4 Xe), {eps, 0, m}], 80], {m, 0, nY}];
yg = Table[N[SeriesCoefficient[1/(-4 Xe (1 - eps)), {eps, 0, m}], 80], {m, 0, nY}];
conv[v_, yv_] := Module[{s = v["ser"], js, jmin},
   js = Sort[Keys[s]]; jmin = First[js]; If[v["exactTo"] - jmin > nY, Print["series longer than the 1/X table"]; Exit[2]];
   <|"exactTo" -> v["exactTo"], "ser" -> Table[j -> I Sum[Re[Lookup[s, j - m, 0]/I] yv[[m + 1]], {m, 0, j - jmin}], {j, jmin, v["exactTo"]}], "fams" -> v["fams"]|>];
res = Association[KeyValueMap[Function[{k, v}, If[k[[1]] === "qg_UU", {k[[1]], k[[2]], {k[[3, 1]] - 1, k[[3, 2]], k[[3, 3]], k[[3, 4]]}} -> conv[v, yq], k -> conv[v, yg]]], tot]];
Do[With[{v = res[key]}, Print[key, ": ", Length[v["fams"]], " files, exact through eps^", v["exactTo"], "; ", N[Select[v["ser"], #[[1]] <= 0 &][[All, 2]], 10]]], {key, Keys[res]}];
Put[Join[res, <|"den" -> <|"qg_UU" -> 1, "gq_UU" -> SUNN^2 - 1, "gg_UU" -> SUNN^2 - 1|>, "files" -> (lab /@ files)|>], odir <> out];
Print["done"];
