(* write_result_tables.wls: Writes the tables in results/alpha_s3/. *)
(* write_result_tables.wls (2027-01-01): final results as JSON tables for the public copy.  Every value is a sum of terms
   c N^a (N^2-1)^b Nf^c cm1^d cm2^e LF^f LR^g, written as [a, b, c, d, e, f, g, "c"] -> cl3/tables/<name>.json *)
odir = "/path/to/workdir/detector_test/nnlo/"; out = odir <> "cl3/tables/"; CreateDirectory[out, CreateIntermediateDirectories -> True]; $MaxExtraPrecision = 1000;
vars = {nn, dd, Nf, cm1, cm2, LF, LR}; nbad = 0;
terms[e_] := Module[{x, r, bad}, If[e === 0 || e === 0., Return[{}]];
   x = e /. Power[-1 + SUNN^2, k_] :> dd^k /. {(-1 + SUNN^2) -> dd, (1 - SUNN^2) -> -dd} /. SUNN -> nn; x = Expand[x];
   x = Expand[x nn^40 dd^20]; bad = Complement[DeleteDuplicates[Cases[x, _Symbol, {0, Infinity}]], Join[vars, {Pi}]];
   If[bad =!= {} || ! PolynomialQ[x, vars], nbad++; Print["FAIL: not a polynomial ", bad, " ", Short[x, 2]]; Return[Null]];
   r = CoefficientRules[x, vars]; Table[With[{v = N[t[[2]], 25]}, If[v == 0, Nothing, Join[t[[1]] - {40, 20, 0, 0, 0, 0, 0}, {ToString[CForm[N[v, Max[1, Min[25, Floor[Precision[v]]]]]]]}]]], {t, r}]];
walk[a_Association] := KeyValueMap[(If[StringQ[#1], #1, ToString[InputForm[#1]]] -> walk[#2]) &, a]; walk[e_] := terms[e];
put[name_, head_, a_] := (Export[out <> name <> ".json", Join[head, {"results" -> walk[a]}], "JSON", "Compact" -> True]; Print[name, " ", FileByteCount[out <> name <> ".json"]]);
h[p_, x_] := {"point" -> (ToString[InputForm[#]] & /@ p), "content" -> x, "term" -> {"N", "N^2-1", "Nf", "cm1", "cm2", "LF", "LR", "coefficient"}};
b = Get[odir <> "hats_as3_all_clean.m"]; put["base_point", h[b["point"], "F1, F2 unpolarized"], Association[KeyValueMap[#1 -> Map[Function[q, q["DtimesF"]/(SUNN^3 (-1 + SUNN^2))], #2] &, b["hats"]]]];
Function[{q, p}, put["s23_" <> q <> "_hats", h[p, "F1, F2, all spin blocks, scale dependence"], Get[odir <> "hatmu_61o20_m13o25_" <> q <> ".m"]];
   put["s23_" <> q <> "_structure_functions", h[p, "structure functions, photon exchange"], Get[odir <> "hatsf_61o20_m13o25_" <> q <> ".m"]["photon"]]] @@@ {{"3o10", {61/20, -13/25, 3/10}}, {"317o200", {61/20, -13/25, 317/200}}};
pts = {ToExpression[#1], ToExpression[#2]} & @@@ (StringSplit /@ StringSplit[Import[odir <> "cl3/points_on_the_line.txt", "Text"], "\n"]);
Do[With[{pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {61/20, r[[1]], r[[2]]}, "_"], {"/" -> "o", "-" -> "m"}]},
   put["line_" <> StringSplit[pt, "_"][[3]], h[{61/20, r[[1]], r[[2]]}, "F1, F2 unpolarized"], Join[Get[odir <> "hat518_" <> pt <> ".hz100.m"]["hats"], Get[odir <> "hatqo_" <> pt <> ".hz100.m"]["hats"]]]], {r, pts}];
Print["bad ", nbad, "; files ", Length[FileNames["*.json", out]]];
