(* region_eikonal_inner_pole.m (2026-12-08; notes item 189): eikonal S1g recipes (lambda = -3) whose collinear fraction z sees a denominator tree with
   power 1 that vanishes inside (0,1):  E(z) = e0 + e1 z - i0 = e1 (z - z0) - i0, z0 = -e0/e1.  The words are evaluated on the gplNumC contour
   (above the real axis), i.e. with the pole at z0 - i0: correct for e1 < 0.  For e1 > 0 the pole is at z0 + i0:
   I = I(contour above) + 2 pi i Res_(z = z0) [z^(ea - eps) (1-z)^(eb - eps) R(z)], added as a constant term (Int_0^1 1 = 1).
   Load after region_eikonal_soft_v2.m. *)
DownValues[eikTermC] = DownValues[eikTerm] /. eikTerm -> eikTermC; Clear[eikTerm];
eikIn[t_] := t[[1]] (t[[1]] + t[[2]]) < 0;
eikTerm[rec_] := If[rec["type"] =!= "S1g" || ! AnyTrue[rec["col"][[3]], #[[3]] > 0 && eikIn[#] &], eikTermC[rec],
   Module[{az = rec["col"][[1]], ao = rec["col"][[2]], hard = Times @@ (#[[1]]^-#[[2]] & /@ rec["hard"]), ea, eb, R = 1, pre = 1, dirs, AJ, cf, dl = {}},
    If[AnyTrue[rec["col"][[3]], #[[3]] > 0 && #[[3]] != 1 && eikIn[#] &], AppendTo[eikWhy, "S1g: interior tree with power > 1"]; Return[None, Module]];
    dirs = eikDirs[rec["eik"]];
    If[Length[dirs] != 2, AppendTo[eikWhy, "S1g: " <> ToString[Length[dirs]] <> " eikonal directions"]; Return[None, Module]];
    AJ = Jform[rec["a0"], dirs, rec["v3"], rec["b"]];
    ea = 1 - az; eb = 1 - ao;
    Do[With[{r = specLin[t[[1]], t[[2]], -t[[3]]]}, ea += r[[1]]; eb += r[[2]]; R *= r[[3]]; pre *= r[[4]];
       If[t[[3]] == 1 && eikIn[t] && t[[2]] > 0, AppendTo[dl, -t[[1]]/t[[2]]]]], {t, rec["col"][[3]]}];
    R = Together[R]; cf = rec["sign"] hard Gamma[az + ao - d2]/(Gamma[az] Gamma[ao]) pre AJ[[2]];
    {-AJ[[1]], Join[{{cf, {ea, -1, eb, -1, R, {}}}},
       Table[{cf 2 Pi I z0^(ea - eps) (1 - z0)^(eb - eps) Residue[R, {x, z0}], {0, 0, 0, 0, 1, {}}}, {z0, dl}]], "multi"}]];
eikSpec[recs_List, lam_, k_] := Module[{ts = eikTerm /@ recs},
   If[MemberQ[ts, None], Return[None, Module]];
   If[! AllTrue[ts, Simplify[#[[1]] - (lam eps + k)] === 0 &],
    AppendTo[eikWhy, "aexp " <> ToString[InputForm[ts[[All, 1]]]] <> " != lam eps + k"]; Return[None, Module]];
   <|"cls" -> ToString[lam], "aexp" -> lam eps + k, "terms" -> Flatten[Table[If[Length[t] == 3 && t[[3]] === "multi", t[[2]], {t[[2]]}], {t, ts}], 1]|>];
