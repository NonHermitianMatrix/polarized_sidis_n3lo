(* denominator_factors_part.wls: factors of the denominators, one part *)
(* denominator_factors_part.wls = part k of n of y204_dens.wls (2026-12-31): irreducible factors of the denominators of the published system (list written by prepare_published_system.py dens) and their zeros on the segment. *)
base = "/path/to/workdir/detector_test/nnlo/cl3/pub/"; t0 = AbsoluteTime[]; {k, kn} = ToExpression /@ {Environment["Y204_K"], Environment["Y204_N"]}; ds = ReadList[base <> "dens.txt", String][[k ;; ;; kn]]; Print[Length[ds]];
If[! AllTrue[ds, StringMatchQ[#, RegularExpression["[-+*^()0-9 aw/]+"]] &], Print["FAIL: characters"]; Exit[1]];
P = {8/13, 2/7}; T = {20/81, 323/405}; seg = {a -> 2 (P[[1]] + s (T[[1]] - P[[1]])), w -> 1 - (P[[2]] + s (T[[2]] - P[[2]]))};
fs = {}; 
Do[With[{p = ToExpression[d]}, fs = Union[fs, Select[FactorList[p][[All, 1]], ! NumberQ[#] &]]], {d, ds}];
Print["irreducible factors ", Length[fs], "  [", Round[AbsoluteTime[] - t0], " s]"];
Put[fs, base <> "facs_" <> ToString[k] <> ".m"]; Print["done"];
