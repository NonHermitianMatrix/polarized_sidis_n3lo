(* denominator_factors_join.wls: factors of the denominators, all parts *)
(* denominator_factors_join.wls = join of the parts of y204_dens.wls (2026-12-31): irreducible factors of the denominators of the published system (list written by prepare_published_system.py dens) and their zeros on the segment. *)
base = "/path/to/workdir/detector_test/nnlo/cl3/pub/"; t0 = AbsoluteTime[]; P = {8/13, 2/7}; T = {20/81, 323/405}; seg = {a -> 2 (P[[1]] + s (T[[1]] - P[[1]])), w -> 1 - (P[[2]] + s (T[[2]] - P[[2]]))};
fs = Union @@ (Get /@ FileNames["facs_*.m", base]); Print["irreducible factors ", Length[fs], "  [", Round[AbsoluteTime[] - t0], " s]"];
u = Union[Flatten[Map[Function[p, Select[FactorList[p /. seg][[All, 1]], ! NumberQ[#] &]], fs]]];
r = Flatten[Map[Function[p, s /. NSolve[p == 0, s, WorkingPrecision -> 40]], u]];
Export[base <> "roots.txt", StringRiffle[StringRiffle[ToString[CForm[N[#, 25]]] & /@ {Re[#], Im[#]}, " "] & /@ r, "\n"], "Text"];
Print["zeros ", Length[r], "; real in [0, 1]: ", InputForm[Sort[N[Select[r, Abs[Im[#]] < 10^-20 && 0 <= Re[#] <= 1 &], 8]]]];
Print["with small imaginary part: ", InputForm[N[Select[r, 0 < Abs[Im[#]] < 1/20 && -1/20 < Re[#] < 21/20 &], 6]]];
