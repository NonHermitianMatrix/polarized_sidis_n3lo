(* n06_endcheck (2026-12-04): endpoint coefficients (hard s23^(-1-eps), soft s23^(-1-2 eps)) -> Delta, L0, L1 from the exact
   formulas of library_endpoint_s23_to_0.wl, against S12 "Branches" at rational (s, t, Q) points on both branches.
   Usage: WolframKernel -script check_endpoint_coefficients.wls <channel> <sector> *)
$HistoryLength = 0;
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"]; $FeynCalcStartupMessages = False; Get["FeynCalc`"];
Get["/u/scratch/r/rushil/detector_test/nlo2/library_angular_integrals.wl"]; Get["/u/scratch/r/rushil/detector_test/nlo2/library_endpoint_s23_to_0.wl"];
{ch, sec} = Take[$CommandLine, -2];
base = "/u/scratch/r/rushil/sidis_full/polarized_SIDIS/" <> ch <> "/";
dec = "/u/scratch/r/rushil/detector_test/nlo2/dec/" <> ch <> "_" <> sec <> "/";
s05 = Get[base <> "s05_result/s05_result.wl"]; trs = s05["TransverseSubstitution"]; Clear[s05];
s12 = Get[base <> "s12_result/s12_result.wl"];
comps = Select[s12["Components"], #["Sector"] === sec && #["Kind"] === "ExtendedResponse" &]; Clear[s12];
monos = Get[dec <> "monomials.m"]; reds = AssociationMap[monoRed, monos];
(* {kinematic point, branch sign, omega} *)
pts = {{{Q -> 13/11, s -> 3, t -> -17/7, SUNN -> 3, chargeRatio -> 3/7}, 1, 4/7}, {{Q -> 3/2, s -> 2, t -> -13/5, SUNN -> 3, chargeRatio -> 3/7}, -1, 3/5}};
Bv = 1/2;
lau[x_, lo_] := Table[Coefficient[x, eps, n], {n, lo, 0}];
(* single series in s23 whose coefficients are Laurent polynomials in eps (nested SeriesData in two variables reorder on multiplication) *)
epsT[x_, n_] := If[Head[x] === SeriesData, SeriesData[x[[1]], x[[2]], (Normal[Series[#, {eps, 0, n}]] &) /@ x[[3]], x[[4]], x[[5]], x[[6]]], Normal[Series[x, {eps, 0, n}]]];
sc1[x_] := If[Head[x] === SeriesData, If[x[[5]]/x[[6]] <= -1, Print["series depth insufficient"]; Abort[]]; SeriesCoefficient[x, -1], 0];
basis = Union[Cases[Values[reds], _vn | _ms, Infinity]];
res = {};
Do[Module[{pt = pp[[1]], sg = pp[[2]], om = pp[[3]], hb, sb, HM, SM, t0 = AbsoluteTime[]},
   hb = AssociationMap[epsT[Series[# /. {vn[a_, p_, b_, q_] :> hardVN[a, p, b, q], ms[u_, p_, c_, k_] :> hardMs[u, p, c, k, pt]} /. pt, {s23, 0, ordH}], 1] &, basis];
   sb = AssociationMap[epsT[Series[# /. {vn[a_, p_, b_, q_] :> softVN[a, p, b, q], _ms -> 0} /. pt, {s23, 0, 2}], 1] &, basis];
   HM = Map[Function[r, Total[(Series[Coefficient[r, #] /. pt, {s23, 0, ordH}] hb[#]) & /@ Select[basis, ! FreeQ[r, #] &]]], reds];
   SM = Map[Function[r, Total[(Series[Coefficient[r, #] /. pt, {s23, 0, ordH}] sb[#]) & /@ Select[basis, ! FreeQ[r, #] &]]], reds];
   Print["point ", pt, ": basis series in ", Round[AbsoluteTime[] - t0], " s"];
   Do[Module[{file, rules, cs, Vh, Vs, mine, ref, dev},
      file = dec <> "e_" <> StringRiffle[ToString /@ c["Index"], "_"] <> ".m";
      If[FileExistsQ[file],
       rules = Get[file];
       cs = Map[Series[Normal[Series[# /. trs /. pt /. D -> 4 - 2 eps, {eps, 0, 2}]], {s23, 0, 2}] &, rules];
       Vh = Normal[Series[pE sc1[Total[KeyValueMap[#2 HM[#1] &, cs]]] /. I01h -> (I01hExp /. pt), {eps, 0, 1}]];
       Vs = Normal[Series[pE sc1[Total[KeyValueMap[#2 SM[#1] &, cs]]], {eps, 0, 1}]];
       mine = {lau[Expand[Normal[Series[-Vh Bv^-eps/eps - Vs Bv^(-2 eps)/(2 eps), {eps, 0, 0}]]], -2],
         lau[Expand[Normal[Series[Vh Bv^-eps + Vs Bv^(-2 eps), {eps, 0, 0}]]], -1],
         lau[Expand[Normal[Series[-eps (Vh Bv^-eps + 2 Vs Bv^(-2 eps)), {eps, 0, 0}]]], 0]};
       ref = {lau[Expand[c["Branches"][sg]["Delta"] /. pt /. {omega -> om, B -> Bv}], -2], lau[Expand[c["Branches"][sg]["L0"] /. pt /. {omega -> om, B -> Bv}], -1],
         lau[Expand[c["Branches"][sg]["L1"] /. pt /. {omega -> om, B -> Bv}], 0]};
       mine = N[mine, 30]; ref = N[ref, 30];
       dev = MapThread[If[Max[Abs[#2]] == 0, Max[Abs[#1]], Max[Abs[#1 - #2]]/Max[Abs[#2]]] &, {mine, ref}];
       AppendTo[res, dev]; Print[c["Index"], " branch ", sg, "  deviations {Delta, L0, L1} ", N[dev, 3], "  Delta ref ", N[ref[[1]], 8], " mine ", N[mine[[1]], 8]]]], {c, comps}]], {pp, pts}];
Print["SECTOR ", sec, ": comparisons ", Length[res], "; max relative deviation ", N[Max[res], 3]];
