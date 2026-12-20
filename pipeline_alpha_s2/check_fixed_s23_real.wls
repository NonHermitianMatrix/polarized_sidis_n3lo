(* n04_ordcheck (2026-12-04): fixed-s23 real ("Ordinary") from the monomial decomposition and the angular library,
   Ordinary = prefE Sum_m c_m(D = 4 - 2 eps) <M_m>, pole and finite part, against S12 at rational points.
   Usage: WolframKernel -script check_fixed_s23_real.wls <channel> <sector> *)
$HistoryLength = 0;
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"]; $FeynCalcStartupMessages = False; Get["FeynCalc`"];
Get["/u/scratch/r/rushil/detector_test/nlo2/library_angular_integrals.wl"];
{ch, sec} = Take[$CommandLine, -2];
base = "/u/scratch/r/rushil/sidis_full/polarized_SIDIS/" <> ch <> "/";
dec = "/u/scratch/r/rushil/detector_test/nlo2/dec/" <> ch <> "_" <> sec <> "/";
s05 = Get[base <> "s05_result/s05_result.wl"]; trs = s05["TransverseSubstitution"]; Clear[s05];
s12 = Get[base <> "s12_result/s12_result.wl"];
comps = Select[s12["Components"], #["Sector"] === sec && #["Kind"] === "ExtendedResponse" &]; Clear[s12];
monos = Get[dec <> "monomials.m"]; reds = AssociationMap[monoRed, monos];
jmin = Min[Cases[Values[reds], ms[_, p_, _, _] :> -p, Infinity], 0]; buildIBP[jmin];
Print["monomials ", Length[monos], "; basis: vn ", Length[Union[Cases[Values[reds], _vn, Infinity]]], ", ms ", Length[Union[Cases[Values[reds], _ms, Infinity]]], "; jmin ", jmin];
tm = Map[# /. {vn[a_, p_, b_, q_] :> vnOrd[a, p, b, q], ms[u_, p_, c_, k_] :> msOrd[u, p, c, k]} &, reds];
pts = {{Q -> 13/11, s -> 3, t -> -17/7, s23 -> 2/5, SUNN -> 3, chargeRatio -> 3/7}, {Q -> 4/5, s -> 5/2, t -> -3/4, s23 -> 1/3, SUNN -> 3, chargeRatio -> 3/7}};
cl[x_] := {Coefficient[x, eps, -1], Coefficient[x, eps, 0]};
res = {};
Do[Module[{file, rules, row = {}},
   file = dec <> "e_" <> StringRiffle[ToString /@ c["Index"], "_"] <> ".m";
   If[FileExistsQ[file],
    rules = Get[file];
    Do[Module[{lamv = Sqrt[(s + t)^2 + 4 Q^2 s23] /. pt, tot, mine, ref},
      tot = (prefE /. pt) Total[KeyValueMap[(#2 /. trs /. pt /. D -> 4 - 2 eps) (tm[#1] /. Lam -> lamv /. pt) &, rules]];
      mine = N[cl[Expand[Normal[Series[tot, {eps, 0, 0}]]]], 30];
      ref = N[cl[Expand[Normal[Series[c["Ordinary"] /. pt, {eps, 0, 0}]]]], 30];
      AppendTo[row, If[Max[Abs[ref]] == 0, Max[Abs[mine]], Max[Abs[mine - ref]]/Max[Abs[ref]]]]], {pt, pts}];
    AppendTo[res, {c["Index"], row}]; Print[c["Index"], "  relative deviations ", N[row, 3]],
    Print[c["Index"], "  no decomposition file (zero integrand); S12 Ordinary is zero: ", c["Ordinary"] === 0]]], {c, comps}];
Print["SECTOR ", sec, ": entries compared ", Length[res], "; max relative deviation ", N[Max[res[[All, 2]]], 3]];
