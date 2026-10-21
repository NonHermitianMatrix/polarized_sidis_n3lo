(* s04_conventions: reference spin/photon bases carried to D dimensions in the Larin scheme. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>;
gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
root = "/u/home/r/rushil/polarized_sidis_n3lo";
refFile = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/reference/ref_sparse/polarized_SIDIS/common/s02_result/s02_result.wl";
$FeynCalcStartupMessages = False; Needs["FeynCalc`"];
ref = Get[refFile];
gate["reference_basis_loaded", AssociationQ[ref] && ref["SpinLabels"] === {"U", "X", "Y", "H"} &&
  Length[ref["PhotonBasis"]] === 9 && Length[ref["QuarkSpinNumerators"]] === 4];
$LeviCivitaSign = ref["LeviCivitaSign"];
toD[x_] := ChangeDimension[x, D];
quarkD = toD /@ ref["QuarkSpinNumerators"];
antiquarkD = toD /@ ref["AntiquarkSpinNumerators"];
(* two test strings: odd and even number of extra gamma matrices, so every insertion has a nonzero trace *)
probe[g_] := {DiracTrace[g . GAD[mu] . GSD[kk] . GAD[nu], DiracTraceEvaluate -> True],
   DiracTrace[g . GAD[mu] . GAD[nu], DiracTraceEvaluate -> True]} // Contract // Expand;
at4[x_] := Expand[ChangeDimension[x /. D -> 4, 4]];
nonzeroQ[x_] := !MatchQ[Simplify[x], {0, 0}];
FCSetDiracGammaScheme["BMHV"];
bmhv = at4[probe[#]] & /@ Join[quarkD, antiquarkD];
FCSetDiracGammaScheme["Larin"];
gate["larin_active", FCGetDiracGammaScheme[] === "Larin"];
larin = at4[probe[#]] & /@ Join[quarkD, antiquarkD];
labels = Join["quark_" <> # & /@ ref["SpinLabels"], "antiquark_" <> # & /@ ref["SpinLabels"]];
MapThread[gate["larin_eq_bmhv_D4_" <> #1, Simplify[#2 - #3] === {0, 0} && nonzeroQ[#2]] &,
  {labels, larin, bmhv}];
pr["TOOL nonzero_probes=", Count[larin, _?nonzeroQ], "/8 feyncalc=", $FeynCalcVersion];
result = <|"Schema" -> "polarized-sidis-n3lo-conventions-v1", "Gamma5Scheme" -> "Larin",
  "SpinLabels" -> ref["SpinLabels"], "SpinResponseIndexOrder" -> ref["SpinResponseIndexOrder"],
  "IncomingDensityNormalization" -> ref["IncomingDensityNormalization"],
  "QuarkSpinNumeratorsD" -> quarkD, "AntiquarkSpinNumeratorsD" -> antiquarkD,
  "LeptonSpinNumeratorsD" -> <|"U" -> quarkD[[1]], "H" -> quarkD[[4]]|>,
  "GluonStokesTensorsCanonical" -> ref["GluonStokesTensorsCanonical"],
  "PhotonStokesTensorsCanonical" -> ref["GluonStokesTensorsCanonical"],
  "GluonLabels" -> ref["GluonLabels"], "PhotonLabels" -> ref["PhotonLabels"],
  "PhotonBasis" -> ref["PhotonBasis"], "PhotonDual" -> ref["PhotonDual"], "PhotonMetric" -> ref["PhotonMetric"],
  "LeviCivitaSign" -> $LeviCivitaSign, "FeynCalcVersion" -> $FeynCalcVersion, "WolframVersion" -> $Version,
  "ReferenceBasisSHA256" -> IntegerString[FileHash[refFile, "SHA256"], 16, 64], "Gates" -> gates|>;
Quiet@CreateDirectory[FileNameJoin[{root, "common", "s04_result"}], CreateIntermediateDirectories -> True];
Put[result, FileNameJoin[{root, "common", "s04_result", "s04_result.wl"}]];
Export[FileNameJoin[{root, "common", "s04_result", "checks.json"}], <|"gates" -> gates|>, "RawJSON"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]];
