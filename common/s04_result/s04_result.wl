<|"Schema" -> "polarized-sidis-n3lo-conventions-v1", 
 "Gamma5Scheme" -> "Larin", "SpinLabels" -> {"U", "X", "Y", "H"}, 
 "SpinResponseIndexOrder" -> {"outgoing", "incoming"}, 
 "IncomingDensityNormalization" -> 2, "QuarkSpinNumeratorsD" -> 
  {DiracGamma[Momentum[spinMomentum, D], D], 
   DiracGamma[5] . DiracGamma[Momentum[spinX, D], D] . 
    DiracGamma[Momentum[spinMomentum, D], D], 
   DiracGamma[5] . DiracGamma[Momentum[spinY, D], D] . 
    DiracGamma[Momentum[spinMomentum, D], D], 
   DiracGamma[5] . DiracGamma[Momentum[spinMomentum, D], D]}, 
 "AntiquarkSpinNumeratorsD" -> {DiracGamma[Momentum[spinMomentum, D], D], 
   DiracGamma[5] . DiracGamma[Momentum[spinX, D], D] . 
    DiracGamma[Momentum[spinMomentum, D], D], 
   DiracGamma[5] . DiracGamma[Momentum[spinY, D], D] . 
    DiracGamma[Momentum[spinMomentum, D], D], 
   -DiracGamma[5] . DiracGamma[Momentum[spinMomentum, D], D]}, 
 "LeptonSpinNumeratorsD" -> 
  <|"U" -> DiracGamma[Momentum[spinMomentum, D], D], 
   "H" -> DiracGamma[5] . DiracGamma[Momentum[spinMomentum, D], D]|>, 
 "GluonStokesTensorsCanonical" -> {{{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, 
    {0, 0, 0, 0}}, {{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, -1, 0}, {0, 0, 0, 0}}, 
   {{0, 0, 0, 0}, {0, 0, 1, 0}, {0, 1, 0, 0}, {0, 0, 0, 0}}, 
   {{0, 0, 0, 0}, {0, 0, -I, 0}, {0, I, 0, 0}, {0, 0, 0, 0}}}, 
 "PhotonStokesTensorsCanonical" -> 
  {{{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 0}}, 
   {{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, -1, 0}, {0, 0, 0, 0}}, 
   {{0, 0, 0, 0}, {0, 0, 1, 0}, {0, 1, 0, 0}, {0, 0, 0, 0}}, 
   {{0, 0, 0, 0}, {0, 0, -I, 0}, {0, I, 0, 0}, {0, 0, 0, 0}}}, 
 "GluonLabels" -> <|"X" -> "linear Stokes 1", "Y" -> "linear Stokes 2", 
   "H" -> "helicity"|>, "PhotonLabels" -> {"LL", "XX", "YY", "ReLX", "ReLY", 
   "ReXY", "ImLX", "ImLY", "ImXY"}, "PhotonBasis" -> 
  {{{1, 0, 0}, {0, 0, 0}, {0, 0, 0}}, {{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}, 
   {{0, 0, 0}, {0, 0, 0}, {0, 0, 1}}, {{0, 1, 0}, {1, 0, 0}, {0, 0, 0}}, 
   {{0, 0, 1}, {0, 0, 0}, {1, 0, 0}}, {{0, 0, 0}, {0, 0, 1}, {0, 1, 0}}, 
   {{0, -I, 0}, {I, 0, 0}, {0, 0, 0}}, {{0, 0, -I}, {0, 0, 0}, {I, 0, 0}}, 
   {{0, 0, 0}, {0, 0, -I}, {0, I, 0}}}, 
 "PhotonDual" -> {{{1, 0, 0}, {0, 0, 0}, {0, 0, 0}}, 
   {{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}, {{0, 0, 0}, {0, 0, 0}, {0, 0, 1}}, 
   {{0, 1/2, 0}, {1/2, 0, 0}, {0, 0, 0}}, {{0, 0, 1/2}, {0, 0, 0}, 
    {1/2, 0, 0}}, {{0, 0, 0}, {0, 0, 1/2}, {0, 1/2, 0}}, 
   {{0, -1/2*I, 0}, {I/2, 0, 0}, {0, 0, 0}}, {{0, 0, -1/2*I}, {0, 0, 0}, 
    {I/2, 0, 0}}, {{0, 0, 0}, {0, 0, -1/2*I}, {0, I/2, 0}}}, 
 "PhotonMetric" -> {{1, 0, 0}, {0, -1, 0}, {0, 0, -1}}, 
 "LeviCivitaSign" -> -1, "FeynCalcVersion" -> "10.2.1", 
 "WolframVersion" -> "13.1.0 for Linux x86 (64-bit) (June 16, 2022)", 
 "ReferenceBasisSHA256" -> 
  "135ff5607643e3d4ab0d6475ab17cd25c8d1973c0fa536c47c402d5b22d000bd", 
 "Gates" -> <|"reference_basis_loaded" -> True, "larin_active" -> True, 
   "larin_eq_bmhv_D4_quark_U" -> True, "larin_eq_bmhv_D4_quark_X" -> True, 
   "larin_eq_bmhv_D4_quark_Y" -> True, "larin_eq_bmhv_D4_quark_H" -> True, 
   "larin_eq_bmhv_D4_antiquark_U" -> True, "larin_eq_bmhv_D4_antiquark_X" -> 
    True, "larin_eq_bmhv_D4_antiquark_Y" -> True, 
   "larin_eq_bmhv_D4_antiquark_H" -> True|>|>
