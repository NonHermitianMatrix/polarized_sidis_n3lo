(* kite_rows.m (2026-12-08, notes item 193): one kite row per kite family.  The kite master whose trees are c1 (1 - z) on one leg and
   c2 z on the other (orientation a, b with a - b the diagonal; rho symmetric under a <-> b and z -> 1 - z) has
     K_m = kf Gamma(1+2eps) J,  kf = (-1)^Sum[a]/(c1 c2),  J = Int rho/(z (1 - z)) = kiteJ of region_kite_collinear.m (item 176; F42: kf = -4).
   KJ lines of allch_e/trips_g.txt (x149_kitetrees.py). *)
kjFile[fam_, file_] := Association[Cases[StringSplit /@ Import[file, "Lines"], {"KJ", fam, ix_, kf_} :> (ToExpression["{" <> ix <> "}"] -> ToExpression[kf])]];
kiteRhs[lam_, k_, spv_, K_, kf_] := Module[{nrm, lo, Kj, s},
   nrm = Sin[Pi (-1 - 2 eps)]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   lo = With[{t = Series[nrm, {eps, 0, 2}]}, t[[4]]/t[[6]]];
   Kj = K - lo;
   s = Series[nrm kf Gamma[1 + 2 eps] (kiteJ[Kj] + O[eps]^(Kj + 1)), {eps, 0, K}];
   If[s[[5]]/s[[6]] <= K, Print["kiteRhs: J too short for K = ", K]];
   Expand[Normal[s]]];
