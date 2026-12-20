(* x206h_units (2026-12-17, notes item 244(z)): the family sum (x206* output) in the units of the counterterm and of the leading-colour
   cut sum (items 139, 140, 151).  Item 244(z): Re(Omega/i) carries -4 N X(eps) relative to those units, 2 N from the colour average 1/(2N)
   of item 125 that the full-colour coefficients never applied, -2 X from the step-4 row normalization nrm = Sin[Pi a]/(Sin[2 Pi eps] S0),
   S0 = -Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps] (x166 lines 551, 767, 798, 811):
     X(eps) = (1 - 2 eps)(1 - 3 eps)(1 - 3 eps/2) Gamma[1 - 2 eps] Gamma[1 - 3 eps]/(Exp[2 EulerGamma eps] Gamma[1 - eps]^3).
   Per key {ch, proj, {a, b, c, d}} (monomial N^a Nf^b cm1^c cm2^d): Omega' = Re(Omega/i)/(-4 X(eps)) as a series (exact through the same
   order), written under the key {ch, proj, {a - 1, b, c, d}} as I Omega', so that x231c and x238c (Re(./I) + CT/9) read it unchanged.
   usage: convert_sum_to_counterterm_units.wls in.m out.m   (in Kfam/) *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/Kfam/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
om = Get[odir <> args[[1]]];
nY = 16; Xe = (1 - 2 eps) (1 - 3 eps) (1 - 3 eps/2) Gamma[1 - 2 eps] Gamma[1 - 3 eps]/(Exp[2 EulerGamma eps] Gamma[1 - eps]^3);
yS = Normal[Series[1/(-4 Xe), {eps, 0, nY}]]; yv = Table[N[Coefficient[yS, eps, m], 80], {m, 0, nY}];
Print["1/(-4 X) = ", N[Take[yv, 4], 15], " ...; check X: ", N[Take[CoefficientList[Normal[Series[Xe, {eps, 0, 3}]], eps], 4], 15]];
conv[v_] := Module[{s = Association[Rule @@@ v["ser"]], js, jmin, out},
   js = Sort[Keys[s]]; If[js === {}, Return[v]]; jmin = First[js];
   If[v["exactTo"] - jmin > nY, Print["series longer than the 1/X table"]; Exit[2]];
   out = Table[j -> I Sum[Re[Lookup[s, j - m, 0]/I] yv[[m + 1]], {m, 0, j - jmin}], {j, jmin, v["exactTo"]}];   (* rules, as in the sum files (x238c reads Association[ser]) *)
   <|"exactTo" -> v["exactTo"], "ser" -> out, "fams" -> v["fams"]|>];
res = Association[KeyValueMap[Function[{k, v}, If[ListQ[k] && Length[k] == 3 && ListQ[k[[3]]] && Length[k[[3]]] == 4,
      {k[[1]], k[[2]], {k[[3, 1]] - 1, k[[3, 2]], k[[3, 3]], k[[3, 4]]}} -> conv[v], k -> v]], om]];
Print["keys converted: ", Count[Keys[res], _List], "; other entries kept: ", Select[Keys[res], ! ListQ[#] &]];
Put[res, odir <> args[[2]]];
Print["done"];
