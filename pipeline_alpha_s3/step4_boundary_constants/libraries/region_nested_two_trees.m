(* region_nested_two_trees.m (2026-12-08; notes item 189): class -2 nested regions with two (or more) denominator trees.  As the one-tree case with
   c_i != c_j (nestSpec -> multiSpec): Dirichlet integral over [dz]_3 with the nesting form (z_i + z_j)^-1 and every tree (c.z)^-n as a further
   linear form; multiSpec/multiFoldSeries (gpl3c) handle any number of forms (zeros at different vertices by pfZeros).  Load after region_integrals_general.m. *)
With[{dv = DownValues[nestSpec], pat = HoldPattern[If[Length[den] > 1, AppendTo[whyNone, "nested: 2 denominator trees"]; Return[None, Module]]]},
  If[Count[dv, pat, Infinity] != 1, Print["x128: nestSpec patch failed"]; Exit[7]];
  DownValues[nestSpec] = dv /. pat :> If[Length[den] > 1, With[{tf = multiSpec[{1, 1, 1},
        Join[{{ReplacePart[{1, 1, 1}, m -> 0], 1}}, Table[{treeC[t[[1]], t[[2]]], t[[3]]}, {t, den}]],
        Expand[Product[(treeC[t[[1]], t[[2]]] . {z1, z2, z3})^(-t[[3]]), {t, num}]], pre0 Gamma[eps] Gamma[2 eps]/Gamma[1 + eps]]},
      Return[If[tf === None || MemberQ[tf, None], None, tf], Module]]]];
