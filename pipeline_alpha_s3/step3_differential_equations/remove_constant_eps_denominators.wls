(* x98_b0 (2026-12-06, item 166): item 103 on the discontinuity subsystem (x97).  The reduction basis has constant eps
   denominators (eps, 1 -+ 2 eps); they are removed by a constant diagonal rescaling f_i = c_i(eps) M_i chosen along the
   triangular order (c_i fixed by the entries B[[i, j]] with j < i already scaled).  Then: is B = B0 + eps B1?  Diagonal blocks
   of B0 (leading singularities) and the strictly block-triangular part of B0.
   usage: remove_constant_eps_denominators.wls <fam> <suf> *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
d = Get[odir <> "Kfam/" <> fam <> suf <> "_disc.m"]; Bd = Together[d["B"]]; set = d["Idx"]; ms = d["Masters"]; n = Length[Bd];
blocks = Get[odir <> "Kfam/" <> fam <> suf <> "_blocks.m"]["Blocks"];
inb = Select[blocks, SubsetQ[set, #] &]; loc = Function[b, Flatten[Position[set, #] & /@ b]] /@ inb;
Print[fam, suf, " disc subsystem ", n, " masters, ", Length[loc], " blocks of sizes ", Length /@ loc, "; all indices covered: ", Sort[Flatten[loc]] === Range[n]];
epsF[x_] := If[x === 0, {}, Select[FactorList[Denominator[x]], ! FreeQ[#[[1]], eps] &]];
(* constant rescaling: valuation of every entry at eps = 0, -1/2, 1/2; x_i - x_j >= -v_ij (longest path, x >= 0) *)
val[x_, pt_] := If[x === 0, Infinity, With[{y = Together[x /. eps -> pt + del]}, Exponent[Numerator[y], del, Min] - Exponent[Denominator[y], del, Min]]];
nz = Select[Flatten[Table[{i, j}, {i, n}, {j, n}], 1], #[[1]] =!= #[[2]] && Bd[[#[[1]], #[[2]]]] =!= 0 &];
expo[pt_] := Module[{v = Association[(# -> val[Bd[[#[[1]], #[[2]]]], pt]) & /@ nz], x = ConstantArray[0, n], old = Null, it = 0},
   While[x =!= old && it <= n + 1, old = x; it++;
    Do[x[[ij[[1]]]] = Max[x[[ij[[1]]]], x[[ij[[2]]]] - v[ij]], {ij, nz}]];
   If[it > n + 1, Print["positive cycle at eps = ", pt, ": no rescaling at this point"]; ConstantArray[0, n], x]];
{a0, ap, am} = expo /@ {0, -1/2, 1/2};
cvec = eps^a0 (1 + 2 eps)^ap (1 - 2 eps)^am;
Print["rescaling exponents (eps, 1+2eps, 1-2eps): ", InputForm[Transpose[{a0, ap, am}]]];
Bs = Together[Table[cvec[[i]]/cvec[[j]] Bd[[i, j]], {i, n}, {j, n}]];
degE = Max[Map[If[# === 0, 0, Exponent[Numerator[#], eps] - Exponent[Denominator[#], eps]] &, Bs, {2}]];
Print["after rescaling: eps denominators ", InputForm[Union[Flatten[Map[epsF, Bs, {2}], 1]]], "; max degree in eps ", degE];
B0 = Bs /. eps -> 0; B1 = Together[D[Bs, eps] /. eps -> 0];
Print["B = B0 + eps B1 exactly: ", Union[Flatten[Together[Bs - B0 - eps B1]]] === {0}];
Do[Module[{l = loc[[b]]},
   Print["block ", b, " ", InputForm[ms[[l]]], ":  B0 = ", InputForm[Factor[B0[[l, l]]]], "  B1 = ", InputForm[Factor[B1[[l, l]]]]]], {b, Length[loc]}];
inBlk[i_, j_] := AnyTrue[loc, MemberQ[#, i] && MemberQ[#, j] &];
Print["non-zero entries of B0 outside the diagonal blocks: ", Count[nz, ij_ /; ! inBlk @@ ij && B0[[ij[[1]], ij[[2]]]] =!= 0], " of ", Count[nz, ij_ /; ! inBlk @@ ij]];
Put[<|"c" -> cvec, "Bs" -> Bs, "B0" -> B0, "B1" -> B1, "loc" -> loc, "Masters" -> ms, "Idx" -> set|>, odir <> "Kfam/" <> fam <> suf <> "_b0.m"];
