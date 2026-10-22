(* s06 step 2g: epsilon structure of the rr129 DE (d-factorizing basis, Q2 = 1), all three variables.
   (1) masters rescaled by eps^k_i, k_i in {-2..2}, chosen so that every A_v is a polynomial of degree <= 1 in eps
       (search over the exponents, checked exactly);
   (2) A = A0 + eps A1: for each diagonal block, is A0 (all of A0_s, A0_t, A0_w) lower-triangular, and what are its
       diagonal entries and their potentials (integrals of the closed 1-form sum_v A0_v[i,i] dv)?
   Output: s06_result/eps_structure_ffb.txt, eps_structure_ffb.m *)
$HistoryLength = 0;
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
dm = Get[FileNameJoin[{out, "de_matrix_ffb.m"}]]; A = dm["A"]; ms = dm["masters"]; vars = dm["vars"]; n = Length[ms];
f = OpenWrite[FileNameJoin[{out, "eps_structure_ffb.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
(* eps-degree range of every entry *)
lo[e_] := If[e === 0, Infinity, Exponent[Numerator[Together[e]], ep, Min] - Exponent[Denominator[Together[e]], ep, Min]];
hiOK[e_] := e === 0 || PolynomialQ[Together[e], ep];
(* entry [i,j] after M_i -> ep^k_i M_i is ep^(k_i - k_j) A[i,j]; need it polynomial with min degree >= 0 and degree <= 1 *)
dmin = Table[Min[lo /@ A[[All, i, j]]], {i, n}, {j, n}];
w2["masters: ", ToString[InputForm[ms[[All, 2]]]]];
(* solve for k with a linear-programming feasibility search over integers: k_i - k_j + dmin[i,j] >= 0 for nonzero entries *)
cons = Flatten@Table[If[dmin[[i, j]] =!= Infinity && i =!= j, kk[i] - kk[j] + dmin[[i, j]] >= 0, Nothing], {i, n}, {j, n}];
sol = FindInstance[Join[cons, Table[-3 <= kk[i] <= 3, {i, n}]], Table[kk[i], {i, n}], Integers];
kvec = If[sol === {}, None, Table[kk[i], {i, n}] /. First[sol]];
w2["eps exponents k_i (M_i -> ep^k_i M_i): ", ToString[kvec]];
If[kvec =!= None,
  Dk = DiagonalMatrix[ep^kvec];
  Ak = Map[Together, Table[Dk . A[[v]] . Inverse[Dk], {v, 3}], {3}];
  degs = Table[If[Ak[[v, i, j]] === 0, -1, Exponent[Numerator[Ak[[v, i, j]]], ep] - Exponent[Denominator[Ak[[v, i, j]]], ep]], {v, 3}, {i, n}, {j, n}];
  w2["entries not polynomial in ep after rescaling: ", Count[Flatten[Ak], e_ /; !PolynomialQ[e, ep]]];
  w2["max ep-degree (numerator - denominator) over entries: ", Max[degs]];
  A0 = Ak /. ep -> 0;
  blocks = Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"];
  Do[w2["\nblock ", ToString[ii], ": A0 lower-triangular in all variables: ",
      ToString[AllTrue[Range[3], Function[v, AllTrue[Flatten[Table[If[k > i, A0[[v, ii[[i]], ii[[k]]]], 0], {i, Length[ii]}, {k, Length[ii]}]], # === 0 &]]]]];
    Do[Module[{form = A0[[All, i, i]], pot},
        pot = Quiet[Integrate[form[[1]], s]]; pot = pot + Quiet[Integrate[Together[form[[2]] - D[pot, t]], t]];
        pot = pot + Quiet[Integrate[Together[form[[3]] - D[pot, w]], w]];
        w2["  diag ", ToString[i], " A0_s = ", ToString[InputForm[Factor[form[[1]]]]], "   potential = ", ToString[InputForm[Simplify[pot]]],
          "   closed: ", ToString[Together[D[pot, #] & /@ vars - form] === {0, 0, 0}]]], {i, ii}],
    {ii, blocks}];
  Put[<|"k" -> kvec, "blocks" -> blocks|>, FileNameJoin[{out, "eps_structure_ffb.m"}]]];
Close[f];
