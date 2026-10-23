(* s06 step 3b (R36): what the canonical (pure) integrals g = T_total^-1 M of rr129 are in terms of the 29 Kira masters M.
   Input: canonical_rr129_ffb.m (factors of T_total). Prints, for each g_i, the masters with nonzero coefficient
   (sparsity pattern, from exact evaluation at a rational point) and the factored diagonal coefficient
   (T_total^-1)_ii, symbolically. Output: s06_result/inspect_ut_rr129.txt *)
$HistoryLength = 0;
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/CANONICA/src/CANONICA.m"];
cf = Get[FileNameJoin[{out, "canonical_rr129_ffb.m"}]];
{Ta, Di, Tc, Tq} = cf["Ttotal"] /. eps -> ep;
masters = Get[FileNameJoin[{out, "de_matrix_ffb.m"}]]["masters"]; n = Length[masters];
pt = {u -> 3/7, t -> -5/11, w -> 2/13, ep -> 3/101};
Tinv = Inverse[(Ta . Di . Tc . Tq) /. pt];
f = OpenWrite[FileNameJoin[{out, "inspect_ut_rr129.txt"}], PageWidth -> 250]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
w2["masters: ", ToString[InputForm[masters[[All, 2]]]]];
Do[w2["g", ToString[i], " contains masters ", ToString[Flatten[Position[Tinv[[i]], _?(# =!= 0 &)]]]], {i, n}];
(* every factor is block lower-triangular by sector, so the diagonal block of T^-1 for sector b is the inverse of the
   product of the factors' diagonal blocks (blocks of size <= 5): no symbolic 29 x 29 inverse. Checked at the point. *)
blocks = Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"];
lowerQ[m_] := AllTrue[Flatten@Table[If[Max[bi] < Min[bj], Flatten[m[[bi, bj]]], {0}], {bi, blocks}, {bj, blocks}], # === 0 &];
w2["factors block lower-triangular at the point: ", ToString[AllTrue[{Ta, Di, Tc, Tq} /. pt, lowerQ]]];
Do[With[{bl = Map[Together, Inverse[Ta[[b, b]] . Di[[b, b]] . Tc[[b, b]] . Tq[[b, b]]], {2}]},
    w2["sector ", ToString[b], " diagonal block of T^-1 (factored): ", ToString[InputForm[Map[Factor, bl, {2}]]]]], {b, blocks}];
Close[f];
WriteString["stdout", "DONE inspect ut rr129\n"];
