(* s06 step 2g: the two diagonal blocks of rr129 (d-factorizing basis) that s06_canonical.wls left out of epsilon form.
   Start: de_matrix_ffb.m transformed by the saved T of canonical_ffb.m (18 of 20 blocks in epsilon form along s).
   Block {28,29}: integer residue eigenvalues -> single-vector balances (GetSubspaces/Projector/Balance), along s, then t.
   Block {7..11}: half-integer residue eigenvalues at the zero of the root letter -> work in the rationalizing variables
   of s06_roots.wls (ChangeVar on the block's multivariate subsystem), in a variable where its denominators are linear. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
dm = Get[FileNameJoin[{out, "de_matrix_ffb.m"}]]; vars = dm["vars"];
cn = Get[FileNameJoin[{out, "canonical_ffb.m"}]];
NewDSystem[ds, Thread[vars -> dm["A"]]]; Transform[ds, cn["T"]];
blocks = cn["blocks"]; done = Pick[blocks, cn["blockEForm"], True];
gate["saved_blocks_eform_along_s", AllTrue[done, EFormQ[ds[s][[#, #]], ep] &]];
pr["TOOL blocks done along s also in epsilon form along t, w: ", Count[done, _?(EFormQ[ds[t][[#, #]], ep] && EFormQ[ds[w][[#, #]], ep] &)], " of ", Length[done]];
mus = {-1, 1/3, 7/5, -11/13};
pts[m_, x_] := Append[DeleteDuplicates[x /. Solve[# == 0, x][[1]] & /@ Select[Denominators[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], Infinity];
monic[m_, x_] := Append[DeleteDuplicates[Together[#/Coefficient[#, x]] & /@ Select[Denominators[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], 1/x];
(* single-vector balances: any left vector at one point and right vector at another with a nonzero projector *)
genBalance[b_, x_] := Module[{p, left, right, P, found, n = 0},
   While[n < 30, p = pts[b[x], x]; found = False;
     left = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Left], 1]] & /@ p;
     right = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Right], 1]] & /@ p;
     Do[If[k1 =!= k2, Do[P = Quiet[Projector[{u}, {v}]];
          If[MatrixQ[P] && Union @@ P =!= {0}, Transform[b, Balance[P, {x, p[[k1]], p[[k2]]}]]; found = True; n++; Break[]],
          {u, left[[k1]]}, {v, right[[k2]]}]]; If[found, Break[]], {k1, Length[p]}, {k2, Length[p]}];
     If[!found, Break[]]]; n];
finish[b_, x_] := Module[{T2, ok = EFormQ[b[x], ep]},
   If[!ok, Do[T2 = Quiet[FactorOut[b[x], x, ep, mu] /. _C -> 1];
       If[MatrixQ[T2] && Quiet[Det[T2]] =!= 0 && EFormQ[Together[Transform[b[x], T2, x]], ep], Transform[b, T2]; ok = True; Break[]], {mu, mus}]];
   ok];
(* block {28,29} *)
ii = SelectFirst[blocks, Length[#] == 2 && !MemberQ[done, #] &];
res2 = Catch[Do[Module[{b, nb},
     NewDSystem[b, x -> ds[x][[ii, ii]]];
     Transform[b, Rookie[b, x, ep, monic[b[x], x]]]; nb = genBalance[b, x];
     pr["TOOL block ", ii, " along ", x, ": extra single-vector balances ", nb];
     If[finish[b, x], Throw[{x, HistoryConsolidate[b]}]]], {x, {s, t}}]; None];
pr["TOOL block ", ii, " epsilon form: ", res2 =!= None, If[res2 =!= None, " along " <> ToString[res2[[1]]], ""]];
If[res2 =!= None, Transform[ds, Together[res2[[2]]], ii]];
gate["block_2x2_eform", res2 =!= None];
(* block {7..11} in the rationalizing variables *)
i5 = SelectFirst[blocks, Length[#] == 5 &];
par = First[Get[FileNameJoin[{out, "roots.m"}]]["parametrizations"][[1, 2]]] /. t[i_Integer] :> Symbol["y" <> ToString[i]];
yv = {y1, y2, y3};
NewDSystem[b5, Thread[vars -> (ds[#][[i5, i5]] & /@ vars)]];
ChangeVar[b5, par, yv];
lin = Select[yv, AllTrue[Denominators[b5], Function[d, Exponent[d, #] <= 1]] &];
pr["TOOL block ", i5, " in rationalizing variables: variables with linear denominators ", lin];
res5 = Catch[Do[Module[{b, nb},
     NewDSystem[b, y -> b5[y]];
     Transform[b, Rookie[b, y, ep, monic[b[y], y]]]; nb = genBalance[b, y];
     pr["TOOL block ", i5, " along ", y, ": extra single-vector balances ", nb];
     If[finish[b, y], Throw[{y, HistoryConsolidate[b]}]]], {y, lin}]; None];
pr["TOOL block ", i5, " epsilon form: ", res5 =!= None, If[res5 =!= None, " along " <> ToString[res5[[1]]], ""]];
gate["block_5x5_eform_rationalized", res5 =!= None];
Put[<|"T18" -> cn["T"], "block2" -> {ii, res2}, "block5" -> {i5, res5, par}, "gates" -> gates|>, FileNameJoin[{out, "canonical_blocks_ffb.m"}]];
pr["DONE canonical blocks"];
