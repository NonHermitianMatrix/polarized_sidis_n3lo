(* s06 step 2i: the five two-master sectors of rr129 (d-factorizing basis, after s06_eps0_removal.wls).
   Their eps = 0 systems have one rational and one logarithmic solution (inspect_2x2_ffb.txt), so a rational
   transformation combined with an eps rescaling is needed: Libra (54df72bcba84) balances (Rookie, then single-vector
   balances) and FactorOut along s, then along t and w where needed, then FactorDependence (constant in s, t, w).
   Gate: each block in epsilon form along s, t and w. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
e0 = Get[FileNameJoin[{out, "eps0_ffb.m"}]]; An = e0["A"]; vars = {s, t, w};
blocks = Select[Get[FileNameJoin[{out, "canonical_ffb.m"}]]["blocks"], Length[#] == 2 &];
mus = {1/3, 7/5, -11/13, -1};
pts[m_, x_] := Append[DeleteDuplicates[x /. Solve[# == 0, x][[1]] & /@ Select[Denominators[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], Infinity];
monic[m_, x_] := Append[DeleteDuplicates[Together[#/Coefficient[#, x]] & /@ Select[Denominators[m], !FreeQ[#, x] && Exponent[#, x] > 0 &]], 1/x];
genBalance[b_, x_] := Module[{p, left, right, P, found, n = 0},
   While[n < 30, p = pts[b[x], x]; found = False;
     left = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Left], 1]] & /@ p;
     right = Quiet[Flatten[GetSubspaces[b, {x, #}, ep, Right], 1]] & /@ p;
     Do[If[k1 =!= k2, Do[P = Quiet[Projector[{u}, {v}]];
          If[MatrixQ[P] && Union @@ P =!= {0}, Transform[b, Balance[P, {x, p[[k1]], p[[k2]]}]]; found = True; n++; Break[]],
          {u, left[[k1]]}, {v, right[[k2]]}]]; If[found, Break[]], {k1, Length[p]}, {k2, Length[p]}];
     If[!found, Break[]]]; n];
along[b_, x_] := Module[{T2, ok},
   If[EFormQ[b[x], ep], Return[True]];
   Transform[b, Rookie[b, x, ep, monic[b[x], x]]]; genBalance[b, x];
   ok = EFormQ[b[x], ep];
   If[!ok, Do[T2 = Quiet[FactorOut[b[x], x, ep, mu] /. _C -> 1];
       If[MatrixQ[T2] && Quiet[Det[T2]] =!= 0 && FreeQ[T2, x] && EFormQ[Together[Transform[b[x], T2, x]], ep], Transform[b, T2]; ok = True; Break[]], {mu, mus}]];
   ok];
res = Table[Module[{b, st, T3, fin},
    NewDSystem[b, Thread[vars -> (An[[#, ii, ii]] & /@ Range[3])]];
    (* step through s, t, w; stop as soon as the block is in epsilon form in all three at once (at most 3 rounds) *)
    st = {}; allE[] := AllTrue[vars, EFormQ[b[#], ep] &];
    Do[If[allE[], Break[]]; Do[If[allE[], Break[]]; AppendTo[st, {round, x, along[b, x], allE[]}], {x, vars}], {round, 3}];
    (* constant (s, t, w independent) eps rescaling so that A_v / ep is eps independent *)
    If[AllTrue[vars, EFormQ[b[#], ep] &],
      T3 = Quiet[FactorDependence[b[#] & /@ vars, ep, 1/3] /. _C -> 1];
      If[MatrixQ[T3] && Quiet[Det[T3]] =!= 0, Transform[b, T3]]];
    fin = AllTrue[vars, EFormQ[b[#], ep] &];
    pr["TOOL block ", ii, " steps {round, variable, eform along it, eform in all}: ", st, "; final eform in all variables: ", fin,
      "; A/ep eps-independent: ", AllTrue[vars, FreeQ[Together[b[#]/ep], ep] &]];
    {ii, fin, HistoryConsolidate[b]}], {ii, blocks}];
gate["two_master_blocks_eform_all_variables", AllTrue[res, #[[2]] &]];
Put[<|"blocks" -> res, "gates" -> gates|>, FileNameJoin[{out, "blocks2x2_ffb.m"}]];
pr["DONE 2x2"];
