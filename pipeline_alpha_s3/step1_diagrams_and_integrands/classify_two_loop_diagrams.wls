(* O(alpha_s^3) step 0b: classify the two-loop forward Green function
     gamma*(q) q(p) q(k1) -> gamma*(q) q(p) q(k1)   (same model restrictions as Stage 2)
   at the generic-diagram level (momentum routing depends only on the topology; field types fix the
   numerator rank).  For every generic diagram:
   - edges: all propagator momenta (multiplicity kept), in/out momenta distinct (qi,pi,ki | qo,po,ko);
   - s23 cuts: sets of 1-3 edges whose signed momentum sum is loop-independent and equals the physical
     channel momentum P = qi + pi - ko = qo + po - ki (a cut of the graph in the in|out channel).
     For 2 or 3 edges all cut lines must depend on the loop momenta (a cut through a loop-independent
     line puts a fixed momentum on shell: no s23 threshold).  Cuts whose sum equals P only after the
     forward identification (qo,po,ko -> qi,pi,ki) are counted separately ("coincident channel");
   - singular: a loop-independent propagator whose invariant vanishes identically after the forward
     identification (1/0 in exact forward kinematics);
   - rank: degree of the numerator in the loop momenta (upper bound, no cancellations);
   - dots: repeated loop propagators after the forward identification.                                  *)
$HistoryLength = 0;
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"];
$FeynCalcStartupMessages = False; $LoadFeynArts = True;
Needs["FeynCalc`"];
here = DirectoryName[$InputFileName];
gate[name_, test_] := (Print[If[TrueQ[test], "PASS: ", "FAIL: "], name]; If[!TrueQ[test], Quit[1]]);
excluded = {S[_], V[2], V[3], U[1], U[2], U[3], U[4], F[1], F[2],
   F[3, {2}], F[3, {3}], F[4, {2}], F[4, {3}], V[1]};
process = {V[1], F[3, {1}], F[3, {1}]} -> {V[1], F[3, {1}], F[3, {1}]};
nLoops = ToExpression[Environment["A1_LOOPS"]];
lm = {l1, l2}[[;; Max[nLoops, 1]]];

(* ---------- kinematics ---------- *)
vecs = {pi, qi, ki};
fwd = {qo -> qi, po -> pi, ko -> ki};
cons = ko -> qi + pi + ki - qo - po;                   (* momentum conservation *)
Pphys = Expand[qo + po - ki];
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2}, {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
dot[a_, b_] := Expand[(Coefficient[a, #] & /@ vecs) . gram . (Coefficient[b, #] & /@ vecs)];
(* FeynCalc renames some FeynArts heads on loading (e.g. FAPropagatorDenominator), so match heads by name *)
nameQ[h_, pat_] := MatchQ[h, _Symbol] && StringMatchQ[SymbolName[h], pat];
momRule = (fm_?(nameQ[#, "FourMomentum" | "FAFourMomentum"] &))[dir_, n_] :>
   Switch[{SymbolName[dir], n}, {"Incoming", 1}, qi, {"Incoming", 2}, pi, {"Incoming", 3}, ki,
    {"Outgoing", 1}, qo, {"Outgoing", 2}, po, {"Outgoing", 3}, ko, {"Internal", 1}, l1, {"Internal", 2}, l2, _, Abort[]];
pdQ[h_] := nameQ[h, "*PropagatorDenominator"];
loopFree[x_] := FreeQ[x, l1 | l2];

(* ---------- one generic amplitude ---------- *)
edgesOf[amp_] := Module[{pw, single},
   pw = Cases[amp, Power[pd : (h_?pdQ)[__], n_Integer?Positive] :> Sequence @@ ConstantArray[pd, n], Infinity];
   single = Cases[amp /. Power[(_?pdQ)[__], _Integer] -> 1, (_?pdQ)[__], Infinity];
   Expand[First[#] /. momRule] & /@ Join[pw, single]];
(* numerator degree in the loop momenta: every non-arithmetic function becomes the product of its arguments *)
rankOf[amp_] := Module[{x = amp /. (_?pdQ)[__] -> 1},
   (* distinct primes for the external momenta, so that differences such as pi - po do not cancel *)
   x = x /. momRule /. {l1 -> lam, l2 -> lam, qi -> 2, pi -> 3, ki -> 5, qo -> 7, po -> 11, ko -> 13};
   (* chains and scalar products multiply (degrees add); any other function takes the max degree of its arguments *)
   x = x //. (h_Symbol)[a___] /; ! MemberQ[{Plus, Times, Power}, h] :>
      If[MatchQ[h, Dot | NonCommutativeMultiply] || nameQ[h, "*NonCommutative*" | "*ScalarProduct*" | "*DiracChain*" | "FermionChain"], Times[a], cst + Plus[a]];   (* cst: symbolic offset, cannot cancel *)
   Exponent[x, lam]];
cutsOf[edges_] := Module[{n = Length[edges], res = {}},
   Do[Module[{sub = edges[[idx]], ok},
      ok = Length[idx] == 1 || AllTrue[sub, ! loopFree[#] &];
      If[ok, Do[Module[{sm = Expand[sg . sub]},
          If[loopFree[sm], Module[{nc = Expand[sm /. cons]},
             Which[nc === Pphys || nc === -Pphys, AppendTo[res, {Length[idx], "phys", idx}],
              Module[{f = Expand[sm /. fwd]}, Expand[f - (pi + qi - ki)] === 0 || Expand[f + (pi + qi - ki)] === 0],
              AppendTo[res, {Length[idx], "coincident", idx}]]]]],
         {sg, If[Length[idx] == 1, {{1}}, Map[Prepend[#, 1] &, Tuples[{1, -1}, Length[idx] - 1]]]}]]],
     {k, 1, Min[3, n]}, {idx, Subsets[Range[n], {k}]}];
   DeleteDuplicates[res]];
singularQ[edges_] := AnyTrue[Select[edges, loopFree], dot[# /. fwd, # /. fwd] === 0 &];
dotsOf[edges_] := Module[{lp = Select[edges /. fwd, ! loopFree[#] &], cl},
   cl = Gather[Expand[lp], (Expand[#1 - #2] === 0 || Expand[#1 + #2] === 0) &];
   Total[Length /@ cl - 1]];
nParticles[fa_] := Module[{c = Cases[fa, Insertions[Particles][x___] :> Length[{x}], Infinity]}, If[c === {}, 1, Total[c]]];

(* ---------- run ---------- *)
t0 = AbsoluteTime[];
tops = CreateTopologies[nLoops, 3 -> 3, ExcludeTopologies -> {Tadpoles, WFCorrections}];
(* optional graph-level prefilter (A1_PREFILTER=1): keep topologies with an in|out edge cut of 1 tree line
   or 2-3 loop lines.  Legs: 1 q_in, 2 p_in, 3 k_in, 4 q_out, 5 p_out, 6 k_out; channel {1,2,6} | {3,4,5}. *)
cutTopQ[top_] := Module[{pr, ext, int, verts, legAt, Lfix, Rfix, free, adj, conn, ok = False},
   pr = Cases[top, (h_?(nameQ[#, "*Propagator"] &)[ty_])[v1_, v2_, ___] :> {ty, v1, v2}];
   ext = Select[pr, MatchQ[#[[1]], _?(nameQ[#, "Incoming" | "Outgoing"] &)] &];
   int = Select[pr, ! MatchQ[#[[1]], _?(nameQ[#, "Incoming" | "Outgoing"] &)] &];
   legAt = Association[Function[e, Module[{ve = Select[{e[[2]], e[[3]]}, MatchQ[#, (_[1])[_]] &], vi},
        vi = First[DeleteCases[{e[[2]], e[[3]]}, First[ve]]]; First[First[ve]] -> vi]] /@ ext];
   verts = Union[Flatten[int[[All, {2, 3}]]], Values[legAt]];
   Lfix = Union[legAt /@ {1, 2, 6}]; Rfix = Union[legAt /@ {3, 4, 5}];
   If[IntersectingQ[Lfix, Rfix], Return[False, Module]];
   free = Complement[verts, Lfix, Rfix];
   conn[set_] := Module[{g = Graph[set, UndirectedEdge @@@ Select[int[[All, {2, 3}]], SubsetQ[set, #] &]]}, ConnectedGraphQ[g]];
   Do[Module[{L = Join[Lfix, sub], R, cut},
      R = Complement[verts, L];
      cut = Select[int, (MemberQ[L, #[[2]]] && MemberQ[R, #[[3]]]) || (MemberQ[R, #[[2]]] && MemberQ[L, #[[3]]]) &];
      If[1 <= Length[cut] <= 3 && conn[L] && conn[R] &&
         (Length[cut] == 1 || AllTrue[cut, ! (MatchQ[#[[1]], _Symbol] && nameQ[#[[1]], "Internal"]) &]),
       ok = True; Break[]]], {sub, Subsets[free]}];
   ok];
If[Environment["A1_PREFILTER"] === "1", Module[{n0 = Length[tops]},
   tops = Select[tops, cutTopQ];
   Print["prefilter: ", Length[tops], " of ", n0, " topologies have an in|out cut  (", Round[AbsoluteTime[] - t0], " s)"]]];
diags = InsertFields[tops, process, InsertionLevel -> {Particles}, Model -> "SMQCD", ExcludeParticles -> excluded];
Print["loops = ", nLoops, ": topologies ", Length[tops], "  (", Round[AbsoluteTime[] - t0], " s)"];
amps = CreateFeynAmp[diags, Truncated -> False, PreFactor -> 1];
Print["generic amplitudes: ", Length[amps], "  (", Round[AbsoluteTime[] - t0], " s)"];
data = Table[Module[{fa = amps[[i]], e, cuts},
     e = edgesOf[fa[[3]]];
     cuts = cutsOf[e];
     <|"Index" -> i, "Topology" -> fa[[1]], "N" -> nParticles[fa], "Edges" -> e, "Cuts" -> cuts,
      "PhysCutSizes" -> Union[Cases[cuts, {k_, "phys", _} :> k]], "CoincidentCutSizes" -> Union[Cases[cuts, {k_, "coincident", _} :> k]],
      "Singular" -> singularQ[e], "Rank" -> rankOf[fa[[3]]], "Dots" -> dotsOf[e],
      "LoopEdges" -> Select[e /. fwd, ! loopFree[#] &]|>], {i, Length[amps]}];
Print["classified  (", Round[AbsoluteTime[] - t0], " s)"];
nAll = Total[data[[All, "N"]]];
(* validation against Stage 2 (s2a_generate: 960 diagrams, 432 forward-singular, 138 with an s23 cut, none both) *)
Put[<|"Loops" -> nLoops, "All" -> nAll, "Data" -> data|>, FileNameJoin[{here, "a1_classified_" <> ToString[nLoops] <> "loop" <> If[Environment["A1_PREFILTER"] === "1", "_pf", ""] <> ".wl"}]];
Print["counts {all, singular, phys cut, coincident-only cut}: ", {nAll, Total[Select[data, #["Singular"] &][[All, "N"]]],
   Total[Select[data, #["PhysCutSizes"] =!= {} &][[All, "N"]]], Total[Select[data, #["PhysCutSizes"] === {} && #["CoincidentCutSizes"] =!= {} &][[All, "N"]]]}];
If[nLoops == 1, gate["one loop reproduces Stage 2: 960 / 432 / 138",
   {nAll, Total[Select[data, #["Singular"] &][[All, "N"]]], Total[Select[data, #["PhysCutSizes"] =!= {} || #["CoincidentCutSizes"] =!= {} &][[All, "N"]]]} == {960, 432, 138}]];

(* ---------- summary ---------- *)
tot[sel_] := Total[Select[data, sel][[All, "N"]]];
Print["particle-level diagrams: all ", nAll];
Print["  with a physical s23 cut: ", tot[#["PhysCutSizes"] =!= {} &],
  "   [1-line (P propagator): ", tot[MemberQ[#["PhysCutSizes"], 1] &], ", 2-line: ", tot[MemberQ[#["PhysCutSizes"], 2] &],
  ", 3-line: ", tot[MemberQ[#["PhysCutSizes"], 3] &], "]"];
Print["  forward-singular (1/0): ", tot[#["Singular"] &], ";  singular AND physical cut: ", tot[#["Singular"] && #["PhysCutSizes"] =!= {} &]];
Print["  only coincident-channel s23 cuts (no physical one): ", tot[#["PhysCutSizes"] === {} && #["CoincidentCutSizes"] =!= {} &]];
Print["  no s23 cut at all (forward-only, drop out): ", tot[#["PhysCutSizes"] === {} && #["CoincidentCutSizes"] === {} &]];
Print["  max numerator rank (cut diagrams): ", Max[Select[data, #["PhysCutSizes"] =!= {} &][[All, "Rank"]]],
  "   rank histogram: ", Sort[Tally[Flatten[ConstantArray[#["Rank"], #["N"]] & /@ Select[data, #["PhysCutSizes"] =!= {} &]]]]];
Print["  dots histogram (cut diagrams): ", Sort[Tally[Flatten[ConstantArray[#["Dots"], #["N"]] & /@ Select[data, #["PhysCutSizes"] =!= {} &]]]]];
Put[<|"Loops" -> nLoops, "All" -> nAll, "Data" -> data|>, FileNameJoin[{here, "a1_classified_" <> ToString[nLoops] <> "loop" <> If[Environment["A1_PREFILTER"] === "1", "_pf", ""] <> ".wl"}]];
Print["PASS: a1_classify loops = ", nLoops];
