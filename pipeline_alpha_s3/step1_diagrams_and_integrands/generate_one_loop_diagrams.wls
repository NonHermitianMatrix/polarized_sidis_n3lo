(* e51_gen1 (2026-12-14, notes item 242): e40_gen at ONE loop: the O(alpha_s^2) forward Green function gamma*(q) a(p) b(k1) -> same
   for every channel (qq, qqbar, gq, qg, gg), same model restrictions, prefilter and cut test; output e51_amps1(_ch).m.
   Only changes: nLoops = 1, LoopMomenta -> {l1}, the output name. *)
(* e40_gen (2026-11-22; channels 2026-11-23): O(alpha_s^3) numerical route, step A1.  Two-loop forward Green function
     gamma*(q) a(p) b(k1) -> same (channel ab = qq, qqbar, gq, qg, gg), Stage-2 model restrictions (s2v2: only the tagged flavour u; closed quark loops
     get flavour weights later), graph prefilter and the momentum cut test of a1_classify (copied verbatim),
   keep the diagrams with a physical s23 cut, FCFAConvert them, and save
     e40_amps.m = {<|"Index" -> generic index, "Cuts" -> {{size, cut momenta after the forward identification}..},
                     "Rank", "Dots", "Amp" -> converted amplitude|> ..}                                         *)
$HistoryLength = 0;
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"];
$FeynCalcStartupMessages = False; $LoadFeynArts = True;
Needs["FeynCalc`"];
here = DirectoryName[$InputFileName];
gate[name_, test_] := (Print[If[TrueQ[test], "PASS: ", "FAIL: "], name]; If[!TrueQ[test], Quit[1]]);
excluded = {S[_], V[2], V[3], U[1], U[2], U[3], U[4], F[1], F[2], F[4],
   F[3, {2}], F[3, {3}], V[1]};                         (* as s2v2 *)
(* channel (E40_CH, default qq): legs 1 photon, 2 parton from the proton (pi), 3 detected parton (ki).  q -> q' and
   q -> qbar' need no run of their own: they are the qq / qqbar diagrams whose pi and ki lines are separate fermion lines *)
ch = Environment["E40_CH"] /. $Failed -> "qq";
legs = <|"qq" -> {V[1], F[3, {1}], F[3, {1}]}, "qqbar" -> {V[1], F[3, {1}], -F[3, {1}]},
   "gq" -> {V[1], V[5], F[3, {1}]}, "qg" -> {V[1], F[3, {1}], V[5]}, "gg" -> {V[1], V[5], V[5]}|>;
gate["known channel " <> ch, KeyExistsQ[legs, ch]];
process = legs[ch] -> legs[ch];
outFile = FileNameJoin[{here, If[ch === "qq", "e51_amps1.m", "e51_amps1_" <> ch <> ".m"]}];
nLoops = 1;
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
   degLam[x]];
(* degree in lam without expanding (Exponent on the rewritten gluon-channel numerators exhausted 32 GB, gq 2026-11-23) *)
degLam[x_Plus] := Max[degLam /@ List @@ x];
degLam[x_Times] := Total[degLam /@ List @@ x];
degLam[Power[b_, n_Integer?Positive]] := n degLam[b];
degLam[lam] = 1;
degLam[_] := 0;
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

(* ---------- run ---------- *)
t0 = AbsoluteTime[];
tops = CreateTopologies[nLoops, 3 -> 3, ExcludeTopologies -> {Tadpoles, WFCorrections}];
n0 = Length[tops]; tops = Select[tops, cutTopQ];
Print["prefilter: ", Length[tops], " of ", n0, " topologies have an in|out cut  (", Round[AbsoluteTime[] - t0], " s)"];
diags = InsertFields[tops, process, InsertionLevel -> {Particles}, Model -> "SMQCD", ExcludeParticles -> excluded];
amps = CreateFeynAmp[diags, Truncated -> False, PreFactor -> 1];
Print["amplitudes: ", Length[amps], "  (", Round[AbsoluteTime[] - t0], " s)"];
info = Table[Module[{e = edgesOf[amps[[i, 3]]], c},
    c = Cases[cutsOf[e], {k_, "phys", idx_} :> {k, Expand[e[[idx]] /. fwd]}];
    {i, c, rankOf[amps[[i, 3]]], dotsOf[e], singularQ[e]}], {i, Length[amps]}];
sel = Select[info, #[[2]] =!= {} &];
gate["no diagram is both forward-singular and cut", NoneTrue[sel, #[[5]] &]];
Print["with a physical s23 cut: ", Length[sel], " of ", Length[amps], "; cut sizes: ",
  Tally[Union[#[[2, All, 1]]] & /@ sel], "  (", Round[AbsoluteTime[] - t0], " s)"];
conv = FCFAConvert[amps[[sel[[All, 1]]]],
   IncomingMomenta -> {qi, pi, ki}, OutgoingMomenta -> {qo, po, ko}, LoopMomenta -> {l1},
   UndoChiralSplittings -> True, ChangeDimension -> D, List -> True, SMP -> True,
   DropSumOver -> True, FinalSubstitutions -> {SMP["m_u"] -> 0}];
gate["one converted amplitude per selected diagram", Length[conv] === Length[sel]];
out = MapThread[<|"Index" -> #1[[1]], "Cuts" -> #1[[2]], "Rank" -> #1[[3]], "Dots" -> #1[[4]], "Amp" -> #2|> &, {sel, conv}];
Put[out, outFile];
Print["channel ", ch, ": saved ", outFile, ", ", Round[FileByteCount[outFile]/10^6, 0.1], " MB  (", Round[AbsoluteTime[] - t0], " s)"];
Print["PASS: e51_gen1"];
