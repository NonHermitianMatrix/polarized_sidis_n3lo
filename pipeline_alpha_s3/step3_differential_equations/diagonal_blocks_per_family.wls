(* x92_blocks (2026-12-06, item 164): diagonal blocks of the s23 system of one family on a slice (Kfam/<fam><suf>_B.m).
   Libra's route to an eps-form (Lee's algorithm) is: every diagonal block (maximal cut of a sector, or an entangled group)
   to eps-form first, then Fuchsify the off-diagonal blocks, then FactorOut.  Rookie (automatic) refuses quadratic and
   eps-dependent denominators, which F9 has.  This census decides the per-block strategy:
   size, sector, s23 factors, eps in a denominator (Laporta basis artefact, item 103), Poincare rank at s23 = 0, and the
   factored characteristic polynomial of the residue at s23 = 0 when it is Fuchsian there.
   usage: diagonal_blocks_per_family.wls <fam> [suf] *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]];
suf = If[Length[args] >= 2, args[[2]], "_sl"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
dat = Get[odir <> "Kfam/" <> fam <> suf <> "_B.m"]; B = dat["B"]; ms = dat["Masters"]; n = Length[B];
t0 = AbsoluteTime[];
blocks = EntangledBlocksIndices[B];
Print[fam, suf, ": ", n, " masters, ", Length[blocks], " diagonal blocks, sizes ", Sort[Tally[Length /@ blocks]], "  [", Round[AbsoluteTime[] - t0], " s]"];
facs[m_] := Union[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[m]]];
pole0[x_] := With[{y = Together[x]}, If[y === 0, 0, Exponent[Denominator[y], s23, Min] - Exponent[Numerator[y], s23, Min]]];
rows = Table[Module[{bl = blocks[[b]], m, ed, sd, po, cp, lin},
    m = B[[bl, bl]];
    ed = Select[facs[m], ! FreeQ[#, eps] &];
    sd = Select[facs[m], ! FreeQ[#, s23] && FreeQ[#, eps] &];
    po = Max[0, Map[pole0, m, {2}]];
    lin = ed === {} && Max[0, Map[Exponent[Numerator[Together[#]], eps] &, m, {2}]] <= 1;
    cp = If[po <= 1, Factor[CharacteristicPolynomial[Map[(Together[s23 #] /. s23 -> 0) &, m, {2}], lam]], "-"];
    {b, Length[bl], Flatten[Position[List @@ ms[[bl[[1]]]], _?Positive]], ms[[bl]], sd, ed, po, lin, cp}], {b, Length[blocks]}];
Do[Print[r[[1]], " size ", r[[2]], " sector ", r[[3]], " | s23 factors ", InputForm[r[[5]]], " | eps in den ", InputForm[r[[6]]],
   " | pole order at 0: ", r[[7]], " | linear in eps: ", r[[8]], " | charpoly(A0): ", InputForm[r[[9]]],
   If[r[[2]] > 1, "  masters " <> ToString[InputForm[r[[4]]]], ""]], {r, rows}];
Print["summary: blocks with eps in a denominator ", Count[rows, r_ /; r[[6]] =!= {}], " of ", Length[rows],
  "; Fuchsian at s23 = 0: ", Count[rows, r_ /; r[[7]] <= 1], "; linear in eps: ", Count[rows, r_ /; r[[8]]]];
Print["s23 factors of all diagonal blocks: ", InputForm[Union @@ rows[[All, 5]]]];
Print["s23 factors only off the diagonal: ", InputForm[Complement[Select[facs[B], ! FreeQ[#, s23] && FreeQ[#, eps] &], Union @@ rows[[All, 5]]]]];
Put[<|"Blocks" -> blocks, "Rows" -> rows|>, odir <> "Kfam/" <> fam <> suf <> "_blocks.m"];
Print["done [", Round[AbsoluteTime[] - t0], " s]"];
