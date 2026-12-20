(* x93_letters (2026-12-06, item 164): which denominator factors of the slice system are letters.
   For every diagonal block (x92: Kfam/<fam><suf>_blocks.m) and every s23 factor f of that block: pole order of the block
   at f; if simple, the residue at each root of f (50 digits, eps = 1/7 and 1/11).  A factor is a letter of the family on
   the slice iff some block has an eps-dependent residue there; integer, eps-free residues are removable by the
   normalization of the block (artefacts of the reduction basis).  Also the point at infinity.
   usage: singular_points_per_family.wls <fam> [suf] *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]];
suf = If[Length[args] >= 2, args[[2]], "_sl"];
dat = Get[odir <> "Kfam/" <> fam <> suf <> "_B.m"]; B = dat["B"];
blocks = Get[odir <> "Kfam/" <> fam <> suf <> "_blocks.m"]["Blocks"];
wp = 50; ev = {1/7, 1/11};
fl[x_] := FactorList[Denominator[Together[x]]];
mult[x_, f_] := Max[0, Cases[fl[x], {g_, k_} /; FreeQ[Together[g/f], s23] :> k]];
(* residue of a simple pole at the root r of f, entry by entry *)
resEntry[x_, f_, r_, e_] := With[{y = Together[x /. eps -> e]},
   If[PolynomialRemainder[Denominator[y], f, s23] =!= 0, 0,
    N[(Numerator[y]/PolynomialQuotient[Denominator[y], f, s23] /. s23 -> r)/(D[f, s23] /. s23 -> r), wp]]];
tab = <||>;   (* f -> list of {block, pole order, {eigenvalues at eps=1/7 times 7, at 1/11 times 11} per root} *)
Do[Module[{bl = blocks[[b]], m, fs},
   m = B[[bl, bl]];
   fs = Select[Union[Flatten[fl[#][[All, 1]] & /@ Flatten[m]]], ! FreeQ[#, s23] && FreeQ[#, eps] &];
   Do[Module[{po = Max[Map[mult[#, f] &, m, {2}]], roots, eig},
      roots = s23 /. NSolve[f == 0, s23, WorkingPrecision -> wp];
      eig = If[po == 1, Table[Table[Sort[Chop[Eigenvalues[Map[resEntry[#, f, r, e] &, m, {2}]], 10^-30]]/e, {e, ev}], {r, roots}], "pole order " <> ToString[po]];
      tab[f] = Append[Lookup[tab, Key[f], {}], {b, Length[bl], po, eig}]], {f, fs}]], {b, Length[blocks]}];
(* pr = {7 lambda(1/7), 11 lambda(1/11)} per root, spectra sorted by lambda; lambda = a + b eps gives pr = {7a + b, 11a + b},
   so a = (pr2 - pr1)/4, b = (11 pr1 - 7 pr2)/4.  eps-dependent iff b != 0 for some eigenvalue. *)
abOf[pr_] := {(pr[[2]] - pr[[1]])/4, (11 pr[[1]] - 7 pr[[2]])/4};
depQ[row_] := ListQ[row[[4]]] && AnyTrue[row[[4]], Max[Abs[abOf[#][[2]]]] > 10^-20 &];
Do[Module[{rows = tab[f], gen, bad},
   bad = Select[rows, StringQ[#[[4]]] &];
   gen = Select[rows, depQ];
   Print[InputForm[f], ": blocks ", Length[rows], ", eps-dependent residue in blocks ", gen[[All, 1]],
    If[bad =!= {}, ", non-Fuchsian diagonal in blocks " <> ToString[bad[[All, {1, 3}]]], ""],
    If[gen =!= {}, "  -> LETTER", ""]]], {f, Keys[tab]}];
Print["--- residues at the letters, as (a, b) with lambda = a + b eps, per block (eps-dependent entries only) ---"];
Do[Do[If[depQ[row], Do[With[{ab = abOf[pr]},
       Print["  ", InputForm[f], " block ", row[[1]], " (size ", row[[2]], "): ",
         InputForm[Transpose[{Round[Re[ab[[1]]], 1/1000], Round[Re[ab[[2]]], 1/1000]}]]]], {pr, row[[4]]}]], {row, tab[f]}], {f, Keys[tab]}];
(* infinity: B ~ -A_inf / s23 *)
Module[{binf = Map[With[{y = Together[#]}, If[y === 0, -Infinity, Exponent[Numerator[y], s23] - Exponent[Denominator[y], s23]]] &, B, {2}]},
  Print["infinity: max degree ", Max[binf]]];
Put[tab, odir <> "Kfam/" <> fam <> suf <> "_letters.m"];
