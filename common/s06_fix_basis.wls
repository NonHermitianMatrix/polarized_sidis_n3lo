(* s06 step 2f: repair a master basis whose DE has denominator factors mixing ep with the kinematics.
   Method: Smirnov & Smirnov, arXiv:2002.08042 ("How to choose master integrals"): bad denominators caused by a
   non-optimal choice of masters are removed sector by sector, from the lowest level (fewest lines) up, by replacing a
   master f_i of the sector by an integral g of the same sector whose reduction coefficient on f_i carries the bad
   factor (first choice: coefficients whose numerator is free of bad factors; then the shortest numerator), and checking
   that the bad factor is gone.
   Candidates g: the family's DE targets in that sector, whose exact reductions are in kira_DETargets.m, so no new
   reduction is needed. With M_old = U M_new (row i of U: f_i = (g - sum_k c_k f_k)/c_i) the DE in the new basis is
   A' = U^-1 (A U - dU).
   Run: FAMILY=<family> math -script common/s06_fix_basis.wls
   Input: common/s06_result/fam/<family>/de_matrix.m (A at Q2 = 1, masters), <work>/results/<family>/kira_DETargets.m.
   Output: de_matrix.m replaced (the input is kept as de_matrix_kira.m) with the new masters, A, letters and
   "replacements" -> {{position, new integral, coefficient vector of the new integral on the old masters}, ...}. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
t0 = AbsoluteTime[];
dmFile = FileNameJoin[{out, "de_matrix.m"}]; kiraKept = FileNameJoin[{out, "de_matrix_kira.m"}];
If[!FileExistsQ[kiraKept], CopyFile[dmFile, kiraKept]];        (* rerun-safe: always start from Kira's basis *)
dm = Get[kiraKept];
A = dm["A"]; ms = dm["masters"]; vars = dm["vars"]; nm = Length[ms];
ep = First@Cases[A, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
kinv = Alternatives @@ vars;
idx[x_] := Replace[x, {_[_, v_List] :> v, h_Symbol[a__Integer] :> {a}}];
sec[v_] := Boole[# > 0] & /@ v;
complexity[v_] := Total[Select[v, # > 0 &] - 1] - Total[Select[v, # < 0 &]];   (* dots + numerator powers *)
badQ[f_] := !FreeQ[f, ep] && !FreeQ[f, kinv];
badFacs[e_] := badFacs[e] = Select[FactorList[Denominator[e]][[All, 1]], badQ];   (* memoized: unchanged entries are factored once *)
badEntries[a_, rows_] := Select[Flatten[Table[{v, r, c}, {v, Length[vars]}, {r, rows}, {c, nm}], 2], badFacs[a[[Sequence @@ #]]] =!= {} &];
pr["TOOL family ", famName, " masters ", nm, " vars ", vars];

(* reductions of the DE targets onto Kira's masters, d -> 4 - 2 ep (Q2 = 1 already in Kira's output) *)
red = Get[FileNameJoin[{ffbDir, "results", famName, "kira_DETargets.m"}]];
fam = ToExpression[famName];
dsym = First@Cases[red, x_Symbol /; SymbolName[x] === "d", Infinity, 1];
mIdx = idx /@ ms; mPos = AssociationThread[mIdx, Range[nm]];
redVec = Association@Table[With[{lhs = idx[rl[[1]]], rhs = Expand[rl[[2]], _fam]},
     lhs -> If[!SubsetQ[mIdx, idx /@ DeleteDuplicates@Cases[rhs, _fam, Infinity]], $Failed,
       Table[Together[Coefficient[rhs, fam @@ mIdx[[k]]] /. dsym -> 4 - 2 ep], {k, nm}]]], {rl, red}];
gate["reductions_onto_masters", FreeQ[Values[redVec], $Failed]];
pr["TOOL reduction rules ", Length[redVec]];

(* A' = U^-1 (A U - dU) for the replacement of master i by an integral with coefficient vector w on the current masters *)
transform[a_, i_, w_] := Module[{u, du, supp, rowsI, an},
  u = Table[Together[If[k === i, 1/w[[i]], -w[[k]]/w[[i]]]], {k, nm}];
  supp = Flatten@Position[u, x_ /; x =!= 0, {1}, Heads -> False];
  du = Table[Together[D[u, vars[[v]]]], {v, Length[vars]}];
  an = a;
  Do[
    rowsI = Flatten@Position[a[[v, All, i]], x_ /; x =!= 0, {1}, Heads -> False];
    Do[If[r =!= i, Do[an[[v, r, c]] = Together[a[[v, r, c]] + a[[v, r, i]] (u[[c]] - If[c === i, 1, 0])], {c, supp}]], {r, rowsI}];
    With[{wa = Table[Together[Sum[w[[k]] a[[v, k, c]], {k, Flatten@Position[w, x_ /; x =!= 0, {1}, Heads -> False]}]], {c, nm}]},
      an[[v, i]] = Table[Together[wa[[c]] + wa[[i]] (u[[c]] - If[c === i, 1, 0]) - w[[i]] du[[v, c]]], {c, nm}]],
    {v, Length[vars]}];
  an];

(* sector-by-sector repair *)
reps = {}; Ucum = IdentityMatrix[nm]; UcumInv = IdentityMatrix[nm];   (* M_cur = Ucum . M_kira, M_kira = UcumInv . M_cur *)
cur = mIdx; maxTrials = 40;
Do[
  badRows = Union[badEntries[A, Range[nm]][[All, 2]]];
  If[badRows === {}, Break[]];
  secs = SortBy[Union[sec /@ cur[[badRows]]], Total];
  S = First[secs]; rowsS = Select[Range[nm], sec[cur[[#]]] === S &];
  nBadS = Length[badEntries[A, rowsS]]; nBadAll = Length[badEntries[A, Range[nm]]];
  pr["TOOL pass ", pass, ": sector ", S, " (", Total[S], " lines) masters ", rowsS, " bad entries ", nBadS, " (all ", nBadAll, ")"];
  (* candidates: integrals of sector S (not current masters) whose reduction onto the sector's masters carries a bad factor *)
  cands = Select[Keys[redVec], sec[#] === S && !MemberQ[cur, #] &];
  pairs = Flatten[Table[With[{w = Together[redVec[g] . UcumInv]},
      Table[If[w[[i]] =!= 0 && badFacs[w[[i]]] =!= {} ,
          {g, i, w, If[Select[FactorList[Numerator[w[[i]]]][[All, 1]], badQ] === {}, 0, 1], LeafCount[Numerator[w[[i]]]], complexity[g]}, Nothing],
        {i, rowsS}]], {g, cands}], 1];
  pairs = SortBy[pairs, {#[[4]], #[[5]], #[[6]]} &];
  pr["TOOL candidates (integral, master) carrying a bad factor: ", Length[pairs]];
  If[pairs === {}, pr["TOOL no candidate in the DE targets for sector ", S]; Break[]];
  best = None; bestN = nBadS;
  Do[With[{p = pairs[[k]]},
      Module[{an = transform[A, p[[2]], p[[3]]], nS, nAll},
        nS = Length[badEntries[an, rowsS]]; nAll = Length[badEntries[an, Range[nm]]];
        pr["  trial ", k, ": ", p[[1]], " for master ", p[[2]], " ", cur[[p[[2]]]], " -> bad entries in sector ", nS, ", all ", nAll];
        If[nS < bestN && nAll < nBadAll, best = {p, an}; bestN = nS];
        If[nS === 0 && nAll < nBadAll, Break[]]]], {k, Min[maxTrials, Length[pairs]]}];
  If[best === None, pr["TOOL no replacement lowers the bad entries of sector ", S]; Break[]];
  {p, A} = best;
  reps = Append[reps, {p[[2]], p[[1]], p[[3]]}];
  Ucum = ReplacePart[Ucum, p[[2]] -> Together[p[[3]] . Ucum]];
  UcumInv = Together[UcumInv . ReplacePart[IdentityMatrix[nm], p[[2]] -> Table[If[k === p[[2]], 1/p[[3, k]], -p[[3, k]]/p[[3, p[[2]]]]], {k, nm}]]];
  cur = ReplacePart[cur, p[[2]] -> p[[1]]];
  pr["TOOL replaced master ", p[[2]], " by ", p[[1]], "; bad entries in sector now ", bestN],
  {pass, 1, 30}];

(* gates *)
mixed = Select[DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A]], badQ];
pr["TOOL mixed ep-kinematic denominator factors after repair: ", Length[mixed]];
gate["eps_factorized_denominators", mixed === {}];
gate["masters_distinct_same_sectors", DuplicateFreeQ[cur] && (sec /@ cur) === (sec /@ mIdx)];
Akira = dm["A"];
pts = Table[Thread[vars -> {RandomInteger[{2, 97}]/RandomInteger[{2, 89}], -RandomInteger[{2, 97}]/RandomInteger[{2, 89}], RandomInteger[{2, 97}]/RandomInteger[{2, 89}]}]
    ~Join~ {ep -> RandomInteger[{2, 97}]/RandomInteger[{101, 197}]}, {2}];
(* derivative at an exact point: the other variables are fixed first, then one derivative of a much smaller
   expression (same value as D[m, x] /. pt, without differentiating the full symbolic matrix) *)
dAt[m_, x_, pt_] := D[m /. DeleteCases[pt, x -> _], x] /. pt;   (* defined before both gates that use it *)
(* M_cur = Ucum M_kira  =>  A = (dUcum + Ucum Akira) Ucum^-1, checked at exact points *)
gate["transformation_consistent", And @@ Flatten@Table[
    With[{uPt = Ucum /. pt}, (A[[v]] /. pt) . uPt === dAt[Ucum, vars[[v]], pt] + uPt . (Akira[[v]] /. pt)], {v, Length[vars]}, {pt, pts}]];
gate["integrability", And @@ Flatten@Table[
    Together[dAt[A[[a]], vars[[b]], pt] - dAt[A[[b]], vars[[a]], pt] + (A[[a]] /. pt) . (A[[b]] /. pt) - (A[[b]] /. pt) . (A[[a]] /. pt)] === ConstantArray[0, {nm, nm}],
    {a, Length[vars]}, {b, a + 1, Length[vars]}, {pt, pts}]];
lettersA = Select[DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A]], !FreeQ[#, kinv] && FreeQ[#, ep] &];
pr["TOOL replacements ", Length[reps], "; letters of A = ", Length[lettersA], "; time ", Round[AbsoluteTime[] - t0], " s"];
newMs = MapThread[If[#1 === #2, #3, GLI[#3[[1]], #2]] &, {mIdx, cur, ms}];
Put[<|"family" -> dm["family"], "vars" -> vars, "Q2" -> 1, "masters" -> newMs, "A" -> A, "letters" -> lettersA,
    "replacements" -> reps, "U" -> Ucum, "mastersKira" -> ms, "Gates" -> Join[dm["Gates"], gates]|>, dmFile];
Export[FileNameJoin[{out, "de_letters_matrix.txt"}], StringRiffle[ToString[InputForm[#]] & /@ lettersA, "\n"], "Text"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE fix basis"];
