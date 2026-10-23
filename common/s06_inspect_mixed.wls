(* s06 diagnostic: where do denominator factors mixing ep and kinematics come from in a family's DE?
   Run: FAMILY=<family> math -script common/s06_inspect_mixed.wls
   Part 1 (common/s06_result/fam/<family>/de_matrix.m): the mixed factors of A and the entries (variable, row master,
     column master) whose denominators contain them; whether Kira's masters equal the findFactorizedBasis list.
   Part 2 (Kira reduction <work>/results/<family>/kira_DETargets.m, variables d, s, t, w at qq = 1): every target whose
     reduction coefficient has a denominator factor mixing d with s, t, w; the target's sector, r (sum of positive
     indices), s (numerator power), dots, and the masters it multiplies; the r/s/dots range of all targets. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
idx[x_] := Replace[x, {_[_, v_List] :> v, h_Symbol[a__Integer] :> {a}}];   (* GLI["fam", {..}] or fam[..] -> index list *)
sec[v_] := Boole[# > 0] & /@ v;
rsd[v_] := {Total[Select[v, # > 0 &]], -Total[Select[v, # < 0 &]], Total[Select[v, # > 0 &] - 1]};

dm = Get[FileNameJoin[{out, "de_matrix.m"}]];
A = dm["A"]; ms = dm["masters"]; vars = dm["vars"]; nm = Length[ms];
pr["TOOL family ", famName, " masters ", nm, " vars ", vars];
ep = First@Cases[A, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
kinv = Alternatives @@ vars;
denFacs = DeleteDuplicates@Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[A]];
mixed = Select[denFacs, !FreeQ[#, ep] && !FreeQ[#, kinv] &];
pr["TOOL A: mixed factors (", Length[mixed], "):"]; Scan[pr["  ", InputForm[#]] &, mixed];
Do[
  pos = Position[Map[!FreeQ[FactorList[Denominator[#]][[All, 1]], f] &, A, {3}], True];
  pr["TOOL A: factor ", InputForm[f], " in ", Length[pos], " entries; variables ", Union[vars[[pos[[All, 1]]]]],
    "; rows (masters) ", Union[pos[[All, 2]]], "; row sectors ", Union[sec[idx[ms[[#]]]] & /@ pos[[All, 2]]]], {f, mixed}];
pb = FileNameJoin[{out, "preferred_basis.txt"}];
If[FileExistsQ[pb],
  ffb = idx[ToExpression[#]] & /@ Select[ReadList[pb, String], StringContainsQ[#, "["] &];
  pr["TOOL Kira masters == findFactorizedBasis list: ", Sort[ffb] === Sort[idx /@ ms]]];

kf = FileNameJoin[{ffbDir, "results", famName, "kira_DETargets.m"}];
red = Get[kf];
pr["TOOL Kira rules ", Length[red], " from ", kf];
dsym = First@Cases[red, x_Symbol /; SymbolName[x] === "d", Infinity, 1];
kinK = Alternatives @@ (Symbol /@ {"s", "t", "w"});
fam = ToExpression[famName];
pr["TOOL target range r/s/dots (max): ", Max /@ Transpose[rsd /@ (idx /@ red[[All, 1]])]];
bad = {}; mixK = {};
Do[With[{lhs = rl[[1]], rhs = Expand[rl[[2]], _fam]},
    Module[{mis = DeleteDuplicates@Cases[rhs, _fam, Infinity], hit = {}},
      Do[With[{c = Together[Coefficient[rhs, m]]},
          With[{fs = Select[FactorList[Denominator[c]][[All, 1]], !FreeQ[#, dsym] && !FreeQ[#, kinK] &]},
            If[fs =!= {}, AppendTo[hit, idx[m]]; mixK = Union[mixK, fs]]]], {m, mis}];
      If[hit =!= {}, AppendTo[bad, {idx[lhs], hit}]]]], {rl, red}];
pr["TOOL Kira: targets with mixed d-kinematic denominators: ", Length[bad], "; distinct mixed factors: ", Length[mixK]];
Scan[pr["  factor ", InputForm[#]] &, mixK];
Scan[pr["  target ", #[[1]], " sector ", sec[#[[1]]], " r/s/dots ", rsd[#[[1]]], " -> masters ", #[[2]]] &, Take[bad, UpTo[40]]];
pr["TOOL Kira: r/s/dots of the bad targets: ", Tally[rsd[#[[1]]] & /@ bad]];
pr["DONE inspect mixed"];
