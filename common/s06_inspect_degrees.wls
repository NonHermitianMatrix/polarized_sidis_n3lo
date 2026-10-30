(* s06 diagnostic: polynomial degrees that set the FireFly cost, for (a) Kira's reduction coefficients of the DE targets
   and (b) the DE matrix entries built from them (Kira basis, de_matrix_kira.m if present, else de_matrix.m).
   FireFly's number of black-box probes grows with the degrees of the functions it reconstructs, so this decides whether
   reconstructing A directly (one linear combination per derivative) can be cheaper than reducing every target.
   Run: FAMILY=<family> math -script common/s06_inspect_degrees.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
deg[e_, vs_] := Module[{x}, {Exponent[Expand[Numerator[e] /. Thread[vs -> x vs]], x],
    Exponent[Expand[Denominator[e] /. Thread[vs -> x vs]], x]}];     (* total degrees in vs of numerator / denominator *)
stats[name_, fs_, kin_, epv_] := Module[{tk, te},
   tk = deg[#, kin] & /@ fs; te = {Exponent[Numerator[#], epv], Exponent[Denominator[#], epv]} & /@ fs;
   pr["TOOL ", name, ": functions ", Length[fs], "; total degree in kinematics num/den max ", Max /@ Transpose[tk],
     " mean ", N[Mean /@ Transpose[tk], 3], "; degree in ", epv, " num/den max ", Max /@ Transpose[te],
     "; distinct denominators ", Length[DeleteDuplicates[Denominator /@ fs]]]];
red = Get[FileNameJoin[{ffbDir, "results", famName, "kira_DETargets.m"}]];
fam = ToExpression[famName];
dsym = First@Cases[red, x_Symbol /; SymbolName[x] === "d", Infinity, 1];
kinK = Symbol /@ {"s", "t", "w"};
coefs = Flatten@Table[With[{rhs = Expand[rl[[2]], _fam]},
     Together[Coefficient[rhs, #]] & /@ DeleteDuplicates@Cases[rhs, _fam, Infinity]], {rl, red}];
stats["Kira coefficients", DeleteCases[coefs, 0], kinK, dsym];
f = FileNameJoin[{out, "de_matrix_kira.m"}]; If[!FileExistsQ[f], f = FileNameJoin[{out, "de_matrix.m"}]];
dm = Get[f]; A = dm["A"];
ep = First@Cases[A, x_Symbol /; SymbolName[x] === "ep", Infinity, 1];
stats["DE matrix entries (" <> FileNameTake[f] <> ")", DeleteCases[Flatten[A], 0], dm["vars"], ep];
pr["DONE inspect degrees"];
