(* s02_toolchain_check: tool self-tests and the FORM-vs-FeynCalc cross-check.
   Args: tools dir, sources dir. Prints GATE/TOOL lines; ALLCHECKS PASS when hard gates pass. *)
$HistoryLength = 0;
{tdir, sdir} = Rest[$ScriptCommandLine][[;; 2]];
gate[name_, ok_] := (Print["GATE ", name, If[TrueQ[ok], " PASS", " FAIL"]]; TrueQ[ok]);
hard = {};

(* FORM: D-dimensional trace, read back into Mathematica *)
formIn = "Symbols D;\nDimension D;\nVectors p,q,r,s;\nIndices mu,nu;\n" <>
  "Local T = g_(1,mu,p,nu,q,mu,r,nu,s);\ntracen,1;\nFormat Mathematica;\nPrint;\n.end\n";
dir = CreateDirectory[];
Export[FileNameJoin[{dir, "t.frm"}], formIn, "Text"];
formOut = RunProcess[{FileNameJoin[{tdir, "form", "bin", "form"}], "-q", "t.frm"}, ProcessDirectory -> dir];
formStr = First[StringCases[StringReplace[formOut["StandardOutput"], {"\n" -> " ", "\\" -> ""}],
   "T =" ~~ Shortest[x__] ~~ ";" :> x], "$Failed"];
formExpr = ToExpression[StringReplace[formStr, RegularExpression["([pqrs])\\.([pqrs])"] -> "sp[$1,$2]"]];
Print["TOOL form exit=", formOut["ExitCode"], " leaves=", LeafCount[formExpr]];

(* FeynCalc: same trace *)
$FeynCalcStartupMessages = False;
Needs["FeynCalc`"];
fc = DiracTrace[GAD[mu].GSD[p].GAD[nu].GSD[q].GAD[mu].GSD[r].GAD[nu].GSD[s], DiracTraceEvaluate -> True] // Contract // Expand;
fcExpr = fc /. Pair[Momentum[a_, D], Momentum[b_, D]] :> sp @@ Sort[{a, b}] /. sp[a_, b_] :> sp @@ Sort[{a, b}];
formExpr = formExpr /. sp[a_, b_] :> sp @@ Sort[{a, b}];
Print["TOOL feyncalc version=", $FeynCalcVersion];
AppendTo[hard, gate["form_vs_feyncalc_trace", formOut["ExitCode"] === 0 && FreeQ[formExpr, $Failed] &&
   Simplify[Expand[formExpr - fcExpr]] === 0 && !FreeQ[formExpr, D]]];

(* SubTropica *)
st = Quiet@Check[PacletInstall[File[FileNameJoin[{sdir, "SubTropica-1.2.16.paclet"}]], ForceVersionInstall -> True], $Failed];
Quiet@Check[Needs["SubTropica`"], $Failed];
stOK = MemberQ[$Packages, "SubTropica`"];
Print["TOOL subtropica paclet=", If[st === $Failed, "FAILED", st["Version"]]];
AppendTo[hard, gate["subtropica_load", stOK]];
hf = Quiet@Check[PacletInstall[File[FileNameJoin[{sdir, "HyperFLINT-1.2.16.paclet"}]], ForceVersionInstall -> True], $Failed];
Print["TOOL hyperflint paclet=", If[hf === $Failed, "FAILED (optional)", hf["Version"]]];

(* PolyLogTools and AMFlow: reported, not yet blocking (needed from Block R) *)
plt = Quiet@Check[Needs["PolyLogTools`"]; MemberQ[$Packages, "PolyLogTools`"], False];
Print["TOOL polylogtools load=", plt];
amf = FileExistsQ[FileNameJoin[{$UserBaseDirectory, "Applications", "amflow", "AMFlow.m"}]];
Print["TOOL amflow files=", amf];
Print["TOOL mathematica version=", $Version];
If[And @@ hard, Print["ALLCHECKS PASS"], Print["ALLCHECKS FAIL"]];
