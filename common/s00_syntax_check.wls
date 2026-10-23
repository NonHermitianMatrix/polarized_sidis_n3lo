(* s00_syntax_check: pre-submission check of a Wolfram script (rule R38). Usage:
   SQ_FILE=/abs/path/script.wls math -script common/s00_syntax_check.wls
   Prints SyntaxQ of the whole file and every assignment or definition that targets a protected (built-in) symbol,
   e.g. {Ta, Tr} = ... or N[x_] := ..., which SyntaxQ alone does not catch. *)
src = Import[Environment["SQ_FILE"], "Text"];
ok = SyntaxQ[src];
WriteString["stdout", "SyntaxQ whole file: ", ok, "\n"];
If[ok,
  held = ToExpression[src, InputForm, HoldComplete];
  targets = Join[Cases[held, HoldPattern[(Set | SetDelayed)[s_Symbol, _]] :> HoldComplete[s], Infinity],
    Cases[held, HoldPattern[Set[l_List, _]] :> Sequence @@ (HoldComplete /@ Cases[Unevaluated[l], _Symbol, {1}, Heads -> False]), Infinity],
    Cases[held, HoldPattern[(Set | SetDelayed)[h_Symbol[___], _]] /; !MemberQ[{List, Part}, h] :> HoldComplete[h], Infinity]];
  prot = Select[DeleteDuplicates[targets], MemberQ[Attributes @@ #, Protected] &];
  WriteString["stdout", "Assignments to protected symbols: ", If[prot === {}, "none", ToString[ReleaseHold /@ (HoldForm @@@ prot)]], "\n"]];
