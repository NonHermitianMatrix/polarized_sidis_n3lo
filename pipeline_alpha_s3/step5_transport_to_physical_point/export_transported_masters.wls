(* x341_export (2026-12-17, notes item 244(ah)): the transported masters of every family as text, for the cross-family comparison of
   the same integrals (x341_cross.py).  Per family the transport file is picked as in x206g_sum (tag v240, F21 and F37 forced _sl); one
   line per frame master: family | suffix | file | position | index vector | order:Re f ... (orders up to eps^1) | max |Im f| | lowest precision.
   usage: export_transported_masters.wls k n   (families number k, k+n, k+2n, ... of the sorted list) *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/"; $MaxExtraPrecision = 4000;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; k0 = ToExpression[args[[1]]]; nch = ToExpression[args[[2]]];
fams = SortBy[StringReplace[FileNameTake /@ Join[FileNames["F*_sl_disc.m", odir <> "Kfam"], FileNames["P*_sl_disc.m", odir <> "Kfam"]], "_sl_disc.m" -> ""], {StringTake[#, 1], ToExpression[StringDrop[#, 1]]} &];
slF = {"F21", "F37"}; tag = "v240";
pick[F_] := Module[{f = If[! MemberQ[slF, F] && FileExistsQ[odir <> "Kfam/" <> F <> "_sl_nb.m"], odir <> "Kfam/" <> F <> "_slnb_tr200.m", odir <> "Kfam/" <> F <> "_sl_tr200.m"]},
   Which[! FileExistsQ[f], None, FileExistsQ[f <> "." <> tag], f <> "." <> tag, True, f]];
CreateDirectory[odir <> "logs_x01/x341"];
Do[Module[{F = fams[[q]], file, suf, S, ms, tr, res, o0, st},
   file = pick[F];
   If[file === None, Print[F, ": no transport file"],
    suf = If[StringContainsQ[file, "_slnb_"], "_slnb", "_sl"];
    S = Get[odir <> "Kfam/" <> F <> suf <> "_gframe.m"]["S"];
    ms = (List @@ #) & /@ Get[odir <> "Kfam/" <> F <> "_sl_b0.m"]["Masters"][[S]];
    tr = Get[file]; res = tr["res"][1/3]; o0 = tr["kmin"] + tr["shift"] - res["pT"];
    If[Length[res["f"]] =!= Length[ms], Print[F, ": ", Length[res["f"]], " transported masters, ", Length[ms], " in the frame"],
     st = OpenWrite[odir <> "logs_x01/x341/" <> F <> ".txt"];
     Do[With[{fl = res["f"][[i]]},
       WriteString[st, F, "|", suf, "|", FileNameTake[file], "|", i, "|", StringRiffle[ToString /@ ms[[i]], ","], "|",
        StringRiffle[Table[ToString[o0 + j - 1] <> ":" <> ToString[CForm[N[Re[fl[[j]]], 22]]], {j, Min[Length[fl], 2 - o0]}], " "], "|",
        ToString[CForm[N[Max[Abs[Im[fl[[1 ;; Min[Length[fl], 2 - o0]]]]]], 3]]], "|", ToString[Round[Min[Precision /@ DeleteCases[fl[[1 ;; Min[Length[fl], 1 - o0]]], _?(# == 0 &)] /. Infinity -> 999], 0.1]], "\n"]], {i, Length[ms]}];
     Close[st]; Print[F, " ", suf, " ", FileNameTake[file], ": ", Length[ms], " masters from eps^", o0]]]], {q, k0, Length[fams], nch}];
Print["done"];
