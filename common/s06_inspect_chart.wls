(* s06 diagnostic (R36): are the denominators of the diagonal blocks left for CANONICA (lee.m "failed") nonlinear only
   because of the chart (s, t, u)? For every irreducible denominator factor of those blocks (from assemble.m):
   (1) its form in the original variables (u^2 -> radicand of eps0.m "change"; factors with odd powers of u are odd
   letters and stay as they are), (2) its degree in t after s -> p - t (chart (p, t, u), p = s + t), (3) the same for
   the other two linear charts tried here: s -> p - t with u -> v + p, and the original s, t, u.
   Prints, per chart, the number of factors linear in its first variable (Rookie needs all of a block linear in it).
   Run: FAMILY=<family> [S06_SUB=<sub>] math -script common/s06_inspect_chart.wls   Output: <out>/inspect_chart.txt *)
$HistoryLength = 0;
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
An = Get[FileNameJoin[{out, "assemble.m"}]]["A"]; e0 = Get[FileNameJoin[{out, "eps0.m"}]]; vars = e0["vars"];
can = Get[FileNameJoin[{out, "lee.m"}]]["failed"];
{s, t} = Symbol /@ {"s", "t"}; u = vars[[3]]; p = Symbol["p"]; v = Symbol["v"];
f = OpenWrite[FileNameJoin[{out, "inspect_chart.txt"}], PageWidth -> 300]; w2[x__] := (WriteString[f, x, "\n"]; Flush[f]);
w2["family ", famName, "; variables ", ToString[vars], "; change (eps0.m) ", ToString[InputForm[e0["change"]]]];
rad = Cases[e0["change"], (Rule | Equal)[_, r_] /; !FreeQ[r, Symbol["w"]] :> r, {0, Infinity}];
w2["candidate rules containing w: ", ToString[InputForm[rad]]];
Do[Module[{dens = DeleteDuplicates@Select[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[An[[All, ii, ii]]]], !FreeQ[#, Alternatives @@ vars] && FreeQ[#, Symbol["ep"]] &],
     lin1, lin2, lin3},
    w2["\n==== block ", ToString[ii]];
    Do[w2["  ", ToString[InputForm[d]], "  | original vars: ", ToString[InputForm[Factor[d /. e0["change"]]]],
        "  | deg t in (p,t,u): ", Exponent[Expand[d /. s -> p - t], t], "  | deg t in (p,t,v=u-p): ", Exponent[Expand[d /. {s -> p - t, u -> v + p}], t]], {d, dens}];
    lin1 = Count[dens, d_ /; Exponent[d, s] <= 1];
    lin2 = Count[dens, d_ /; Exponent[Expand[d /. s -> p - t], t] <= 1];
    lin3 = Count[dens, d_ /; Exponent[Expand[d /. {s -> p - t, u -> v + p}], t] <= 1];
    w2["  linear factors of ", Length[dens], ": in s (s,t,u) ", lin1, "; in t (p,t,u) ", lin2, "; in t (p,t,v) ", lin3]], {ii, can}];
Close[f]; WriteString["stdout", "DONE inspect chart\n"];
