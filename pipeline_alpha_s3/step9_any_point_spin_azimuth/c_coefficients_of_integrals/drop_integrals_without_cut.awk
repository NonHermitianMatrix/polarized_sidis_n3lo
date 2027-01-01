# drop_integrals_without_cut.awk: Removes integrals without a cut from a list of equations.
# drop_integrals_without_cut.awk (2026-12-24) = y88_cut.awk with -v fam=<family>: only lines <family>[..] are tested, every other line (AMP[..] of the
# amplitude equations) is kept.
# y88_cut.awk (2026-12-24): an IBP system in Kira's text form (blocks of lines <family>[i1,..,i9]*(coefficient), blank line between
# equations) with the cut imposed: a term whose integral has no cut set among its positive lines is dropped (the integral vanishes on
# the cut), an equation without a term left is dropped.  -v cuts="368 245 .." = the cut sets of the family (digits = line numbers,
# logs_x01/family_lists/cut_sets.txt).  Counts go to the file given by -v stat=<file>.
BEGIN { FS = "[][]"; n = split(cuts, cs, " ") }
/^[ \t]*$/ { if (kept) { printf "\n"; eq++ } else if (seen) drop++; kept = 0; seen = 0; next }
{ seen = 1; if (fam != "" && substr($0, 1, length(fam) + 1) != fam "[") { print; kept = 1; next }
  split($2, a, ","); ok = 0
  for (i = 1; i <= n && !ok; i++) { ok = 1; m = length(cs[i]); for (j = 1; j <= m; j++) if (a[substr(cs[i], j, 1)] + 0 <= 0) { ok = 0; break } }
  if (ok) { print; kept = 1; tk++ } else td++ }
END { if (kept) { printf "\n"; eq++ } else if (seen) drop++
  if (stat != "") printf "cut sets %s: equations kept %d, dropped %d; terms kept %d, dropped %d\n", cuts, eq, drop, tk, td > stat }
