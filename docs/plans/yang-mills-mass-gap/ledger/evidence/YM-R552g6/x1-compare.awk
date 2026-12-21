# compares engine 1 (MAIN, ZERO) and engine 2 (MAIN2, ZERO2) lines: Ritz values, brackets, verdicts
function val(s,   a) { split(s, a, "="); return a[2] }
BEGIN { FS = "\t" }
FNR == 1 { fileno++ }
/^(MAIN|ZERO|MAIN2|ZERO2)\t/ {
  key = $2 " " $3 " " $5
  ritz = val($9); lb = val($12); ub1 = val($13); ub2 = val($14)
  ub = (ub1 < ub2) ? ub1 : ub2
  if ($1 == "MAIN" || $1 == "ZERO") { r1[key] = ritz; l1[key] = lb; u1[key] = ub }
  else { r2[key] = ritz; l2[key] = lb; u2[key] = ub }
}
END {
  n = 0; bad = 0; maxd = 0
  for (k in r1) {
    if (!(k in r2)) { print "MISSING in engine 2:", k; bad++; continue }
    d = r1[k] - r2[k]; if (d < 0) d = -d
    if (d > maxd) maxd = d
    overlap = (l1[k] <= u2[k] + 1e-12) && (l2[k] <= u1[k] + 1e-12)
    ok = (d < 1e-9) && overlap
    n++
    if (!ok) { bad++; print "DISAGREE", k, r1[k], r2[k] }
  }
  printf "X1 cross-check: %d cases compared, max |ritz1 - ritz2| = %.2e, %d disagreements\n", n, maxd, bad
}
