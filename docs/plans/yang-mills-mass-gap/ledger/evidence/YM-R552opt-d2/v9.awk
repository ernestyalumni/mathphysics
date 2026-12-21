function val(s,   t) { t = s; sub(/^[^=]*=/, "", t); return t + 0 }
# input 1: D1 grid; input 2: A7 output; input 3: my grid
FILENAME == ARGV[1] && $1 == "GRID" && $2 == "r=4" {
  ml = val($3); d1lb[ml] = val($9); d1ub[ml] = val($8); d1th[ml] = val($7)
}
FILENAME == ARGV[2] && $1 == "A7" && $4 ~ /^s=/ {
  ml = val($2); n = val($3); s = val($4); a7[ml "," n "," s] = val($6)
}
FILENAME == ARGV[3] && $1 == "CASE" {
  kind = $2; n = $3; ml = $6 + 0
  if (kind == "C4" && n == 2) { mylb[ml] = $8; myub[ml] = $9 }
  if (kind ~ /^P[1-4]$/ && $4 == int(n / 2)) { s = substr(kind, 2, 1); my[ml "," n "," s] = ($8 + $9) / 2; myw[ml "," n "," s] = $9 - $8 }
}
END {
  print "V9a: cube g_4 at n = 2, h = 1 (D1 certified bracket vs this program's bracket)"
  for (i = 1; i <= 3; i++) {
    ml = (i == 1 ? 0 : (i == 2 ? 4 : 8))
    inside = (mylb[ml] >= d1lb[ml] && myub[ml] <= d1ub[ml] + 1e-9) ? "inside D1 bracket" : "OUTSIDE"
    printf "  ml=%d D1 [%.10f, %.10f] (Ritz %.12f)  mine [%.12f, %.12f]  %s; |mine mid - D1 Ritz| = %.1e\n", ml, d1lb[ml], d1ub[ml], d1th[ml], mylb[ml], myub[ml], inside, ((mylb[ml] + myub[ml]) / 2 - d1th[ml] < 0 ? -((mylb[ml] + myub[ml]) / 2 - d1th[ml]) : (mylb[ml] + myub[ml]) / 2 - d1th[ml])
  }
  print "V9b: pair gates g = 1 - delta_s (R552opt A7 Lanczos values vs this program), differences"
  worst = 0
  for (k in a7) {
    if (k in my) {
      d = a7[k] - my[k]; if (d < 0) d = -d
      if (d > worst) worst = d
      cnt++
      printf "  ml,n,s = %s: A7 %.10f mine %.10f diff %.1e\n", k, a7[k], my[k], d
    }
  }
  printf "  %d values compared, largest difference %.2e\n", cnt, worst
}
