# YM-R138br | The diagonal comparison and the earlier local obstruction

## Result

Opus 5.5 accepted the diagonal argument conditional on the finite estimates of YM-R138, and requested clarification of the scope, the numerical record and the apparent conflict with the earlier obstruction.
The author added the derivative calculation to §5 of YM-R138b and lists all 11 arithmetic comparisons below.
For the earlier global construction at fixed \(m\), the larger cost satisfies \(K_j\to\phi(w^{(j/m)^4})\) for each fixed \(j>m\).
For each fixed \(m,w\) in the stated jump window, \(K_{\lceil6m/5\rceil}<0.002\) eventually along that sequence, even when the local first variation is positive.

## Labels

**source-claims** for the mathematical reader's assessment. **conjectured** for the new symbolic consistency calculation under the program's standard for paper proofs. The original diagonal comparison and this subsequent consistency calculation each received a separate Opus 5.5 reading. The comparison table transcribes the earlier rational record. The referee used hand estimates and ran no software.

## Evidence

The original `notes/YM-R138b-diagonal.md` has SHA-256 `1b5eee5e633891e287cce8f347bacbe4c280e1b6adac2c1222e330b57faa1c87`. The Opus 5.5 response has SHA-256 `56b475e846171c3db7aee686176e7f44f413e233801458a4034a58f2a2d43191`. The referee received the original diagonal note and the main entropy note. The global construction was a separate appendix. The referee checked the collision identity and both tangents in (2), normalization in (3), all four mixed boxes in (5), subtraction of the cube, persistence up to the first possible hit in (6), the signed derivative comparison in (7), integer rounding and the two deterministic multiples. The reader did not inspect the source-level Lean realization.

### Requested changes

1. **Hypotheses and trade-off.** Equation (1) depends on the finite one-axis and exchange estimates of YM-R138 §§2–5. The deterministic multiples use its §6 too. The larger admissible starting cost comes with a larger minimum \(m\). The Lean citations identify the Wilson context. This comparison itself is a paper argument.
2. **First variation.** The new display in §5 shows that the formal bound with \(W=w\) has the same derivative at \(t=1\) as the local expression of YM-R138. The actual \(W>w\) adds \(4(H_2(W)-H_2(w))\). For inputs in the jump window above the local threshold, the certified drop comes from the second derivative integrated across the finite jump.
3. **Global construction.** The calculation below resolves the requested consistency test directly for the full family, including the repair terms.
4. **Periods.** The multiple \(4096=2^{12}\) preserves the dyadic period form at sufficiently large exponents. The multiple 23 does not. Both lengths keep the regulator's own coupling and are independent of the intermediate jump count.
5. **Arithmetic.** The table identifies all the recorded enclosures. The explicit integer comparisons for the fixed lengths are separate and now shown in §6.

### Independent reading of the consistency argument

The second Opus 5.5 response, SHA-256 `a8eb83b994c69d81205a68b4c9dbb77aaf9299df3b973973910be06e8f04d1f2`, checked the baseline powers, primary terms, integrality of the corrections, coordinate changes, tuning and jump bound against the global construction. The reader accepted that computation with two omissions in its presentation. The revision gives the definitions, proves the upper bound on \(\phi\), states the order of limits and confines the conclusion to abstract arrays. This reading did not cover the diagonal proof, the arithmetic transcript or the hashes.

### Consistency of the construction

The unnormalized cost is the following linear combination of logs. It contains no entropy term and no division by side or volume.
\[
 K_j(Z)=2\log Z(j,2j,2j,2j)-\log Z(2j,2j,2j,2j).
\]
The contribution of a binary factor with short ratio \(v\ge0\) and long ratio \(v^2\) is
\[
 \phi(v)=2\log(1+v)-\log(1+v^2)
        =\log\left(1+\frac{2v}{1+v^2}\right)\le2v .
\]

Follow `ledger/evidence/YM-R138/global-traces.md` §§2–5, with its own symbols \(a,b,c,l,m,T,G,D,\tau,Q,J\). Fix \(m\ge2\) and \(0<w\le1/4\), with \(T=(2m)^3\). Take \(l>w^{-2}\) sufficiently large for the prescribed rounding, so \(w_l=w-l^{-1/2}>0\). Each array in that sequence has the exact prescribed cost \(K_m=\phi(w)\) after the final tuning. This gives no right to set \(K_j=K_m\) at another side \(j\). Fix any integer \(j>m\), let \(\eta=j/m\), and take \(l\to\infty\) with \(j,m\) fixed.

At the two new points \((j,2j,2j,2j)\) and \((2j,2j,2j,2j)\), all coordinates exceed \(m\). Their volumes are \(mT\eta^4\) and \(2mT\eta^4\), respectively. The following estimates account for every term of the construction.

- **Two baseline powers.** By the choice of \(b\), \((b/a)^T\to w\) and \(\tau=(b/a)^{1/m}\). Thus \(1+\tau^V\) tends to \(1+w^{\eta^4}\) and \(1+w^{2\eta^4}\), respectively.
- **Primary sum (A4).** Fix \(X=x_i>m\), \(Y=V/X\ge1\). Since \(c/a\) is bounded, \(b/a\le1\), \(D(X)=O(l^{X-m})\) and \(a\ge l^{10m}\), the three \(a,b,c\) terms together are
  \[
       O\big((1+l^{X-m})a^{-(X-m)Y/m}\big)=o(1).
  \]
  The \(J\) term is \(O(a^{T-1-V/m})=O(a^{T(1-\eta^4)-1})\). The finite sum therefore vanishes in the limit.
- **Rational corrections (A3) and repeated-side terms (A5).** Their combined mass at the original short point is positive and strictly less than \(l^{-2}\) for the chosen parameters. On the region with all coordinates at least \(m\), the correction sum by itself is an ordinary finite positive trace in every variable. Indeed, in (A3) every exceptional \(r\) is below \(m\), so the coefficient \(kN^{X-r-1}\) in the \(Y\) expansion is integral there. The \(X\) expansion is integral everywhere. In (A5) the two types of axis both have integer expansions. Consequently when enlarging one length from \(x\) to \(x'\ge x\), this sum changes from \(\epsilon\) to at most \(\epsilon^{x'/x}\) by the power norm bound. Starting with \(\epsilon\le l^{-2}<1\), enlarge each coordinate in turn to either new point. The correction sum remains at most \(l^{-2}\) without any new selection of parameters.
- **Final tuning.** The remaining cost tends to zero from above. Since \(\phi\) is continuous and strictly increasing on \([0,1)\) with \(\phi(0)=0\), its small inverse gives \(\sigma^{mT}\to0\). Thus \(1+\sigma^V\to1\) for \(V\ge mT\).

The limiting baseline values are positive. Taking logarithms proves
\[
              \lim_{l\to\infty} K_j=\phi\big(w^{(j/m)^4}\big).
\]
For \(j=\lceil6m/5\rceil\), \((j/m)^4\ge1296/625>2\). In the jump window \(w\le63/2000\), so the limiting cost is bounded by \(2w^2\le 2(63/2000)^2<0.002\). For every fixed \(m,w\) in this window the array at finite \(l\) therefore has \(K_j<0.002\) for all \(l\ge l_0(m,w)\). No uniformity in \(m,w\) is claimed. Each array satisfies (A1) on every axis. This resolves the apparent conflict only within those abstract hypotheses. It yields no conclusion for Wilson arrays.

### Record of the 11 arithmetic comparisons

The record is `ledger/evidence/YM-R138b/diagonal.txt`, SHA-256 `c6b33006e1c6fcb095bb7d170f7d5e4314bbf63ed0d71a6219e3e4a09863cddb`. The script `ledger/evidence/YM-R138b/diagonal.py` has SHA-256 `e2509ceee860138ba8c84edc55e3595eb165073cf79e06904335224881caa71e`. To inspect the exact definitions from the plan folder run the following read-only commands.

```sh
sha256sum ledger/evidence/YM-R138b/diagonal.py ledger/evidence/YM-R138b/diagonal.txt
sed -n '33,75p' ledger/evidence/YM-R138b/diagonal.py
cat ledger/evidence/YM-R138b/diagonal.txt
```

Use the symbols of YM-R138b §§4–5 here, independently of the appendix above. Let \(e=495/1000\), \(f=16/1000\), \(p=(1+(32u-1)/5)/2\) and \(\widehat B=2\log(1+up)-r\log(1+u^2)\). The tangent gives \(u^{1/5}\le p\), so \(\widehat B\) majorizes \(B_r(u)\). Each interval in the last two columns is in units of \(10^{-9}\). Order and names match the script.

| Check | Strictly positive expression | Log series | Convex integral |
|---|---|---:|---:|
| 1. left cost | \(591/10000-\phi(a)\) | [881990, 881991] | [881990, 881991] |
| 2. right cost | \(\phi(u)-61/1000\) | [36349, 36350] | [36349, 36350] |
| 3. step control | \(A-3b(W)(1+1/M)\) | [6041915, 6041916] | [6041885, 6041931] |
| 4. shift | \(A-L(u)\) | [52232266, 52232267] | [52231971, 52232415] |
| 5. mixed control | \(\log(W/u)-(R-1)(A-L(u))-3b(W)/M\) | [5084864, 5084865] | [5084834, 5084924] |
| 6. period length | \(9/2-R^8\) | [198433128, 198433129] | [198433128, 198433129] |
| 7. fifth power | \(a-e^5\) | [281560, 281561] | [281560, 281561] |
| 8. tangent | \(f-up\) | [224800, 224800] | [224800, 224800] |
| 9. derivative | \(2r^4(e/(1+f)-u)-2(1-a)/(1+a)\) | [6403487, 6403488] | [6403487, 6403488] |
| 10. jump margin | \(\phi(u)-R^3\widehat B-(R^4-1)H_2(W)-1/4000\) | [78835, 78836] | [78835, 78837] |
| 11. eight jumps | \(591/10000-(61/1000-8/4000)\) | [100000, 100000] | [100000, 100000] |

The hand estimates \(q^{-5}>170/169\), \(q^{-910}>27/10\) and \(27/10>450/169\) in §6 are outside this count. The \(78835/10^9\) lower endpoint concerns **additional** slack above \(1/4000\). Thus the underlying guaranteed drop is at least \(328835/10^9\). The referee's table gives a different rough total in one cell. The exact enclosures and the separately displayed hand estimate for the slack agree on the sign.

### Independent arithmetic implementation

The companion packet `notes/YM-R138d-exact-review.md` records an Opus 5.5 implementation based on the manuscript and design. The manuscript disclosed the anticipated slack. This was independent code with the prediction visible. The earlier source and output were withheld. The public transcript `ledger/evidence/YM-R138d/third.txt` has SHA-256 `346b9647230165237a820125f0e487c9e9670f39af414079f5d0f42d34d174ef`. It reports 91 successful checks, including both reciprocal powers for the fixed multiples. The enclosure for comparison 10 has lower endpoint \(788358888619/10^{16}\).

From the companion plan folder the author ran `python3 -I -B ledger/evidence/YM-R138d/compare.py`. The static result, `PASS 11 positive margins contained in both author enclosures`, concerns the recorded values alone. This independent arithmetic implementation and the mathematical referee's report are distinct pieces of evidence.

## Not done / not checked

The two original enclosures share their formula assembly. The mathematical referee's hand estimates do not count as a separate-family numerical replay. No new lattice data, formal certificate, or physical starting bound is provided.

## Resume here

Any use of the threshold should state its minimum side and note that the fixed multiples are consequences for a given regulator, without a new estimate of its initial cost.
