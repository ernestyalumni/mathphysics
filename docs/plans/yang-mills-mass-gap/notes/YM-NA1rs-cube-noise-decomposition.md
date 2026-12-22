# YM-NA1rs. Sealed-pilot offline variance decomposition result

## Result

An offline decomposition of the sealed t20 pilot found that the
within-configuration contribution estimate B/C exceeds the
effective total N s_25^2 for both primary broad quantities.
The fitted outer coefficients A_raw are -66.19422 for L and
-279.85879 for the signed gap G. The preregistered planning floor
sets A_planning to zero, giving a fitted G planning cube-noise
share of 1.0. This is an uncertain subtraction of finite-sample
variance estimates. It selects C=32 for the proposed t40 screen
under the frozen rule; the estimate is not a physical proof of
zero outer variance or a guaranteed SE improvement.

## Labels

- **Verified computation:** two independently frozen full
  raw-schema implementations agree on every decomposition field.
- **Empirical:** effective variance coefficients, within-cube
  sample variances, and 12/25-block SE diagnostics.
- **Design only:** selected C32 for the proposed t40 screen,
  whose acquisition remains subject to its own registration.

## Evidence

Primary schema, formula and source were frozen in
aad770ad67ccbf3c8bd1f2d2ed0a802d206353b3 before calculation. The
separate independent reader was frozen twice, first for arithmetic,
then for conformity with the primary schema (before either
reader's execution). Its source SHA-256 is
ccc44509ae2741a97cbaf22899aa08c2c6fba0bd28d4cb92d656b1bfc8bb6335.
The PI holds the independent source commit pins and sealed replay.

Both implementations used all 300 configurations and 8 cube
draws of the previously sealed raw pilot, with each draw kept
separate even for duplicate corners. The unbiased within-
configuration variance divisor was C-1=7. Each configuration's
cube average was then used exactly once in the contiguous
12- and 25-block jackknives. The primary ran

    python3 -B decompose.py pilot.txt

in 0.94 s, peak RSS 20,900 KiB, under a bounded nice-19 CPU claim
with a fresh ym-mon sample. Claim was released at exit. No GPU
was used and no new field was sampled. The 24 historical L,G
mean and 25-block SE values from the producer pilot readout
matched the new computation, maximum scaled discrepancy
1.1102230246251565e-16.

The PI compared the two full decomposition JSONs recursively:
identical key sets, metadata and decisions, all 140 numeric
fields agreeing with maximum scaled difference
1.509903313490213e-14 at the preregistered 1e-9 threshold.
Both selected C32 before any new acquisition.

### Primary broad result

| Quantity | L | G |
|---|---:|---:|
| Mean | 10.1321699343 | 1.8664069129 |
| B | 1998.8608804 | 6368.2573203 |
| s_12 | 0.9040531408 | 1.2502992152 |
| s_25 | 0.7824393207 | 1.3117080157 |
| N s_25^2 | 183.6633872 | 516.1733756 |
| B/C | 249.8576100 | 796.0321650 |
| A_raw | -66.1942229 | -279.8587895 |
| A_planning | 0 | 0 |
| Raw cube share | 1.3604106 | 1.5421798 |
| Planning cube share | 1 | 1 |
| s_12 / s_25 | 1.1554291 | 0.9531841 |

Both primary ratios s_12/s_25 are below the registered 1.5
diagnostic flag. The cost proxy t40 C32/C8 is
44,974,080/36,372,480 = 1.2364864865, below 1.6.
With the fitted G planning share at least 0.5, the fixed
screen selection rule gives C=32. The negative raw coefficients
of A are retained in full. Flooring A changes only the
planning calculation. Its implication for uncertainty is
handled by the independently declared no-cube-improvement
sensitivity case.

### All component diagnostics

| Component | B_L | A_raw,L | B_G | A_raw,G |
|---|---:|---:|---:|---:|
| Center | 99.25255 | 1.77920 | 304.61197 | -5.35902 |
| Broad | 1998.86088 | -66.19422 | 6368.25732 | -279.85879 |
| Half wave 0 | 56.34794 | -0.13782 | 165.88735 | -8.21686 |
| Half wave 1 | 35.69812 | -0.84645 | 314.07159 | -9.12867 |
| Half wave 2 | 54.15787 | 2.80092 | 153.22905 | -3.72481 |
| Half wave 3 | 41.11009 | 0.03239 | 137.58501 | -3.04026 |

The raw signed gap and the coefficients were never truncated.
The primary JSON contains all 12 rows, the raw and planning
shares (including values above 1), both SEs, and the decision.

Raw pilot SHA-256
911b2377876ffaac0119feea2c8cbde1e22f72ca520cc2e72cc5656affce39b3.
Primary decomposition JSON SHA-256
fbad58fe3569376bfeee707e906ac3c1868ffe692a7d3fda613a073624b3f709.
External readout, timing, data seal, provenance, and metadata checks
are retained with a separate verified manifest, preserving the
original pilot manifest.

## Not done / not checked

The fitted variance decomposition uses one 300-configuration
pilot and finite-block errors. It supplies no estimate of a
true coverage probability or precise outer variance. A t40
screen has not yet been acquired. The NA1rs primary result
remains UNRESOLVED.

## Resume here

Register the selected t40 screen (600 configurations, C=32)
with a fresh seed pair, same fixed broad observable and cap,
then submit it for PI review. Use the screen's own coefficients
and 12/25-block diagnostic for prospective confirmation planning.
