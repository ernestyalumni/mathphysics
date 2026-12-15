# YM-R454. Earlier-period interpolation with directed trace errors

The exact electric-character reader on x86-64 and an independent Opus
5.5 configuration-quotient reader on ARM64 agreed byte for byte on all
160 registered period and sector moments. Their sources and reducer
were frozen at `81f8758d` before the run. The SHA-256 of either
canonical input is
`01ed3a83ea8822024bb861afc69ee0086f37269c17689c994406c908ea1049fb`.
The directed report hash is
`9a97bbff2be28658bfb5f3adc7077afaa0d02c08dcbac1d2dd0a2985b7d10415`.
Both programs exited successfully. The constant gauge fixture gave
purity one at zero uncertainty. The separate finite-spectrum fixture
with a flat positive spectrum within each occupied sector attained the
exact purity \\(61/116\\) after resolving sectors.

For source periods \\(s=1,2,3\\) at \\(t=4\\), the sector-resolved lower
endpoints increased strictly at zero input uncertainty in all three
nonconstant fixtures. The directed endpoints below are abbreviated.

| Fixture | \\(s=1\\) | \\(s=2\\) | \\(s=3\\) | Exact purity, approximately |
|---|---:|---:|---:|---:|
| A | 0.98968588 | 0.99980746 | 0.99986614 | 0.99986659 |
| B | 0.65236115 | 0.75995887 | 0.77176455 | 0.77364310 |
| C | 0.22365011 | 0.24436522 | 0.24553774 | 0.24562549 |
| Z | 1 | 1 | 1 | 1 |

The registered strict-improvement prediction passed. With one percent
multiplicative uncertainty the sector-resolved period order becomes
\(1>2>3\) for A and Z, and \\(2>3>1\\) for B and C. At five
percent it is \\(1>2>3\\) for A and Z and \\(2>1>3\\) for B and C.
The latest source period carries the largest error exponent. In A at
one percent, the selected lower endpoint of 0.96040926 comes from
the R449 collision bound and falls below the \\(e^{-1/45}\\)
certification threshold. This is a loss of certification under the
prescribed input error and leaves the exact fixture value available.

Use the largest directed endpoint across all registered periods,
groupings, and collision when the inputs have verified enclosures.
These controls use a collapsed spatial \\(\mathbb Z_2\\) model. The
design, exact canonical stream, and full directed comparison are in
`ledger/evidence/YM-R454/`.
