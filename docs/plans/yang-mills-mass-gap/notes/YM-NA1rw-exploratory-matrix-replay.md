# YM-NA1rw. Exploratory six-feature spectral replay

## Result

The frozen exploratory matrix reducer replayed the sealed
NA1rv confirmation without additional field acquisition.
The six-feature sample covariance has full numerical rank.
The relative gap pencil (G,L) has largest empirical eigenvalue
0.0782284 +/- 0.0300108. The minimum eigenvalue of the
(0.10 L-G,Gamma) pencil is positive at its point estimate
(0.00984172), but its three-jackknife-error margin is
-0.03066044. The exploratory whole-span matrix diagnostic
is therefore **unresolved**, despite the positive point-wise
matrix margin. The previously preregistered scalar broad
confirmation remains EMPIRICALLY NARROW under its own criterion.

## Labels

- **Verified computation:** both frozen synthetic fixture
  suites and the independently compared raw replay.
- **Empirical exploratory:** covariance rank, ordered generalized
  spectra, signed gap, fixed-coordinate or mixed-direction
  statistics, delete-block eigenvalue standard errors.
- **Derived, conditional:** exact Loewner expectation bracket
  under the hypotheses of the matrix paper design.

## Evidence

The paper design and replay contract were frozen at
936afdeda33307a9e17d8d281b3ed2fe43d885f2 and
5d984e1551ecbc574edf67b65cebdccb0116ae3f. Primary source
50b3bafc5dc9b421af61043f595d8fea0ecfdfb3 passed its five
synthetic control groups before replay, documented at
2a2ce8305dd286d215cfaafb7a022c49f99b8790. The independent
reader's synthetic controls A–G passed before any vector
cross-moment access. The PI then authorized exactly one
exploratory replay using the sealed NA1rv scalar confirmation
recorded at 248f1046601c1cfed0add0d27007c8731ba4a2ed.

Input SHA-256
02048a9ead49ee0228db8e9f9a28c654bc9de45c17084c77157ede39b869ac8d,
N=1775 outer configurations and C=64 cube draws, six
features at the sole registered flow step 5. Primary command:

    python3 -B matrix_reduce.py --raw SEALED_CONFIRMATION

Primary parser reused the frozen scalar schema validation and
confirmed the SHA both before and after reading. It computed
all 36 fixed coefficient-direction products directly, and
checked them against the matrix quadratic forms both at the
point estimates and at all block-derived errors; all six
axes agreed with the frozen scalar reducer. It mirrors
symmetric matrix entries and preserves the signed upper
products and paired gap. The exploratory replay used
25 contiguous blocks as registered.

One nice-19 CPU, fresh ym-mon sample, no GPU, 512 MiB address
cap, and bounded 180 s runtime. Actual primary time 24.70 s,
peak RSS 48,224 KiB, exit 0. CPU claim released. The in-run
filesystem load was advisory and the job completed within
its cap. Output sealed before comparison, SHA-256
1fdba7cbc02a5ada4a69110ea681cbcb447160a3a53626640b3e34fa0f8fe258.
Both readers' source freezes and exact synthetic checks
preceded physical replay.

The independent Householder/shifted-QR implementation sealed JSON SHA-256 664625cfe7da95b1a432f13280c5c227956b968570f3bcf7a85fb250055b879c before comparison. The independent comparison checked exact metadata, keys, dimensions, direction names, flags, nulls and matrix/SE symmetry. All 1,388 numeric fields agreed within the frozen 1e-9 scaled tolerance, maximum scaled difference 4.719e-14 at the broad-direction variance SE. All 108 scalar-axis estimates and errors also agreed with the earlier frozen scalar confirmation JSON, maximum scaled difference 5.041e-14. No discrepancy.

### Empirical covariance and pencils

The centered outer sample covariance Gamma_hat has ascending
eigenvalues

    0.69864405, 2.69774884, 2.86201702,
    2.89543826, 3.09296205, 23.41997947.

Rank threshold 2.34199795e-9, retained rank 6, condition number
33.52205. Full-span whitening maximum absolute identity error
3.58240049e-15; all 25 delete-block metrics defined. All
pencils use the same empirical covariance metric.

| Index | L | U | Signed G | D (old) | 0.10 L-G |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.39581 +/- .01611 | 0.40409 +/- .01322 | -0.02769 +/- .04002 | 0.39991 +/- .01501 | 0.00984 +/- .01350 |
| 2 | 0.45858 +/- .01805 | 0.46333 +/- .02223 | -0.01831 +/- .01027 | 0.46226 +/- .01833 | 0.03106 +/- .00918 |
| 3 | 0.46609 +/- .01509 | 0.48551 +/- .01608 | 0.00109 +/- .01170 | 0.46948 +/- .01552 | 0.03205 +/- .01190 |
| 4 | 0.48300 +/- .02628 | 0.48764 +/- .01767 | 0.01197 +/- .01125 | 0.48301 +/- .01825 | 0.04549 +/- .01193 |
| 5 | 0.51921 +/- .02446 | 0.52228 +/- .02328 | 0.01796 +/- .01141 | 0.51147 +/- .02192 | 0.06882 +/- .01280 |
| 6 | 0.81237 +/- .06134 | 0.79316 +/- .06289 | 0.03591 +/- .01385 | 0.82570 +/- .05628 | 0.10530 +/- .04762 |

Columns are separately sorted eigenvalues, not matched
eigenvectors or a per-row subtraction. All standard errors
are empirical delete-block errors of the ordered eigenvalues.

The matrix point estimates retain the two negative eigenvalues
of the signed G pencil. Its minimum eigenvalue plus three
errors is 0.09238396, so the registered descriptive
negative-gap-review flag is false. For the matrix point margin,

    min eig(L,Gamma) - 3 s_min = 0.3474856967 > 0,
    min eig(0.10 L-G,Gamma) - 3 s_min = -0.0306604401 < 0.

Hence the primary descriptive positive-lower flag is true and
the whole-span nonnegative-margin flag is false. The relative
gap maximum 0.0782284314 is below 0.10 at the point estimate,
with empirical error 0.0300107806. That point margin is not
resolved at the diagnostic precision.

### Scalar broad cross-check

The fixed broad axis in the matrix reader gives

    L/V = 0.4118397778 +/- 0.0147199865,
    U/V = 0.4193990865 +/- 0.0147235268,
    G/V = 0.0075593088 +/- 0.0072114044,
    D/V = 0.4139307730 +/- 0.0150375375.

These agree with the prior scalar confirmation. The mixed
directions, entrywise errors, and theoretical range bounds
are retained in the exploratory JSON along with the entire
signed matrices. There is no posthoc primary direction
selection and no superseding scalar criterion.

## Not done / not checked

The pencil uses an empirically estimated covariance and ordered
eigenvalue jackknife diagnostics, which do not supply a proved
simultaneous confidence region. A population matrix ordering
requires the equilibrium and conditional-invariance assumptions
in the paper note; those errors remain unquantified.
No new field acquisition, follow-up seed, or confirmation
using a data-selected direction was made. The results concern
only the six chosen raw features of a single Wilson window,
with no arbitrary-observable, spectral theorem for the field
law, native-law, continuum, statement (N), or mass-gap inference.

## Resume here

The exploratory replay delivers an instrument diagnostic
and exact fixed-span conditional identities. Any prospective
new evaluation would require independently frozen coefficients
(or a predeclared fixed span), run table, sampling assumptions
and an explicit empirical or rigorous decision rule. This
packet closes with no new acquisition.
