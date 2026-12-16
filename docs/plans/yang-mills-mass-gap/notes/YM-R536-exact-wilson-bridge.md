# YM-R536. Exact finite Wilson bridges and two-arc controls

## Result

On a finite 2+1-dimensional \(\mathbb Z_2\) Wilson ladder, both exact
readers agree byte for byte on 2,016 records across three fixtures.
Reclosing each path changes the joint endpoint law by TV between
0.24955 and 0.26558. For every endpoint pair the two periodic
completions preserve the conditional midpoint law exactly.

All disjoint-window and paired-endpoint gates pass, including a
nondegenerate held-out fixture with two positive contraction factors
on its left arc. Its defective window has opposing-endpoint midpoint
TV 0.99998086 and is charged coefficient one. In the stiff-arc
fixture, the open-period mutant has TV error 0.71662. The
single-arc mutant proposes a bound 0.04944, while its true paired
endpoint TV and periodic covariance are 0.96169 and 0.17915.

## Labels

- **Reproduced.** Exact temporal-gauge enumeration and parity
  convolution produce the same slab, bridge, and periodic ledgers.
  A separately authored offline Qwen-derived reader confirms all 128
  original midpoint fractions.
- **Reproduced.** Exterior cancellation, deterministic products of
  window coefficients, and the two failure mutants agree with the
  registered decisions on all tested fixtures.

## Evidence

| Fixture | Endpoint TV from changing closure | Fixed-terminal diameter and bound | Fixed-initial diameter and bound | Paired diameter and bound |
| --- | ---: | ---: | ---: | ---: |
| A | 0.2655824 | 0 ≤ 0 | 0 ≤ 0 | 0 ≤ 0 |
| B | 0.2495499 | \(4.2481\times10^{-11}\) ≤ 0.0494353 | 0.9616906 ≤ 1 | 0.9616906 ≤ 1.0494353 |
| C | 0.2590550 | \(2.5390\times10^{-13}\) ≤ 0.0161869 | \(3.4236\times10^{-10}\) ≤ 0.1354928 | \(3.4262\times10^{-10}\) ≤ 0.1516797 |

The bound columns use the registered factor \(2\delta\) for good
windows. A displays an exact rank-one effect. At even times its unit
ratios include temporal edges 0 and 6, with independent left and
right parity marks. At odd times they include edges 1 and 5, with
independent right and two-cycle parity marks. These bits randomize
both cycle parities exactly in each nondefective slab.

C changes the nondefective temporal ratios from 1 and 2 to 2 and 3.
Its two left factors are 0.1208743 and 0.1339154. Its right good
factor is 0.1354928. The exact finite differences of the conditional
law are positive for both endpoint changes, and the actual periodic
covariance of the two indicated state-zero marks is
\(5.1596\times10^{-11}\).

For a path of slab matrices with midpoint products \(U,V\), at fixed
endpoints \(x,y\) the middle weight in either periodic completion is
\(U(x,z)V(z,y)H(y,x)\), where \(H\) is its exterior product. Summing
over \(z\) cancels \(H(y,x)\). The direct site-spin reader reaches
the same result by fixing the three plane states during a closed-path
propagation. On the original period the shared endpoint obeys \(x=y\).
Removing the right arc from the covariance comparison fails in B
because the right half is stiff, even though the left half mixes.

The original design `3153567e` and terminal-periodicity clarification
`249d3eb0` were frozen before the exact readers at `79116204` ran.
The C geometry and decisions were committed at `49527f95`, after A and
B and before the C source `eb02e45e` ran. Default selector replays from
the C commit reproduced both original byte streams. The original
runs took 0.11 and 0.04 seconds on one niced desktop CPU, and the held
runs took 0.08 and 0.04 seconds. See the exact commands in
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R536/source.md`.

The offline Qwen 27B source used a direct 128-face-mask sum, with
Qwen's kernel and matrix multiplication and a Codex-written output
harness. It used the fixed periodic terminal convention. The 128
midpoint fractions were opened against the original exact results
after its source hash had been frozen.

SHA-256 digests identify the source or raw outputs as labeled.

```text
e041aef8c067bcd880cc9a0c0663ee886a78925f7b39a0336f79ffe846049110  both original ledgers
ca15a9dbd86d2a5e5a98554b5cc5eea609c2328fb8afc5d14b93a0ab2cdb5c0c  original reduction
e4941c2ace54f8a858e7aeabc446115aff308ae2e4892459b616574dade1b53a  both C ledgers
f9b9bf1f2f61b89caf48e7eec1bb451953e1337d40048ab42d20d6303914272e  C reduction
e997d4e9742b50637b787c34dba5b89f541ef03c8a7dc6da1b00bd6c61dfc7c9  Qwen-derived source
c3b6f6fde990b302f12a23563b6c51b3aa695fad047daea9b5cd05859f92bfd3  Qwen-derived midpoint ledger
e7df68ea8f87fc6995258f14c4d2c83476a2081ca195886916f060802d64c903  independent reconciliation
```

## Not done / not checked

The additional model-family reduction covers A and B. The C checks
use two separately formulated exact readers. The model is a finite
discrete Wilson ladder. Its algebra tests the deterministic transfer
and bridge steps of R533 and R535. Their SU(2) stationary Hessian,
arbitrary-exterior concentration estimates, annealed coarse-window
probabilities, and continuum limit require separate arguments.

## Resume here

The finite packet is complete. To extend the control to hard fibers,
an exact finite gauge reader would need to impose the coarse-product
constraints during the slab sum and keep the remaining plane quotient
states as endpoints.
