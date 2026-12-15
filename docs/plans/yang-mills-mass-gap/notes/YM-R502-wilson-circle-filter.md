# YM-R502. Full-period filter on the exact SU(2) Wilson circle

## Result

The ordinary full-period cosine transforms and direct folded spectral
transforms agree in all 156 registered comparisons. The two
evaluations of the positive shell bounds agree in all 96 comparisons.
Every comparison uses outward intervals and includes the omitted
character labels. Both \(N=8\) changes to the trace fail in every
cell and cutoff, one by shortening the left time pad and the other by
changing the native partition function.

At the residual period \(N=2048\), degree six, the bounds on the
known-empty shell are between \(8.3653\times10^{-6}\) and
\(1.33971\times10^{-3}\) of the first folded mass. Every occupied-shell
bound covers that mass. The largest absolute error amplification
across all certificates is \(1.48561\times10^{38}\).
In the six long-period degree-six empty-shell comparisons, the
largest amplification is \(1.08871\times10^{27}\).
The cancellation in the ordinary-reading linear combination therefore
needs an explicit reading-error budget, even in this solvable model.

## Labels

- **Reproduced.** R500's two padded orientation readings and its
  folded transform, including the Nyquist control, agree on the
  exactly soluble Wilson transfer in this packet.
- **Reproduced by the primary and checked by the exact decimal
  reducer.** The registered shell, width, mutant, and cutoff gates all
  passed. Different-family review is pending.
- **Reproduced.** The lowest one-step physical excitation is
  \(\omega_0=L\log(I_1(\beta)/I_2(\beta))\). The strict ordering of
  marked gaps follows from the Bessel calculation in the design.
  The occupied band in this test contains only the \(k=0\) pair.

## Evidence

The degree-six calibration at \(K=24\), \(N=2048\), is shown below.
The final column is the larger outward upper endpoint from the two
certificate evaluations divided by the lower endpoint of \(\rho_0\).
The displayed values are rounded.

| \(L\) | \(\beta\) | Lowest gap \(\omega_0\) | Empty-shell upper bound divided by \(\rho_0\) |
| ---: | ---: | ---: | ---: |
| 2 | 1 | 2.8526190 | \(1.6706440\times10^{-4}\) |
| 2 | 4 | 0.8369570 | \(2.9207798\times10^{-4}\) |
| 2 | 8 | 0.3987334 | \(1.3397090\times10^{-3}\) |
| 4 | 1 | 5.7052380 | \(7.7042813\times10^{-5}\) |
| 4 | 4 | 1.6739141 | \(8.3653388\times10^{-6}\) |
| 4 | 8 | 0.7974668 | \(3.2068016\times10^{-4}\) |

The run emitted 432 rows. The largest Fourier and certificate interval
widths were below \(4.3324\times10^{-97}\) and
\(2.3652\times10^{-69}\), respectively. The largest Fourier omitted-label
allowance was below \(2.1662\times10^{-97}\). The primary ran in 1.31
seconds on one niced CPU and peaked at 7,732 KiB resident memory.
The primary and reducer both exited with status zero.

Design and build instructions are
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R502/design.md` and
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R502/source.md`.
The source and reducer were frozen at `a8a9fc98\). The filter definitions
are in R500, *A positive shell filter from ordinary full-period readings*,
equations (1)–(4). The primary used GNU C++ 11.4.0. From the worktree,
the commands were

```sh
R502_PACKET=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R502
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror \
    "$R502_PACKET/su2_matsubara.cpp" -o "$R502_EVIDENCE/r502-su2-matsubara"
nice -n 10 timeout 300 "$R502_EVIDENCE/r502-su2-matsubara" \
    > "$R502_EVIDENCE/primary.tsv" 2> "$R502_EVIDENCE/primary.log"
nice -n 10 python3 "$R502_PACKET/reduce.py" "$R502_EVIDENCE/primary.tsv" \
    > "$R502_EVIDENCE/reduction.txt"
```

SHA-256 receipts for the registered build and the primary outputs are

```text
608f74e533577b4f43fd6718db25f47cfac98c9360d703cd74aa236b79cfa57a  su2_matsubara.cpp
f852bca4396a33df4f24027dd7818b4ad6211290af0fbc8daddb0b016ef94b0f  reduce.py
8cbf67162e27bb583d87f59a312ba89fc3e66ce9023e63414f2ab369eb3f351f  r502-su2-matsubara
4e91ad53b16ad52b0f87ea384c21e7d8cdac30673911445440bb3a5dab6b7ac9  primary.tsv
972a54ede58ab75f307b92600682838e2ed82040cf85b167199d0578fee12dfa  primary.log
9c51173a5ce10511cfb1c9b2577610102a236fe600e4edd445ceb3b749758525  reduction.txt
```

## Not done / not checked

Independent different-family review remains pending. Both primary paths
use the same Bessel and fixed-point arithmetic helpers. The physical
system in this calculation is the 1+1-dimensional spatial circle and
the mark measures its global holonomy. A 4D application to local
physical marks requires separate cutoff-uniform input and
reading-error estimates.

## Resume here

Independently reconstruct \(C(0)\) for both \(N=8\) mutants and
reproduce the worst-conditioned certificate, \(L=4,\beta=1,N=2048\)
with degree six on the occupied shell. The native trace and the
finite-character tail are suitable targets for a source-level audit.
