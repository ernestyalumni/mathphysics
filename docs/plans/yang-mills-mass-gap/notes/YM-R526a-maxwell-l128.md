# YM-R526a. Dyadic Maxwell holdout at \(L=128\)

## Result

The five preregistered \(N=512\) torus values pass every numerical and
finite-size gate. Both RTX devices returned byte-identical rows, and
the direct probability DFT with positive heat quadrature agreed with
them within \(4.555\times10^{-13}\). The order-20 and order-24 heat
reductions differed by at most \(9\times10^{-17}\). Their largest
analytic tail plus exact-arithmetic quadrature bound was
\(4.552\times10^{-13}\), below the \(10^{-11}\) gate.

The four nonuniform increment ratios are within 0.0044 of their
registered collision factors and the uniform endpoint agrees with
its exact value.

## Labels

- **Reproduced.** Both RTX reductions and the alternate heat calculation
  meet the numerical agreement gates.
- **Reproduced.** The held size satisfies every registered finite-size
  forecast. The asymptotic claim uses the separate R526 derivation.

## Evidence

| Law | \(\beta\operatorname{Var}\) at \(L=128\) | Observed \(\Delta_{64}/\Delta_{32}\) | Collision factor |
| --- | ---: | ---: | ---: |
| \(p=0\) | 127.91548861 | 2.00435898 | 2 |
| \(p=1/8\) | 6.97183839 | 1.22288465 | \(625/512\) |
| Critical \(p\) | 2.73117124 | 1.00117999 | 1 |
| \(p=1/4\) | 1.15261083 | 0.78003769 | \(25/32\) |
| \(p=1/2\) | 0.498046875 | — | — |

Here \(\Delta_{L,p}=V_{2L,p}-V_{L,p}\).
The critical increment at the last doubling was \(0.32286605\).
The five variances decrease in the displayed order. The line variance
exceeds \(L/4\) and grows by about \(2.019\) at this doubling. The
uniform result agrees with the exact \(255/512\) endpoint.

The design was committed at `10c74f39` and the CUDA, heat, and comparison
changes at `f93b85a7`. The two RTX runs took 1.26 and 1.04 seconds.
The niced desktop CPU heat calculation took 0.55 seconds. See
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R526a/source.md`
for the build and stretch reduction commands.

The raw results and reduction have these SHA-256 digests.

```text
1702d76fec0ca8afac464110faa9b1a1c32ab01700a06234f1b7b2944b48dcb6  both CUDA ledgers
c322ed8f66f2bde5f1cac0a8590776a4e72b454271b81891acc0615d28d66aa7  heat ledger
ece532f04278be40c5a2184765e8c39f78e41b9849084274a0554a1b82cd5b5c  numerical and forecast reduction
```

## Not done / not checked

This extends the finite noncompact Gaussian Maxwell control in
`docs/plans/yang-mills-mass-gap/notes/YM-R526a-dyadic-maxwell-checks.md`.
The separately frozen model-derived direct sum covers \(L=4,8\).
The \(L=128\) evidence consists of the CUDA replications and a separate
heat calculation in floating point with analytic truncation bounds.

## Resume here

The finite-size packet is complete. A different-family reader can
check the L128 result from the frozen design and checksum receipts.
