# YM-R534. Exact Laurent residual pilot for the flat Maxwell coefficient

## Result

Two independently written exact residual readers agree on three
jet norms for each of six candidates. The registered radius-three
gate failed. Radius five at mesh 12 passes after exact diagonal
weighting, and radius six at mesh 14 passes the original unweighted
gate. The weighted and larger-radius continuations were registered
before execution.

The radius-six approximate determinant coefficient is exactly
\[
 -\frac{8448837287845590490315603315}{7427640235712281649394745344}
 \simeq-1.1374860682163 .
\]
Its rigorous replacement radius is about \(1.44719\,10^8\), so
the sign of the infinite-lattice coefficient remains unresolved.
The known two-dimensional disk determinant jet \((0,0,13/32)\)
and both classical jets pass. The integrated four-dimensional
linear jet is zero in both exact approximate contractions.

## Labels

The exact finite residuals are **reproduced** by two algorithms with
common Codex-family authorship. The phase contraction, residual
theorem, and numerical sign scope await independent proof review.
The approximate rational coefficient refers to the reported Laurent
polynomial, and the exact interval includes the replacement error.

## Evidence

The [initial design](../ledger/evidence/YM-R534/design.md)
freezes the inverse sample grid, integer stencils, and sign gate.
The [weighted continuation](../ledger/evidence/YM-R534/weighted-continuation.md)
retains the original failed decisions. The numerical inverse and FFT
only produce candidates. Exact integer convolution verifies the
candidate residual, including every coefficient used in the shifted
jet bounds. The independent reader rebuilds the forest using child
vertices and the plaquettes using explicit edge bases. Both recover
673 nonzero integer entries of the same flat four-dimensional
Laurent curl square.

For \(E=I-DP\), the table reports
\(r_j=\|[u^j]E(p+q)\|\). Decimal entries are rounded.

| Mesh | Radius | Norm | \(r_0\) | \(r_1\) | \(r_2\) | Gate |
|---:|---:|:---|---:|---:|---:|:---|
| 8 | 2 | Unweighted | 10.94775 | 8.26380 | 6.99851 | Stop |
| 8 | 3 | Unweighted | 5.23428 | 5.15433 | 4.86601 | Stop |
| 12 | 4 | Unweighted | 2.38037 | 2.90202 | 3.04021 | Stop |
| 12 | 5 | Unweighted | 1.08013 | 1.57063 | 1.83358 | Stop |
| 12 | 5 | Diagonally weighted | 0.665974 | 1.02504 | 1.30683 | Go |
| 14 | 5 | Unweighted | 1.08011 | 1.57067 | 1.83366 | Stop |
| 14 | 6 | Unweighted | 0.481031 | 0.816851 | 1.05467 | Go |

Both passing cases use the same exact external harmonic equations.
The radius-five weighted case has exact approximant
\(-703799408347045840714765105/618970019642690137449562112\),
about \(-1.1370492689667\), with certified radius
\(2.97154\,10^9\). Radius six reduces the error envelope by a bit
more than a factor twenty. The combined phase is evaluated as a
constant Laurent coefficient by multiplying the two local stencil
factors and contracting opposite offsets. The sign convention
\(b=-[u^2]\) uses \(u=e^{iq}-1\) and the zero integrated linear
coefficient of the exact infinite symbol.

For the radius-six fallback, the sampled inverse candidate and
row-batched FFT took 36.96 s with peak resident memory
1,347,800 KiB. The primary and independent rational residual
reductions took 12.00 s and 33.95 s. The exact Laurent sign
contraction took 27.95 s with peak resident memory 1,242,176 KiB.
Each stage used one niced CPU.

The six residual and sign summary receipts have SHA-256 values
in the order unweighted meshes 8, 12, and 14, weighted radius-five
norms, weighted sign result, and unweighted radius-six sign result.

```text
d72205a886d591b949cc5c65db6c7038f013845421aeb4e176664b05a76f3113
03fd3a6660c0d109f14a8864302db6d169be8f9b7e4c68ead603d4b20ae1073c
4399d079ccac670d040ed1a8d45750ece973d34632ffa6ba83a5b94be1cca53f
d980993c3eaf6a0295306a3c98e1154d54141b3dbc020e3c555f768c4c3998bc
9feb8294ffc379d9365dc6b136b4d80cd36b5b9a9eddfee291805c4efb8f3806
3b77db84e09041e05703c049c294db8b3575ad24a5d5754f02c1b2bbf6db265f
```

To replay the radius-six case with one BLAS thread, use

```sh
evidence=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R534
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$evidence/make_candidate.py" --mesh 14 --out "$RUN"
python3 -B "$evidence/verify_primary.py" \
    "$RUN/mesh14-radius5.json" "$RUN/mesh14-radius6.json" > "$RUN/primary.jsonl"
python3 -B "$evidence/verify_independent.py" \
    "$RUN/mesh14-radius5.json" "$RUN/mesh14-radius6.json" > "$RUN/independent.jsonl"
python3 -I -B "$evidence/compare_residual.py" "$RUN/primary.jsonl" "$RUN/independent.jsonl"
python3 -B "$evidence/certify_sign.py" "$RUN/mesh14-radius6.json"
```

Candidate FFT rounding may depend on the numerical library. A changed
candidate is checked by the exact residual procedure and needs its own
certified coefficient enclosure.

## R531 source audit and continuation

The flat determinant proof passes the following same-family checks.
The finite stencil must be the exact quotient of the repeated
infinite cell stencil. Periodizing the absolutely summable inverse
solves the periodic inverse identity. Lifting a spanning tree with
one anchored external mark fixes the compatible lifts. Any remaining
inconsistency gives a cycle of length at least one shortest period.
Its finite-range vertex offsets have bounded total length, so the
remaining exponential lengths pay the winding factor before the
spanning-tree sums. The connected diagrams have a fixed number of
edges at this derivative order.

The flat first derivative vanishes by color symmetry, so the Ward
differentiation has no additional second gauge-displacement term.
The torus and periodized kernels each annihilate the bond-centered
discrete gradient. At nonzero momentum, the curl quadratic form
on its transverse complement is exactly
\(|\widehat k|^2 I\). The finite-to-infinite difference therefore
loses at most \(L_{\max}^2\) in a relative estimate, while the
constant torus mode can retain a small holonomy response.
The alias bound uses the cell-periodic Laurent integrand. The
bond-centered symbol should be used for the Ward step without
silently treating its entries as periodic across the cell boundary.

A separate quadrature strategy can use a strip in one internal
coordinate at a time. Telescope the four tensor trapezoids
against their exact integration operators. Since the other
quadratures and integrations are contractions in the sup norm,
the error is bounded by
\[
  \sum_{\mu=1}^4
      \frac{2 M_\mu e^{-\rho_\mu n}}{1-e^{-\rho_\mu n}},
\]
where \(M_\mu\) bounds the jet on the \(\mu\)-strip and all other
momenta remain real. To compute such a bound, cover each strip
with real-momentum boxes and imaginary-axis intervals. At each
center choose a numerical inverse candidate \(V\), certify
\(\|I-DV\|\) at that center, then add the exact Laurent bound
on \(\|(D(p)-D_{\rm center})V\|\) over the box. A passing local
residual gives an inverse norm bound on the box. Preserve
the cell-periodic phase reversals in its formal adjoint. A final
sign decision would need both an alias budget from the verified
\(M_\mu,\rho_\mu\) and an outward-rounded real-grid jet sum.

These are fixed flat one-step coefficients. The data support an
approximate negative value with normalization controls, while the
actual signed interval and the multiscale implications remain open.
