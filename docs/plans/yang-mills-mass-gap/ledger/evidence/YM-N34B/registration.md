# YM-N34B — Registered cube disk-character conditional variance kernel pilot

Use the exact conditional partition and face-sum Rayleigh formula in N34b, on the open 3D unit SU(2) cube, unit outgoing-vertex updates, ordinary isotropic Wilson weight. This is a finite auxiliary generator numerical quotient, distinct from the temporal transfer and physical continuum limit.

## Cells and predictions

- beta=0, .01, .05, .1, .5, 1, 2.3898, 3, 4. CUDA character cutoff n_max=8,16,32 and second-kind Gauss-Chebyshev order 32,64,128, all combinations. Use exact analytic a_n derivatives at zero and positive Bessel coefficients/recurrence at beta>0. Independent CPU reader uses separate implementation and higher cutoff n_max>=48 plus adaptive Haar-angle quadrature.
- Exact zero coupling: Z=1, Var(F)=1.5, D2=.5, D3=.75, quotient 3. Check both disk normalization identities at all cells.
- Small beta .01,.05,.1: (3-R)/beta^2 in [.10,.15], matching N34's leading coefficient 1/8. No specific target for larger beta except positive Var,D2,D3 and 0<R<=7. A_m must stay positive at every node.
- At every beta with the highest cap/order, both disk normalization identities must have relative error <=1e-11. Highest cap versus n16 at order128 and highest order versus order64 at n32, and CPU versus highest CUDA, must compare all reported Z, Var, D2, D3 and R to relative tolerance 1e-8 (normalization defects compared in absolute value). Zero beta exact controls to absolute 1e-10. Report lower-cap misses independently; high-cap gate failures remain unresolved.
- Run after independent reader freeze on one released GPU with fresh ym-mon and STATUS. If available, replay second RTX without heavy host compute. Preserve raw CSVs and hashes. CPU adaptive diagnostics are not directed interval enclosures.

## Uniform high-index character tail

For real .01<=beta<=4 and n>=33 set u_n=55*2^(n-1)/(n-1)!. The Bessel power series gives I_(n-1)(beta) and each I_(n+j)(beta), j=-1,0,1,2,3, at most u_n, using e^4<55. Thus |a_n|<=200u_n, |a_n'|<=20200u_n, |a_n''|<=4040200u_n. For n>=33 this also gives |a_n|<=1. For m in {2,3,4,6}, the value and both derivative terms of a_n^m have modulus <=2e10 u_n^2, using the product rules. Since |chi_n|<=n+1, each omitted absolute sum for A_m and its first two derivatives, including Z6 at identity, is bounded by

    2e10 sum_(n>=33) (n+1)^2 [55*2^(n-1)/(n-1)!]^2 < 3e-35.

The ratio of consecutive terms is at most [2(n+2)/(n(n+1))]^2 for n>=33, so this follows by a geometric majorant from the first term. At beta=0 all value and first two derivative tails already vanish beyond n=2. This bounds the analytic character cutoff, separately from floating evaluation and one-dimensional quadrature. A full directed quotient enclosure still needs numerical integration and rounding control.
