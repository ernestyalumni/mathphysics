# YM-R479a. Certified central stiffness and independent angular contractions

Use the actual side-two center block and the three eigenvalues
in R479, with no boundary-only face factors. Use dimensions
2 then 4 and couplings 1/64, 1/16, 1/4, 1/2, 1, 2, 4, 8 in
order. In dimension 2 emit C only. In dimension 4 emit A, B, C.

The directed primary uses the radial moment
\(M(n,k)=\mathbb E[r^{2n}(4-r^2)^k]
=4^{n+k}(3/2)_n(3/2)_k/(3)_{n+k}\).
Expand \(e^{2\beta-\beta r^2/2}\) in positive powers
of \(4-r^2\), through K=96. In \(X=|G|^2\) use total degree
N=640 and the base coefficient
\(q_n=(\beta/4)^n/[n!(n+1)!]\). Define
\(R_{n,j}=\sum_{k=0}^{96}(\beta/2)^k M(n,k+j)/k!\).
The five polynomial coefficients are

| Series | Coefficient at n |
|:---|:---|
| z | \(q_n R_{n,0}\) |
| a0 | \(q_n R_{n+1,0}/[2(n+2)]\) |
| dpar | \(q_n R_{n,1}/[2(n+2)]\) |
| dper | \(q_n R_{n,1}(2n+3)/[6(n+2)]\) |
| sper | \(q_n R_{n+1,0}/[2(n+2)]\) |

Here \(a=\sqrt{\beta X}\,a0/z\),
\(\mu_\parallel=dpar/z\), \(\mu_\perp=dper/z\) and
\(\sigma_\perp=sper/z\). For a polynomial in \(X\),
integrate \(X^s\) as \(2^s(s+1)!\).
Compute all ratios in (1) of the note using directed
intervals for the positive numerator and denominator parts.
For A and B use the Ward expressions in that equation.

For every series the coefficient inequality
\((n+1)^2 p_{n+1}\le\beta p_n\) follows from the
radial moment ratio \(M(n+1,j)\le4M(n,j)\) and the
displayed prefactors. For every d-factor positive product,
sum over the decremented entries of each degree-s+1
multi-index. Since \(\sum_a n_a^2\ge (s+1)^2/d\),
its coefficients satisfy
\(c_{s+1}\le\beta d^2 c_s/(s+1)^2\).
For the integrated moments, including ones with one added
X, bound the tail after N by its last integrated term times
\(\rho/(1-\rho)\), with \(\rho=2\beta d^2(N+3)/(N+1)^2\).
The omitted radial exponential multiplies each d-factor bound
by at most \((1+\delta)^d\), where
\(\delta=(2\beta)^{K+1}/[(K+1)!(1-2\beta/(K+2))]\).
Directed Decimal arithmetic uses at least 70 digits.

For the direct numerical readers, substitute r=2 sin(t) for
\(0\le t\le\pi/2\) in the normalized density
\(16\sin^2t\cos^2t/\pi\). Integrate the polar angle \(s\)
of a uniform direction on S3 with density \(2\sin^2s/\pi\)
on \([0,\pi]\). For outer Gaussian radius integrate
\(g\in[0,\,2d\sqrt\beta+18]\) with shifted weight
\(g^3\exp[-(g-2d\sqrt\beta)^2/2]\tilde z^d\).
The shifted pair integrand for \(\tilde z=e^{-2h}z_{\rm unshifted}\)
has factor \(\exp[-\beta r^2/2+h(r\cos s-2)]\) with \(h=\sqrt\beta g\).
Use the same tilted pair moments to form the unnormalized
integrals in (1). Exponential shifts cancel from their ratios.
The direct CUDA reader uses Gauss–Legendre orders 96 and 192
in all three coordinates and positive angle weights. The
independent CPU reader can replace the angular integral by the
Bessel moments. For dimension 2 require the distinct character
control \(\lambda_C=(4/3)\sum_{m\ge1}m^2(m^2-1)I_m(\beta)^4/
\sum_{m\ge1}m^2 I_m(\beta)^4\), with converged tails.

Output the ordered fields

    BOUND d beta channel lower upper
    QUAD d beta channel order value

or the corresponding reader-specific receipt. Use the coupling
spellings above. In the certified table require every interval
width below \(10^{-20}\), positive lower endpoints, and upper
endpoints below beta. Direct readers at both orders and the
character control must agree with the certified intervals up to
an absolute allowance \(5\cdot10^{-10}\). The CUDA and CPU
quadrature rows are accuracy checks, not the certified bounds.
At \(\beta=1/64\), predict agreement within 20% relative to the
leading coefficients in R479 and strict A>B>C at d=4.
At \(\beta=8\), predict all stiffness values are above \(\beta/2\).

Freeze all readers and deployed binary digests before acquisition.
Use at most one niced desktop CPU for the directed series,
both RTX devices for the angular contraction, and one niced
Mac CPU for the independent pair integration and character check.
The directed reader may use a 30-minute CPU window. Keep each
GPU within a 5-minute window and 128 MiB per device. No
continuum claim enters this exact one-center block calculation.
