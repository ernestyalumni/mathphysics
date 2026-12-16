# YM-R523b. Fixed-disk second pressure coefficient

## Result and labels

For each fixed integer \(n\ge2\), the disk convolution of R523
has the proposed expansion
\[
 \log Z_n(\beta)
 =\log L_n(\beta)
   +\frac{(n-1)(n-5)}{8n\beta}
   +\frac{(n-1)(n^2-9n+11)}{16n^2\beta^2}
   +O_n(\beta^{-3}).                                    \tag{1}
\]
This paper derivation is **conjectured** pending independent source
review. The 28 exact-input cells in
[R523](YM-R523-disk-pressure-control.md) are separate arithmetic
evidence over the registered finite grid.

## Uniform weighted Fourier expansion

Put \(h=\beta^{-1/2}\), \(x=dh\), and
\(p_d=e^{-\beta}I_d(\beta)\). The character Fourier integral is
\[
 \sqrt\beta\,p_d
  =\frac{1}{2\pi}\int_{-\pi/h}^{\pi/h}
      e^{\beta(\cos(hu)-1)}e^{-ixu}\,du .
\]
For \(g(x)=(2\pi)^{-1/2}e^{-x^2/2}\) and the probabilists'
Hermite polynomials \(H_j=(-1)^j g^{(j)}/g\), the approximation is
\[
 \sqrt\beta\,p_d
 =g(x)\left[
     1+\frac{H_4(x)}{24\beta}
       +\frac{1}{\beta^2}
        \left(\frac{H_6(x)}{720}+\frac{H_8(x)}{1152}\right)
       \right]+E_{\beta,d},                             \tag{2}
\]
where for every fixed integer \(q\ge0\),
\[
 |E_{\beta,d}|\le C_q\beta^{-3}(1+|x|)^{-q}.              \tag{3}
\]

To see (3), let \(G_\beta(u)=e^{\beta(\cos(hu)-1)}\).
The bound \(1-\cos(hu)\ge2(hu)^2/\pi^2\) holds on its
fundamental interval. Derivatives of the exponent of order one
have modulus at most \(|u|\), and higher derivatives are bounded
uniformly at each fixed order. Consequently each fixed derivative
of \(G_\beta\) is bounded by a polynomial in \(|u|\) times
\(e^{-2u^2/\pi^2}\).

On \(|u|\le\beta^{1/20}\) expand the exponent as
\(-u^2/2+u^4/(24\beta)-u^6/(720\beta^2)\).
The remainder and each of its first \(q\) derivatives are bounded
by \(\beta^{-3}\) times a fixed polynomial in \(|u|\).
For derivatives through order eight this follows from Taylor's
formula in \(hu\), and higher derivatives of the exact exponent
are \(O(\beta^{-3})\). Subtract the quadratic first and expand
the remaining exponential to second order. Its argument is
uniformly bounded in this region. The integral-form third-order
remainder, differentiated up to order \(q\), is bounded by
\(\beta^{-3}\) times a polynomial in \(|u|\) and the Gaussian
factor from the quadratic. The retained approximation is
\[
  e^{-u^2/2}\left[1+\frac{u^4}{24\beta}
      +\frac{1}{\beta^2}\left(-\frac{u^6}{720}
                             +\frac{u^8}{1152}\right)\right].
\]
Outside \(|u|\le\beta^{1/20}\), the derivative bounds for
both integrands give exponentially small \(L^1\) tails. Thus
the \(L^1\) errors in the integrand and in its first \(q\)
derivatives are \(O_q(\beta^{-3})\), including the tail of
the approximation outside the fundamental interval.
Integration by parts at each integer \(d\) has no endpoint
term for \(G_\beta\), by its periodic derivatives and
\(e^{i\pi d}=e^{-i\pi d}\). The whole-line Gaussian integrand
also has no endpoint term. This gives the decay in \(x\) in
(3). Taking the Fourier transforms of the retained terms
gives (2), including the positive sign of \(H_6/720\).

## Summing the character dimensions

With \(\lambda_d=(2/\beta)p_d\) and \(x_d=dh\),
\[
 Z_n(\beta)=2^n\beta^{-3(n-1)/2}
       \left[h\sum_{d\ge1}x_d^2(\sqrt\beta\,p_d)^n\right].
\]
For fixed \(n\), (3) controls the error in this sum by
\(O_n(\beta^{-3})\) after accounting for the displayed prefactor.
Indeed the scaled summands have integrable polynomial decay by
taking \(q\) large enough, and the retained coefficient functions
are polynomial multiples of Gaussians. At each retained order
the summand as a function of \(x\) is even and vanishes at
\(x=0\). Its half-line sum is one half of the full-line sum.
Periodizing those Gaussian-polynomial functions and evaluating
their absolutely convergent Fourier series gives the whole-line
integral plus an error exponentially small in \(1/h^2\).
The zero-order integral gives \(L_n\).

For the corrections divide by the zero-order integral, so the
positive half-line integration is with density proportional to
\(x^2e^{-n x^2/2}\). Its moments are
\(\mathbb E x^{2k}=(2k+1)!!/n^k\).
Equation (2) gives the coefficients of \(Z_n/L_n\) as
\[
 a_{1,n}=\frac{n}{24}\mathbb E H_4,\qquad
 a_{2,n}
   =n\left(\frac{\mathbb E H_6}{720}
                 +\frac{\mathbb E H_8}{1152}\right)
      +\binom n2\frac{\mathbb E H_4^2}{576}.
\]
Substituting the Gaussian moments yields
\[
 a_{1,n}=\frac{n-6+5/n}{8},\qquad
 a_{2,n}=\frac{n^2-4n-34+100/n-63/n^2}{128}.
\]
The logarithm subtracts \(a_{1,n}^2/2\) from the second coefficient.
This gives (1). In particular, the first coefficient is zero at
\(n=5\) and the second there is \(-9/100\).

## Scope

The argument uses fixed \(n\) throughout. In particular the remainder
and the spectral summation estimate do not give uniformity in a
growing disk wall count. This is an asymptotic check of a conditional
pressure, with no infrared or continuum assertion.
