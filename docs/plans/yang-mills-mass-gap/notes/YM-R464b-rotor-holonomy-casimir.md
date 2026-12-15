# YM-R464b. Large-cube behavior of the fixed-mesh harmonic coefficient

For the cubic Fourier sum S of R464 write \(S_L\).
For \(n\in\mathbb Z^3\setminus\{0\}\), set
\(r_n=|n|\) and \(b_n=\sum_i n_i^4/r_n^4\).
Uniformly in the phase vector \(\theta\),
\[
 \begin{aligned}
 S_L(\theta)-S_L(0)&=\frac{C(\theta)}L
                     +\frac{D(\theta)}{L^3}+O(L^{-4}),\\
 C(\theta)&=\frac1{\pi^2}\sum_{n\ne0}
                  \frac{1-\cos(n\cdot\theta)}{r_n^4},\\
 D(\theta)&=\frac1{\pi^2}\sum_{n\ne0}
        \frac{(\cos(n\cdot\theta)-1)(9/2-8b_n)}{r_n^6}.
 \end{aligned}                                                \tag{1}
\]
In particular the positive strong magnetic harmonic coefficient
in R464 is of order 1/L as a sequential limit. The asymptotic
first extracts the \(\sqrt u\) term with L fixed. It carries no
estimate of the nonlinear R464 remainder when u and L grow
together.

## Fourier coefficient calculation

Let \(f(k)=(\sum_j(2-2\cos k_j))^{1/2}\), periodic on
\([-\pi,\pi]^3\), and take the Fourier coefficient convention
\[
 \widehat f(x)=(2\pi)^{-3}\int f(k)e^{-ix\cdot k}\,dk .
\]
Near k=0 its expansion is
\[
 f(k)=|k|-\frac{\sum_j k_j^4}{24|k|}+O(|k|^5).
\]
Use a smooth radial cutoff equal to one near zero on the first
two terms. The periodic remainder has derivatives through
order 7 bounded near zero by \(O(|k|^{5-j})\) for order j.
The derivatives through order 7 are weak L1 derivatives, by
integrating on the complement of a ball and passing to zero
radius in each boundary term. Integrating by parts seven
times along a largest coordinate of x gives O(|x|^-7)
uniformly in the direction of x.

The transform of the first cutoff homogeneous term is
\(-1/(\pi^2 r^4)\) up to rapidly decreasing errors, where
\(r=|x|\). Indeed the radial sine integral after multiplying
by \(1/(2\pi^2 r)\) has leading term \(-2/r^3\) from the
second derivative at zero of \(\rho^2\chi(\rho)\). The
cutoff transform of \(1/|k|\) has leading term
\(1/(2\pi^2 r^2)\) from the sine integral of \(\chi(\rho)\).
The errors and their four spatial derivatives decrease
rapidly. Multiplying by \(-\sum_j k_j^4/24\) differentiates
this last transform by \(-\sum_j\partial_{x_j}^4/24\).
The identity
\[
 \sum_j\partial_{x_j}^4 r^{-2}
       =-216 r^{-6}+384\left(\sum_jx_j^4\right)r^{-10}
\]
therefore gives
\[
 \widehat f(x)=-\frac1{\pi^2 r^4}
    +\frac{9/2-8\sum_j x_j^4/r^4}{\pi^2 r^6}
    +O(r^{-7}).
\]
All lattice Fourier coefficients are absolutely summable.
Summing the series over the shifted grid retains precisely
the modes x=Ln with their phase factor \(e^{in\cdot\theta}\)
and multiplies by \(L^3\). The n=0 term cancels in the difference.
Insert the asymptotic and sum the uniform majorant
\(\sum_{n\ne0}|n|^{-7}<\infty\) to get (1).

For any nonzero phase mod \(2\pi\), at least one coordinate unit
vector contributes strictly to C. The mode sum in (1) is a
massless harmonic finite-volume effect, before any physical
continuum or nonperturbative infinite-volume limit. This is
separate from the area suppression for strong electric coupling
and large L in R463b. The sign and the inverse-length leading
scale are consistent with the classical finite-volume energy
analysis of Hansson, van Baal and Zahed discussed in R464.
Independent source review and arithmetic calibration are pending.
