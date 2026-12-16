# YM-R702r. Smooth free-scalar calibration

Zou, Ganahl, and Vidal's [magic cMERA](https://arxiv.org/html/1906.04218),
Eqs. (18)–(19), gives the Gaussian kernel
\(W_\Lambda(k)=\epsilon_k/\sqrt{1+k^2/\Lambda^2}\) and the parent
oscillator energies \(\omega_\Lambda(k)=\epsilon_k\sqrt{1+k^2/\Lambda^2}\),
where \(\epsilon_k=\sqrt{k^2+m^2}\) and \(0<m<\Lambda\).
These two functions give independent checks of the equal-time
correlator and the vacuum-normalized trace.

## Equal-time control on the line

The identity
\[
 \frac{1}{W_\Lambda(k)}-\frac1\Lambda
 =\frac1{\pi\Lambda}\int_{m^2}^{\Lambda^2}
   \frac{\sqrt{(\Lambda^2-s)/(s-m^2)}}{k^2+s}\,ds
\]
follows by setting \(s=m^2+(\Lambda^2-m^2)\sin^2\theta\). For
\(A=k^2+m^2>0\) and \(D=\Lambda^2-m^2>0\), the resulting integral
is \(2D\int_0^{\pi/2}\cos^2\theta/(A+D\sin^2\theta)\,d\theta
=\pi(\sqrt{(A+D)/A}-1)\), using \(\tan\theta\) as the variable
in the integral with numerator one.

Fourier transforming \(1/(2W_\Lambda)\) therefore gives the contact
term \(\delta(x)/(2\Lambda)\) and the separated-point covariance
\[
 G_\Lambda(x)
   =\frac1{2\pi}\int_m^\Lambda
        \frac{e^{-z|x|}\sqrt{1-z^2/\Lambda^2}}{\sqrt{z^2-m^2}}\,dz .
\]
For the relativistic target covariance \(G(x)\), use the same integral
with upper limit infinity and numerator factor one. At large \(|x|\)
the integrals concentrate at \(z=m\), since the threshold singularity
is integrable and the contribution away from the threshold is
exponentially smaller. Hence
\(G_\Lambda(x)/G(x)\to\sqrt{1-m^2/\Lambda^2}\).
Both have spatial exponential rate \(m\). This gives a smooth
control beside the sharp-cutoff separated-point oscillation in R702.

## Vacuum-normalized free trace on a spatial circle

For \(k\in(2\pi/\ell)\mathbb Z\) and time \(t>0\), the target and parent
traces after subtraction of their respective vacuum energies are
products \(\prod_k (1-e^{-tw(k)})^{-1}\), with \(w=\epsilon\) or
\(w=\omega_\Lambda\). The real field has one oscillator at zero and
two real oscillators per \(\{k,-k\}\) pair. Both products converge.
Writing \(1+s\) for each such trace, integrate the derivative of the
factor \(-\log(1-e^{-tw})\) and use
\(0\le\omega_\Lambda-\epsilon_k\le\epsilon_k k^2/(2\Lambda^2)\) to get
\[
 0\le \log\frac{1+s_{\mathrm{target}}}{1+s_{\mathrm{parent}}}
 \le\frac{t}{2\Lambda^2}
     \sum_k\frac{\epsilon_k k^2}{e^{t\epsilon_k}-1}.
\]
This is an explicit upper trace comparison at fixed \(\ell,t,m\).
The proof uses the known dispersion of both free Hamiltonians.
The R702r interacting target still requires its own complementary
trace bound for the ordinary Wilson transfer. These analytic
calibrations make no priority claim.
