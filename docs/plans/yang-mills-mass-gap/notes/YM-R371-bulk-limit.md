# YM-R371 | Thermodynamic pressure from a centered short-box estimate

## Result

Let \(I_t(N)\) be the four-dimensional periodic fundamental \(SU(2)\) Wilson integral with product probability Haar and plaquette price \(1-\operatorname{Re}U_p\) in unit quaternions. Write \(W=\prod_i N_i,\ g_t(N)=\log I_t(N)\), \(p(t)=\lim_{\min N_i\to\infty}g_t(N)/W\), \(L=\log t,\ T_0=\tfrac32 L+\log L\). Define
\[
 \sigma(\theta)=4\sum_{i=1}^4\sin^2(\theta_i/2),\quad
 \mathfrak d_4=\int_{[-\pi,\pi]^4}\log\sigma(\theta)\,\frac{d^4\theta}{(2\pi)^4},
 \quad c_H=(2\pi^2)^{-1}.
\]
Use the common bulk contraction \(\beta\) of YM-R360 with its specified chart signs. Subject to the short-box hypotheses in Section 2, we obtain
\[
 \boxed{\quad p(t)=3\log\!\big[c_H(2\pi/t)^{3/2}\big]-3\mathfrak d_4+
                   \beta/t+O(t^{-2}).\quad}                         \tag{1}
\]
In fact with \(b=\lfloor c_0\sqrt t\rfloor\), for the same sufficiently small fixed \(c_0>0\) as in those hypotheses, and simultaneously at **all** periods \(N_i\ge b\), we obtain
\[
 \boxed{\quad
 g_t(N)= W\big(3\log[c_H(2\pi/t)^{3/2}]-3\mathfrak d_4+\beta/t\big)
                     + T_0 + O(W/t^2).\quad}                        \tag{2}
\]
The constants in the errors can depend on \(c_0\). On a small box the cost of removing \(T_0\) by an absolute estimate alone could exceed the desired error by a factor of order \(\log t\).

## Labels

**conjectured**. Conditional paper argument. The scalar determinant estimate below is included to specify its uniformity and normalization. See also Chinta, Jorgenson and Karlsson, *Zeta functions, heat kernels, and spectral asymptotics on degenerating families of discrete tori*, arXiv:0806.2014, Theorem 5.8, for a sharper asymptotic along fixed limiting shapes. No new measurement or formal replay.

## Evidence

### 1. A uniform scalar determinant estimate

Let \(D_N\) be the product of nonzero eigenvalues of the ordinary combinatorial periodic scalar Laplacian, with multiplicities. For \(b\le N_i\le2b\), \(b\ge3\),
\[
                    \log D_N=W\mathfrak d_4+2\log b+O(1).           \tag{3}
\]
In particular \(\tfrac32\log W-3(\log D_N-W\mathfrak d_4)=O(1)\).

Write \(p_s(x)\) for the \(\mathbb Z^4\) heat kernel, with Fourier transform \(\exp(-s\sigma)\), and \(h(s)=p_s(0)\). Let \(H_N(s)\) be the torus heat trace **including** the zero eigenvalue. Projection of the continuous-time nearest-neighbor walk gives
\[
                 U_N(s)=H_N(s)-Wh(s)
                      =W\sum_{m\in\mathbb Z^4\setminus\{0\}}p_s(Nm),
\]
where \(Nm=(N_i m_i)_i\). Equivalently expand the absolutely convergent Fourier series and average over the torus frequency grid. Using \(\log x=\int_0^\infty(e^{-s}-e^{-sx})\,ds/s\) gives
\[
       \log D_N-W\mathfrak d_4=\int_0^\infty
                     \big[1-e^{-s}-U_N(s)\big]\,\frac{ds}s.        \tag{4}
\]
The separate infinite-lattice formula is legitimate since near zero \(\sigma\asymp|\theta|^2\), so \(\int|\log\sigma|<\infty\). For each \(x\) the integrand has a constant sign in \(s\).

* For \(0<s\le1\), hitting a nonzero image requires at least \(b\) jumps of a Poisson process of rate eight. The factorial moment bound gives \(U_N(s)\le W(8s)^b/b!\). Its integral against \(ds/s\) is bounded uniformly since \(W\le16b^4\).
* For \(1\le s\le b^2\) use \(p_s(x)\le C s^{-2}(1+|x|/\sqrt s)^{-6}\). Indeed \(h(s)\le Cs^{-2}\) by the lower bound on \(\sigma\) on the centered frequency cube. For \(x\ne0\) integrate by parts six times in a coordinate where \(|x_i|\ge|x|/2\). The \(L^1\) norm of the sixth derivative of \(\exp(-s\sigma)\) is \(O(s^{3-2})\). A term with \(j\) factors of derivatives of \(\sigma\), including \(a\) first derivatives, is bounded by \(C s^j|\theta|^a e^{-cs|\theta|^2}\), with \(2j-a\le6\). Periodicity kills the boundary terms. Thus \(U_N(s)\le C b^4 s^{-2}(\sqrt s/b)^6\sum_{m\ne0}|m|^{-6}\le Cs/b^2\). The integral is again bounded.
* For \(s\ge b^2\) bound \(H_N(s)-1\) by the sum of \(e^{-cs|m|^2/b^2}\) over nonzero centered indices, hence by \(C e^{-c's/b^2}\). Also \(Wh(s)\le C b^4/s^2\). Use the cancellation of the one in (4) against the zero eigenvalue. The tail is bounded.

It remains to integrate \(1-e^{-s}\) up to \(b^2\), giving \(2\log b+O(1)\). This proves (3). Dividing the reduced product by \(W\) to count spanning trees would change the logarithmic term.

### 2. Remove the trace contribution before taking the thermodynamic limit

At each \(t\), the existence and finiteness of \(p(t)\) follow from the axis transfer representation and \(-12t\le g_t(N)/W\le0\) as in YM-R370 Section 3. The quotient decreases weakly in every coordinate. The simultaneous limit is therefore the infimum over boxes with sides at least two.

We specify the only two further inputs, both uniform in sufficiently large \(t\).

1. At the single cube \(B=(b,b,b,b)\), the unsigned log estimate YM-R362 (2) in the raw normalization \(g_t=\log Z_t+3W\log j(t)\). Thus
\[
 g_t(B)=b^4\big(3\log[c_H(2\pi/t)^{3/2}]+\beta/t\big)
          +\tfrac32\log b^4-3\log D_B+T_0+O(1).
\]
2. At each \(A\in\{b,2b\}^3\), \(2g_t(b,A)-g_t(2b,A)\le T_0+D_0\), and on the transfer with transverse triple \((b,b,b)\), \(\log{\rm Tr}(T/\|T\|)^{2b}\ge T_0-D_0\). Here \(D_0\ge0\) is a fixed finite constant. These are YM-R370 (9). Section 4 of that note specifies sufficient chart, probability, one-slice and uniform pressure estimates. In particular the one-slice input uses the stronger coverage estimate. The signed insertion YM-R361 is unnecessary.

By YM-R370 (10)–(11), with \(q\) the log top eigenvalue per spatial site on that same transfer, for \(N_i\ge b\)
\[
       |g_t(N)-q W-T_0|\le C D_0 W/b^4,\qquad
                       0\le q-p(t)\le32D_0/b^4.                    \tag{5}
\]
At \(B\) substitute the first input and (3). Dividing by \(b^4\) gives
\[
 q=3\log[c_H(2\pi/t)^{3/2}]-3\mathfrak d_4+\beta/t+O(b^{-4}).
\]
As \(b^{-4}=O_{c_0}(t^{-2})\), (5) proves (1) and (2). No interchange of an infinite-volume limit with a coupling derivative or with a Gaussian expansion has been used.

### 3. Normalizations and slope information

The normalized single-link integral is
\[
 j(t)=\frac{2}{\pi}\int_0^2 e^{-tu}\sqrt{2u-u^2}\,du
      = c_H(2\pi/t)^{3/2}\big(1-3/(8t)+O(t^{-2})\big).
\]
For the second equality expand \(\sqrt{1-u/2}=1-u/4+O(u^2)\) on \([0,1]\), integrate the first two powers using the gamma integral and bound the rest exponentially away from zero. Consequently the per-site logarithm in the normalized convention tends, at fixed \(t\) and all lengths tending to infinity, to
\[
         p(t)-3\log j(t)=-3\mathfrak d_4+(\beta+9/8)/t+O(t^{-2}).
\]

The raw pressure is convex in \(t\) by Hölder and passage to the limit. Unit forward and backward differences in (1) show that each one-sided derivative satisfies
\[
                     -p'_\pm(t)=9/(2t)+O(t^{-2}).
\]
Convexity alone at this precision does not identify the \(t^{-2}\) coefficient. For every fixed \(u>1\) one obtains instead the integrated estimate
\[
  \int_t^{ut}\!\left(-p'(s)-\frac9{2s}\right)\,ds
                   =\frac{\beta}{t}(1-1/u)+O_u(t^{-2}).
\]
This uses local absolute continuity on the interior of the interval of finiteness. A per-plaquette version divides the energy per site by six. Formula (2) concerns all sufficiently large boxes, but the constants in (2) do not control a sum over a volume of order \(M^4\) at \(t\asymp\log M\).

## Not done / not checked

GAP: Both pressure inputs in Section 2 need their own verification. The thermodynamic assertion concerns the fixed-cutoff lattice measure followed by large bare coupling. It establishes no physical seed, reconstruction, continuum uniqueness or mass gap. The Wick coefficient is defined by a contraction. Its comparison to tabulated perturbative coefficients is separate.

## Resume here

Check (4) with the zero eigenvalue removed only in the determinant, then the exact presence of \(T_0\) in both short-box inputs. An improved slope estimate requires a separate argument controlling the errors under variation of the coupling.
