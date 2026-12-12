# YM-R299 | A bounded overlap at any shorter transfer power

## Result

Let \(m=2r\ge4\) on the ordinary fundamental \(SU(2)\) Wilson ring with spatial sides \(2m\) and coupling \(t>0\). Use the positive semidefinite projected transfer \(T\), reference spatial probability Haar \(dx\), \(Z_j={\rm Tr}\,T^j\) and \(K_m=\log(Z_m^2/Z_{2m})\). Take
\[
 \rho(dx)=T^m(x,x)dx/Z_m,\qquad
 \pi(dx\,dy)=T^r(x,y)^2 dx\,dy/Z_m .
\]
The latter is the joint law of opposite Euclidean slices. For any integer \(1\le j\le m\) define a normalized Gram kernel and a bounded loss
\[
 F_j(x,y)=\frac{T^j(x,y)}{\sqrt{T^j(x,x)T^j(y,y)}},
       \qquad d_j=\int (1-F_j^2)\,d\pi .
\]
Only the power inside the normalized kernel varies. In particular neither spatial distribution changes to that of a shorter ring.

The spectrum of the integral operator with kernel \(F_j\) in \(L^2(\rho)\) is majorized by that of \(T^m/Z_m\) in \(L^2(dx)\). In particular
\[
                \boxed{\quad
 \int F_j^2\,d(\rho\otimes\rho)\ \le\ e^{-K_m}
                      \qquad(1\le j\le m).
                        \quad}                                      \tag{1}
\]
Equality holds at \(j=m\). This compares independent draws. The same inequality has no asserted direction under \(\pi\).

Use \(I_{\rm slice}(s)\) as in YM-R294 for one spatial orbit observed twice under stationary stochastic heat on all links of the full unpinned field. Its Dirichlet form is \(\int |df|^2d\mu\) in unit round metrics for the equilibrium field law \(\mu\). For \(s=\tau m^2/t,\ \tau>0\), set
\[
    c_\tau=4+252\tau/25,\quad
    L=c_\tau\min_{1\le j\le m}d_j .
\]
Then
\[
 \begin{split}
     1-e^{-K_m}&\le I_{\rm slice}(s)+2L,\\
     (1-L)K_m&\le I_{\rm slice}(s)+h_2(L)\qquad(0\le L\le1/2),
 \end{split}                                                        \tag{2}
\]
where \(h_2\) is binary entropy in nats. In particular
\[
 \boxed{\qquad
    \min_{1\le j\le m} d_j\le1/1024,\qquad
    I_{\rm slice}(m^2/t)\le1/50\quad\Longrightarrow\quad K_m<1/20 .
 \qquad}                                                            \tag{3}
\]
For \(j=r\), \(d_r=\mathbb E_\pi[1-F_r^2]\) is precisely the loss on the right of YM-R296 (3) before its factor three. In particular \(1-\mathbb E_\pi F_r\le1/2048\) also suffices in the first premise, since \(1-F_r^2\le2(1-F_r)\). There is no conversion from its first power to its square by a tail estimate, and no comparison of the losses \(d_r\) and \(d_m\) is needed.

## Labels

**conjectured**. Paper result using the unpinned heat comparison of YM-R280 (3). The spectral assertion alone applies to continuous, strictly positive, positive semidefinite symmetric transfer kernels on compact spaces with full-support probability reference. The heat argument uses the particular Wilson estimate. No numerical experiment or formal replay.

## Evidence

### 1. Two measures on the same family of vectors

Write \(\lambda_i>0\) for the positive eigenvalues of \(T\) in decreasing order, with multiplicities and real orthonormal eigenfunctions \(e_i\). Null vectors are omitted. For the Wilson transfer the eigenfunctions with positive eigenvalue are invariant under site gauges by projection. In the compact continuous setting use the positive-kernel expansion, in particular \(\sum_i\lambda_i^j e_i(x)^2=T^j(x,x)\). Alternatively a factorization by square-integrable feature vectors gives the diagonal identities almost everywhere. For the Wilson step the positive Gaussian bond of YM-R294 gives such a factorization already at \(j=1\).

Fix \(j\). In the space of square-summable spectral coordinates define
\[
 \begin{split}
   d\nu(x)&=T^j(x,x)dx,\qquad
   u_i(x)=\lambda_i^{j/2}e_i(x)/\sqrt{T^j(x,x)},\\
   q(x)&=\sum_i\lambda_i^{m-j}|u_i(x)|^2=T^m(x,x)/T^j(x,x),\\
   A&=\int u(x)u(x)^*\,d\nu(x)=\operatorname{diag}(\lambda_i^j),\\
   D&=\int u(x)u(x)^*\,d\rho(x)=
                      Z_m^{-1}\int q(x)u(x)u(x)^*\,d\nu(x).
 \end{split}
\]
The vectors have norm one and \(F_j(x,y)=\langle u(x),u(y)\rangle\). The first measure is finite with mass \(Z_j\). The second is a probability, and \(D\) is positive of trace one. The map sending \(f\) to \(\int u f\,d\rho\) and its adjoint identify the nonzero spectrum of the stated Gram operator with that of \(D\). All ensuing sums of nonnegative terms can be integrated by monotone convergence.

### 2. The projection estimate

Given an orthogonal projection \(P\) of finite rank \(k\) on the coordinate space let
\[
 \beta_i=\int |u_i(x)|^2\|Pu(x)\|^2 d\nu(x).
\]
We have
\[
 0\le\beta_i\le\lambda_i^j,\qquad
 \sum_i\beta_i={\rm Tr}(PA)\le\sum_{i=1}^k\lambda_i^j.
\]
This is the Ky Fan projection bound. Here the last bound follows by summing the diagonal entries of \(P\), each between zero and one and with total \(k\), against decreasing weights. Since the weights \(\lambda_i^{m-j}\) also decrease, the largest weighted sum allowed by the displayed constraints puts the full allowance on the first \(k\) entries. More explicitly, use \(\lambda_k^{m-j}\) on the total sum and add the positive differences on the first \(k\) entries. It follows that
\[
      Z_m\,{\rm Tr}(PD)=\sum_i\lambda_i^{m-j}\beta_i
              \le \sum_{i=1}^k\lambda_i^m.                         \tag{4}
\]
Choose \(P\) on the top \(k\) eigenvectors of \(D\), padding with null directions if needed. This proves the partial-sum inequalities, with equal total sums. At \(j=m\) the factor \(q\) equals one.

For decreasing eigenvalue lists \(\alpha\) of \(D\) and \(\gamma_i=\lambda_i^m/Z_m\), (4) gives \(\sum_i(\alpha_i-u)_+\le\sum_i(\gamma_i-u)_+\) at each \(u>0\) by maximizing the partial sums after subtracting \(ku\), including \(k=0\). Twice the integral in \(u\) gives \({\rm Tr}\,D^2\le\sum_i\gamma_i^2\), which is (1) by the Gram formula. Integrating instead with \(p(p-1)u^{p-2}\) gives \({\rm Tr}\,D^p\le\sum_i\gamma_i^p\) for every real \(p>1\). The argument requires no ordering of the two operators as quadratic forms.

The restriction on the power in (1) matters. For a two-point uniform space take the constant and sign eigenfunctions with eigenvalues \(1,a\), \(0<a<1\). All diagonal densities at a given power are constant, and \(D\) has eigenvalues \(1/(1+a^j),a^j/(1+a^j)\). Its squared Hilbert–Schmidt norm, \((1+a^{2j})/(1+a^j)^2\), strictly increases with \(j\), reversing (1) for \(j>m\).

### 3. Use the shorter row itself

Take \(j\) attaining the minimum in (2). The unit feature \(u(x)\otimes u(x)\) has pairwise inner products \(F_j^2\in[0,1]\). Let \(b\) be the squared norm of its mean under \(\rho\), \(v=1-b\), \(M\) the opposite pairing after centering and \(\mathcal U(s)\) the centered stochastic pairing. Then
\[
             b={\rm Tr}\,D^2\le e^{-K_m},\qquad v-M=d_j .
\]
The centered feature is a separable Hilbert-valued gauge invariant on one slice, even about that slice. The heat estimate of YM-R280 (3), with \(st(63/25)/(2r^2)=126\tau/25\), gives \(v-\mathcal U(s)\le c_\tau d_j=L\). It applies to the tensor regardless of any signs in individual spectral coordinates. Stochastic heat is reversible with nonnegative semigroup spectrum, so \(\mathcal U(s)\ge0\).

Write \(p=v-\mathcal U(s)\in[0,v]\). Also \(K_m\ge0\) by \(Z_{2m}\le Z_m^2\). Conditional projection as in YM-R294 gives \(v I_{\rm slice}(s)\ge\mathcal U(s)^2\). In detail, the feature has diameter at most \(\sqrt2\), so the squared change of mean between two laws is bounded by twice squared total variation and hence by relative entropy. Indeed total variation is the supremum over events, and the two unmatched parts have normalized means in the convex hull of the feature range, with the same diameter bound. Apply Pinsker in nats. Use the conditional law of the first observation given the second versus its marginal and apply Cauchy with the second centered feature. Thus \(I_{\rm slice}(s)\ge (v-L)_+^2/v\ge v-2L\) for \(v>0\). Also a binary trial with conditional success probability \(F_j^2\) has mean \(b\) under independent observations and mean \(1-p\), \(p=v-\mathcal U(s)\le L\), under the stochastic pair. Data processing and \(\log(1/b)\ge K_m\) give
\[
 I_{\rm slice}(s)\ge (1-p)K_m-h_2(p).
\]
These are (2), since \(1-e^{-K_m}\le v\) and \(h_2\) is increasing through \(1/2\). The zero-variance case forces \(K_m=0\). At the finite thresholds \(I_{\rm slice}+2L\le1/50+2(352/25)/1024=19/400<1/21<1-e^{-1/20}\).

### 4. What can be discarded in this test

For any \(0<\epsilon<1\),
\[
   d_j\le \epsilon+(1-\epsilon)
          \Pr_\pi\{F_j^2<1-\epsilon\}.
\]
Consequently (3) tolerates an exceptional set of opposite pairs without any control of the log overlap there. For \(j=r\) the comparison has another exact expression. Let \(\sigma(dx)=T^r(x,x)dx/Z_r\), and \(K_r=\log(Z_r^2/Z_m)\) **at the same spatial geometry**. Then
\[
     \frac{d\pi}{d(\sigma\otimes\sigma)}=e^{K_r}F_r^2,\qquad
         1-d_r=e^{-K_r}\big(1+\chi^2(\pi\Vert\sigma\otimes\sigma)\big).
\]
This expresses the deficit of a second moment relative to its elementary upper bound. It does not turn a bound on a log moment into its converse. The finite sector family in YM-R296 Section 6 separates bounded overlap loss from small conditional mutual information.

## Not done / not checked

GAP: a uniform small bounded overlap loss and a small unpinned stochastic information at one common tuned multiplier are open. The expectation defining \(d_j\) uses a ratio of full kernels. A small measured mean of one spatial Wilson loop does not control it. No lattice seed, continuum result or physical mass gap follows.

## Resume here

Seek an argument for the lower tail of the normalized kernel under the opposite law itself. A moment bound may be tested after removing an exceptional set of pairs, with its probability charged only once. Keep the absolute stochastic return estimate separate.
