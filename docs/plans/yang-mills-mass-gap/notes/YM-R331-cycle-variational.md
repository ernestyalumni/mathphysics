# YM-R331 | A one-ring variational test using only neighboring pairs

## Result

Let \(T\) be a real symmetric positive semidefinite transfer operator on \(L^2(\sigma)\) for a compact metric space with full-support probability measure \(\sigma\). Assume a continuous strictly positive kernel. The example of interest is the projected Wilson transfer at one fixed bare coupling and one fixed spatial size. Write
\[
 \lambda=\|T\|,\quad Z_j={\rm Tr}\,T^j,\quad
 z_j=\log(Z_j/\lambda^j),\quad K_j=2z_j-z_{2j}.
\]
Take \(k\ge2\) slices \(Y_i\) in order around an ordinary periodic ring of length \(m\), with positive integer gaps \(g_i\) summing to \(m\). Take \(g_i\ge2\) for simplicity in the trace formulas. Indices are cyclic. Let \(\mu\) be their common one-slice marginal and \(Q_i(x,dy)=q_i(x,y)\mu(dy)\) the conditional law of \(Y_{i+1}\) given \(Y_i=x\) on **this ring**. These conditional kernels need not compose to the longer-lag ring laws. Let \(P\) be the joint law and put
\[
 \mathscr D(Y)=\sum_i I(Y_i:Y_{i+1})-D(P\Vert\mu^{\otimes k}) .
\]
At \(k=2\) sum both directions. All logarithms are natural.

For arbitrary positive continuous transition densities \(r_i\) relative to \(\mu\), let \(R_i\) denote their integral operators on \(L^2(\mu)\). Then
\[
 \boxed{\begin{aligned}
  \tfrac12 K_m\le z_m\le\mathscr D(Y)
    &=\min_{(r_i)}
       \left[\log{\rm Tr}(R_1\cdots R_k)
         +\sum_i\int D(Q_i(x,\cdot)\Vert R_i(x,\cdot))\,d\mu(x)\right]\\
    &\le\log{\rm Tr}(Q_1\cdots Q_k).
 \end{aligned}}                                                     \tag{1}
\]
The minimum, the trials, and the final upper bound depend only on the pair laws. The minimizing proof may use a ground function. No knowledge of it is needed to evaluate a given trial. In particular a single ring with \(m=kg\), equal gaps \(g\ge2\) and a common trial \(R\) gives
\[
 \boxed{\quad
      K_m\le2\log{\rm Tr}(R^k)
                   +2k\,D(\mu Q\Vert\mu R),\qquad
      K_m\le2\log(1+\sum_{j\ge1}\xi_j^k),
 \quad}                                                            \tag{2}
\]
where the sum is over the nonconstant eigenvalues of the ring conditional operator \(Q=Q_i\), counted with multiplicity. Here \(\mu Q,\mu R\) inside a divergence denote **pair laws**. Any bracket in (1) strictly below \(1/40\) gives \(K_m<1/20\).

There is also a finite-tag version in Section 3. It uses only adjacent tagged pairs, one-sided prediction errors and one joint residual. Section 4 shows that the last spectral estimate in (2) can diverge while \(K_m\to0\). Uniform sharpness of the unmodified conditional trial should not be assumed.

## Labels

**conjectured**. Paper argument by the relative entropy variational identity on a cycle and the positive-transfer representation of YM-R324. The proof below derives the required cycle identities directly. Nothing is sampled or formally checked.

## Evidence

### 1. Closing a product of trial transitions

First take any joint law \(P\) with continuous strictly positive density relative to \(\prod_i\mu_i\), where \(\mu_i\) are its marginals. Write \(q_i\) for the density of pair \(i,i+1\) relative to \(\mu_i\otimes\mu_{i+1}\). Given bounded strictly positive trial factors \(r_i(x_i,x_{i+1})\) bounded away from zero, set
\[
      Z(R)=\int\prod_i r_i(x_i,x_{i+1})\,\prod_i d\mu_i(x_i),
 \qquad dP_R=\frac{\prod_i r_i}{Z(R)}\prod_i d\mu_i .
\]
The factors need not yet integrate to one. They are Hilbert–Schmidt kernels between the successive marginal spaces, and \(Z(R)={\rm Tr}(R_1\cdots R_k)\) by the two-factor trace identity after multiplying consecutive kernels. For finite alphabets of differing sizes this is the usual trace of a cyclic product. The equality holds also for \(k=2\).

Take the mean log ratio of \(P\) and \(P_R\). Denoting the pair marginals by \(P_i\), one gets the exact identity
\[
 \mathscr D(Y)+D(P\Vert P_R)
                 =\log Z(R)+\sum_i\int\log(q_i/r_i)\,dP_i .         \tag{3}
\]
If the factors are transition densities the integrals on the right are the conditional divergences. For an arbitrary joint law (3) gives an upper bound by dropping one nonnegative divergence. Exact minimization by such factors requires more. For example, on three fair bits with the product law tilted by \(1+\varepsilon(-1)^{x_1+x_2+x_3}\), \(0<\varepsilon<1\), all adjacent pair densities are one. The full density has positive entropy relative to the product so \(\mathscr D<0\). Every trial has nonnegative right side by applying (3) to three independent bits with these same pair marginals. This example matters after lossy observations.

On the transfer ring write \(d_m(x)=T^m(x,x)/Z_m\), \(\mu=d_m\sigma\). Integration of the unobserved variables gives
\[
 dP=\frac{\prod_i T^{g_i}(x_i,x_{i+1})}{Z_m}\prod_i d\sigma(x_i),
 \qquad
 q_i(x,y)=\frac{T^{g_i}(x,y)T^{m-g_i}(y,x)}
                     {Z_m d_m(x)d_m(y)}.                            \tag{4}
\]
Choose a top eigenfunction \(\phi>0\), continuous and bounded away from zero. Compactness yields a top eigenvector and taking its absolute value cannot lower the Rayleigh quotient. Strict kernel positivity and the eigenfunction equation then give this representative. Define
\[
       r_i^*(x,y)=
        \frac{T^{g_i}(x,y)\phi(y)}
                         {\lambda^{g_i}\phi(x)d_m(y)} .
\]
Each row integrates to one under \(\mu\). The \(\phi\) factors telescope, so \(P_{R^*}=P\), \(Z(R^*)=Z_m/\lambda^m\). Thus (3) proves attainment and gives
\[
             \mathscr D(Y)=z_m+\sum_i D(P_i\Vert\mu R_i^*) .
\]
This also explains the direction of the lower bound in (1). Finally \(z_{2m}\ge0\) by the top spectral term. The trials \(r_i=q_i\) give the last upper bound in (1). In particular the trace of the product of the actual conditional transitions is at least one in this transfer setting.

### 2. The conditional spectrum on the ring

Each \(Q_i\) is a self-adjoint Markov contraction on \(L^2(\mu)\), by symmetry and the fixed marginals. It is positive semidefinite. In (4) the product of the two positive semidefinite kernels is pointwise, and rescaling by the two positive marginal factors preserves positivity. For a direct justification, write each power \(T^j(x,y)\), \(j\ge2\), as a Gram kernel using the two rows \(T(x,\cdot),T(y,\cdot)\) paired through \(T^{j-2}\). Tensor the two feature maps, rescale and integrate the squared norm against a test. The same argument handles compressions to a common finite tag by conditioning. Therefore for equal gaps the trace is \(1+\sum_{j\ge1}\xi_j^k\), with \(\xi_j\in[0,1)\) on the orthogonal complement of constants. Strict positivity makes eigenvalue one simple. All eigenvalues in these formulas concern the actual ring regression, with no identification with the ratios of eigenvalues of \(T\).

For instance, if \(d_m^{(2)}=\int(q-1)^2d\mu\,d\mu\) and \(\rho\) is the maximal correlation of the two slices, a sufficient test for \(k>2\) is
\[
                  \rho^{k-2}d_m^{(2)}<e^{1/40}-1.                  \tag{5}
\]
This uses \(\sum\xi_j^2=d_m^{(2)}\) and \(\xi_j\le\rho\) on that complement. For nonconstant gaps write \(Q_i=\Pi+B_i\) with \(\Pi\) projection on constants. Then \(\Pi B_i=B_i\Pi=0\). Schatten Hölder gives
\[
 {\rm Tr}\prod_i Q_i
   \le 1+\prod_i\left(\sum_{j\ge1}\xi_{i,j}^{\,k}\right)^{1/k},
\]
where the \(\xi_{i,j}\) now refer to \(Q_i\). No commutation assumption between the \(B_i\)'s is necessary.

### 3. A test with finite local labels

Let \(S_i\) be a finite tag drawn from \(Y_i\) through a given channel with independent auxiliary noise at each site, and omit zero-probability states. Let \(Q_i^S\) be the transition matrix from \(S_i\) to \(S_{i+1}\) under the true ring. Its entries are positive since the original joint density is bounded below relative to the product marginals. Write \(\pi_i\) for the tag marginal. For any positive stochastic matrices \(R_i^S\) between the same successive tag spaces,
\[
 \begin{split}
 \tfrac12 K_m\le {}&
 \log{\rm Tr}\prod_i R_i^S+
 \sum_i D(\pi_i Q_i^S\Vert\pi_i R_i^S)\\
 &+\sum_i I(Y_i:S_{i-1}\mid S_i)
       +\min_j I(Y_j:Y_{j-1}\mid S_j,S_{j-1}).
 \end{split}                                                        \tag{6}
\]
Here the matrix convention is ordinary row probabilities, including the next marginal mass in each entry. Apply (3) to the tags to bound \(\mathscr D(S)\). Then use the replacement estimate YM-R324 (11). For clarity, when replacing \(Y_i\) by \(S_i\), the total correlation decreases by its conditional information with all the other current variables given the new tag. This is at least the corresponding loss on the outgoing pair. The net loss in \(\mathscr D\) is thus at most the incoming pair loss. Start at \(j\) and proceed in order. The first incoming loss separates by the chain rule into the tag prediction term and the joint residual with both tags given. All later incoming losses concern a predecessor already replaced. This argument includes two directed copies of the same pair for \(k=2\). It holds for all choices of \(j\).

For equal gaps and identical tags with \(d\) states, write \(\rho_S\) for the maximal correlation of neighboring tags. Taking the actual transition matrix in (6), the logarithm is bounded by \(\log(1+(d-1)\rho_S^k)\). This follows from positivity of the compressed kernel or from its norm on the centered subspace. In particular the sufficient test involves only two-slice laws with auxiliary noise and can eliminate the total correlation of the whole list of tags. It still charges the unreplaced joint information on one edge. A state shared around the entire ring and erased by all the tags is invisible to the one-sided terms, as in YM-R324 Section 6.

### 4. Why the actual transition trial can overcount

For a sequence of even \(m\to\infty\), take \(k=m/2,\ g=2\), \(N=\lfloor e^{\sqrt m/2}\rfloor\), and a full-support probability \(\sigma\) on \(0,\ldots,N\) with mass \(w=e^{-m^2}\) on each of the \(N\) nonzero states, for large \(m\). Put \(r=\exp(-1/\sqrt m)\) and \(T=\Pi_\sigma+r(I-\Pi_\sigma)\), where \(\Pi_\sigma\) averages under \(\sigma\). The kernel relative to \(\sigma\) is continuous, symmetric, strictly positive and positive definite. The stationary transition after \(j\) steps stays at its state with probability \(r^j\) and otherwise redraws from \(\sigma\), where a redraw can give the same state. Since
\[
          z_m=\log(1+N r^m)\to0 ,
\]
the target \(K_m\) tends to zero.

For any nonzero state \(x\), (4) gives for the **conditional probability on the ring**
\[
 Q(x,\{x\})=
 \frac{(r^2+(1-r^2)w)(r^{m-2}+(1-r^{m-2})w)}
             {r^m+(1-r^m)w}
                          \ge \frac1{1+w/r^m}.
\]
The weight of paths staying at that state at all \(k\) steps in the artificial transition product therefore gives
\[
                 {\rm Tr}(Q^k)\ge N(1+w/r^m)^{-k}\to\infty .
\]
The distinction is that the conditional transition is sampled under a closing constraint at distance \(m\). Repeating it as a free transition treats a very rare conditioned state as nearly absorbing. The true ground transition here is \(T^2\) as a Markov kernel. Its product trace is \(1+Nr^m\). A small trial trace alone would still leave the sum of conditional divergences in (1).

## Not done / not checked

GAP: A nearby-slice law on a Wilson ring includes an integral over the complement. No smallness of the proposed trial functionals or density-ratio errors is established for the physical Wilson sequence. The last example uses nonlocal finite-state kernels. No continuum construction, uniqueness or physical mass gap follows.

## Resume here

Try adjusting the empirical trial on rare rows while paying the conditional divergence against the actual neighboring pair law. Keep the full log trace and the indicated orientation of each relative entropy, including in a finite-tag implementation.
