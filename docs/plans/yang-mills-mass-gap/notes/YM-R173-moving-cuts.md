# YM-R173 | Moving two Wilson cuts one link at a time

## Result

Consider the actual periodic four-dimensional fundamental \(SU(2)\) Wilson law. Move two spatial cuts away from one slice by updating each crossing independently with probability \(p\). On these intermediate cuts there is an exact formula for the loss of mutual information with the original slice. Its lower bound involves the sum of the informations of individual links **conditioned on the other observed links**.

At a coupling \(t\sim a\log M\), temporal period \(m=LM\) even and \(0<a<1/2\), any transfer cost bounded away from zero forces this sum to be a vanishing fraction of the full mutual information on most intermediate cuts. A sufficiently weak converse bound on a positive proportion of cuts would give the seed. We give a test equivalent to a frequent seed after changing the fixed physical length. We do not establish the required lack of redundancy.

## Labels

**conjectured**. Analytic argument in collaboration with a parallel Codex investigation. We use the setting of YM-R13 and the positive transfers of YM-R96 and YM-R172. The entropy and total variation ingredients are classical. We include the proofs in our conventions. No measurement.

## Evidence

### 1. Physical marginals

Write \(m=2l\ge8\), take spatial periods \(2m\) and let \(V=(2m)^3\). Use product probability Haar. At \(t\ge0\) let \(D\) be the positive unprojected one-step kernel of YM-R172, with one half of the spatial price at each end and interaction \(e^{-t(1-x_e\cdot y_e)}\) at every crossing. The scalar product is in unit quaternions. The site gauge projector \(P\) commutes with \(D\), so \(T=DP\) has \(TD=DT=T^2\). Both kernels are strictly positive and continuous with positive semidefinite operators. All transfer powers below have the same spatial box. Put
\[
 Z_j=\operatorname{Tr}T^j,\qquad \lambda=\|T\|,\qquad
 S_j=Z_j/\lambda^j,\qquad K(j;m)=2\log Z_j-\log Z_{2j},\quad K_m=K(m;m).
\]
Throughout this note Six at \(m\) means \(t\ge0\) and \(50Z_m^2\le53Z_{2m}\), the strip test of YM-R170 section 1. Since both partition integrals are strictly positive, taking logarithms identifies this with \(K_m\le\log(53/50)\) at \(t\ge0\). This is a direct definition and does not require a comparison with the cube jump. In particular \(1\le S_{2j}\le S_j\), so \(\log S_j\le K(j;m)\).

Let \(U\) be the time-zero field, \(O\) the field at time \(l\), and \(X=(X_+,X_-)\) the fields at times \(n,-n\) on the \(m\)-ring. Write \(F_n=I(U;X)\) in nats. For each \(1\le n\le l-2\) use the following separate lifted law on \(U,X\) and the neighboring pair \(Y\) at \(n+1,-n-1\):
\[
 \frac{1}{Z_m}T^n(U,X_+)T^n(U,X_-)\,D(X_+,Y_+)D(X_-,Y_-)
                         T^{m-2n-2}(Y_+,Y_-).                   \tag{1}
\]
Keep the middle field \(O\) in the last factor by splitting it into two powers \(T^{l-n-1}\). In each of the two arms at least one \(T\) is present on each side of \(D\). Integrating out \(Y\) or \(X\) recovers the physical joint law with \(U,O\) of the remaining pair. Thus (1) is a probability law and the two endpoint informations equal \(F_n,F_{n+1}\). This uses no approximation from long columns. The joint law of \(X,Y\) itself has been changed. We never use a common lift for multiple \(n\)'s.

Index the \(6V\) crossing pairs of individual links by \(i\). For a mask \(A\) of indices let \(C_A\) record \(Y_i\) if \(i\in A\) and \(X_i\) otherwise. Each such cut separates \(U\) from \(O\) in (1). Indeed the only factors across the two banks, after absorbing spatial weights, are \(e^{t X_i\cdot Y_i}\). Conditioning on one end of each leaves a product of a left and a right density. Consequently
\[
                K_m/2\le I(U;O)\le I(U;C_A).                    \tag{2}
\]
For the first inequality, as in YM-R13, the density of \(U,O\) is \(T^l(u,o)^2/Z_m\) with common marginal \(h\). Its affinity with \(h\otimes h\) is \(\langle\sqrt h,T^l\sqrt h\rangle/\sqrt{Z_m}\le\lambda^l/\sqrt{Z_m}\). Jensen bounds the affinity below by \(e^{-I(U;O)/2}\). Taking fourth powers and using \(\lambda^{2m}\le Z_{2m}\) proves (2).

### 2. A conditional contraction

Suppose a joint law of \(x,y\) consists of one factor \(k(x,y)>0\) and arbitrary separate left and right weights. Assume compact supports and a continuous kernel, with
\[
      k(x,y)k(x',y')\le e^{4b} k(x,y')k(x',y)
                   \quad\text{for all }x,x',y,y',\qquad b\ge0 .
\]
Let \(L\) be the conditional channel \(x\mapsto y\). For every input law and every \(H\to x\to y\) using \(L\),
\[
                         I(H;y)\le\tanh^2(b)\,I(H;x).            \tag{3}
\]
We recall the total variation and strong data processing arguments. For background see S. N. Cohen and E. Fausti, *Hyperbolic contractivity and the Hilbert metric on probability measures*, arXiv:2309.02413, and Y. Polyanskiy and Y. Wu, *Strong data-processing inequalities for channels and Bayesian networks*, arXiv:1508.06025. See especially Cohen and Fausti, Corollary 5.2.1 and Remark 15, and Polyanskiy and Wu, (9), Theorem 3 and (17). For the finite matrix version of the normalized second singular value estimate see T. Lehmann, M.-K. von Renesse, A. Sambale and A. Uschmajew, Optimization Letters 16 (2022), 2209–2220, (8) and the discussion after Theorem 4, DOI 10.1007/s11590-021-01830-0. The distinction between a fixed prior and a supremum over priors matters in passing to KL.

For any two rows the density ratio has maximum \(v\) and minimum \(u\) with \(v/u\le e^{4b}\). Its mean is one under the denominator row. By linear interpolation for the positive part the variation distance, in the convention \(\sup_E|\mu(E)-\nu(E)|\), is at most \((v-1)(1-u)/(v-u)\) when the rows differ. For fixed \(v/u\) this is maximized at \(v=1/u\), giving at most \(\tanh b\). The same holds in reverse for **any** prior on \(x\) because the cross ratio is unchanged. Either conditional averaging operator therefore contracts oscillation by at most \(\tanh b\).

For a fixed input law let \(B f(y)=\mathbb E[f(x)\mid y]\) and \(B^*\) be the forward conditional averaging. The positive self-adjoint \(B^*B\) on centered functions is compact. The density against the product of marginals is a bounded continuous kernel on their supports, so \(B,B^*\) are Hilbert–Schmidt and map \(L^2\) into continuous functions. Every eigenfunction at a nonzero eigenvalue has a continuous representative. Taking oscillations bounds its eigenvalue by \(\tanh^2 b\) since a nonzero centered eigenfunction is nonconstant. This bounds the squared norm of \(B\) on centered functions. Applying it to a centered density ratio gives contraction of \(\chi^2\) for this prior.

For any two input laws \(P_1,P_0\) of finite relative entropy write \(P_s=(1-s)P_0+sP_1\). With densities \(f_i\) against a common measure,
\[
 {\rm KL}(P_1\Vert P_0)=
   \int_0^1 (1-s)\int\frac{(f_1-f_0)^2}{(1-s)f_0+s f_1}\,d\mu\,ds .
\]
This follows from the second derivative of \(z\log z\) with endpoint limits by nonnegativity. The inner integral equals \(\chi^2(P_1\Vert P_s)/(1-s)^2\) for \(0<s<1\). Apply the squared norm estimate with prior \(P_s\) and the same forward channel for each \(s\), then integrate. Take \(P_0\) the marginal and \(P_1\) the input conditional on \(H\), and average. This proves (3) for the finite informations used here. At \(b=0\) the channel is independent of its input. The coefficient is sharp for this general cross-ratio hypothesis. On two signs with uniform weights and kernel \(e^{bxy}\) the output mean is the input mean times \(\tanh b\). Input laws with means \(\pm\varepsilon\) chosen with equal probability give mutual information \(\varepsilon^2/2+O(\varepsilon^4)\) before the channel and \((\varepsilon\tanh b)^2/2+O(\varepsilon^4)\) after, by the binary entropy expansion. This control is independent of the Wilson equilibrium restrictions.

### 3. A differential inequality on the cuts

Under (1), sample a mask independently of the fields, including each index with probability \(p\). Let
\[
 F_n(p)=\mathbb E_A I(U;C_A),\qquad
 J_n(p)=\mathbb E_A \sum_i I(U;C_{A,i}\mid C_{A,-i}).
\]
All informations are for fixed masks before averaging. In particular \(F_n(0)=F_n\), \(F_n(1)=F_{n+1}\). Fix \(i\), draw the mask on the other indices and denote the corresponding observed values by \(R\). Once they are fixed, the cut factorization leaves \(e^{t X_i\cdot Y_i}\) as the only interaction between the two sides. Integrating the remaining unobserved coordinates gives a joint density proportional to a left weight depending on \(U,X_i\), this interaction, and a right weight depending on \(Y_i\). This proves the conditional chain \(U\to X_i\to Y_i\). The log cross ratio is \(t(x-x')\cdot(y-y')\le4t\). Set
\[
  a_i=I(U;X_i\mid R),\quad b_i=I(U;Y_i\mid R),\qquad
  c=\operatorname{sech}^2t .
\]
Apply (3) conditional on the observed values, then integrate, to get \(b_i\le(1-c)a_i\). The product Bernoulli expectation is a polynomial. Differentiating one mask coordinate at a time and using the chain rule yields
\[
 \begin{aligned}
  -F'_n(p)&=\sum_i\mathbb E_{A_{-i}}(a_i-b_i),\\
  J_n(p)&=\sum_i\mathbb E_{A_{-i}}[(1-p)a_i+p b_i],\\
  (1-pc)(-F'_n(p))&\ge c J_n(p).                               \tag{4}
 \end{aligned}
\]
In particular \(F_n(p)\) decreases and \(-F'_n(p)\ge cJ_n(p)\), including endpoints by continuity. At \(t=0\) all informations vanish. Since \(F_n(1)=F_{n+1}(0)\), the physical sequence \(F_n\) decreases as well. The contraction applies to the conditional information left after the other observations are retained. Replacing their sum by \(F_n(p)\) without proof would lose the main difficulty.

### 4. How much redundancy would a persistent cost require?

The physical law of \(U,X\) has a product majorant. Indeed by positivity of the kernel as an operator,
\[
 T^n(u,x_+)T^n(u,x_-)\le T^n(u,u)
                    \sqrt{T^n(x_+,x_+)T^n(x_-,x_-)}.
\]
Multiply by \(T^{m-2n}(x_+,x_-)/Z_m\). The right side now separates \(u\) from the pair and has integral at most \(Z_n^2\lambda^{m-2n}/Z_m\) by the operator norm bound. Dividing by its integral gives a product law. The KL divergence of the joint law relative to this product is at most the log of the upper bound. The relative entropy of the true joint law with respect to any product is at least its mutual information. Therefore
\[
           K_m/2\le F_n(p)\le F_n(0)
                \le 2\log S_n-\log S_m\le2K(n;m).               \tag{5}
\]
In particular \(F_1(0)\le24tV\) since \(Z_1\le1\) from the diagonal and \(\lambda\ge e^{-12tV}\) by testing the constant function. The latter follows from \(3V\) spatial and \(3V\) crossing prices bounded by two per step.

Suppose \(K_m\ge\kappa>0\). Integrate \(-(\log F_n)'\) and telescope over the **physical** endpoints. From (2), (4) and (5),
\[
   \sum_{n=1}^{l-2}\int_0^1\frac{J_n(p)}{F_n(p)}\,dp
       \le \cosh^2 t\,\log(48tV/\kappa).                         \tag{6}
\]
On \(m=LM\) with fixed \(L>0\), \(t\sim a\log M\), \(a>0\), the average per step on any interval of length at least a fixed positive fraction of \(m\) is \(O(M^{2a-1+o(1)})\). If \(a<1/2\), outside a fraction tending to zero of the pairs \((n,p)\) this ratio is at most \(M^{-\alpha}\) for every fixed \(0<\alpha<1-2a\), by Markov's inequality for that \(\alpha\). This is an assertion about the averaged mask quantities. It also bounds the fraction of masks with large individual sums relative to \(F_n(p)\) by Markov's inequality. It need not bound a supremum over masks.

### 5. A sufficient test and its converse with a change of length

Let \(B=1/40\), \(L_m=m\operatorname{sech}^2t/(128\log m)\). Consider the region
\[
      \lceil m/4\rceil\le n\le l-2,\quad 0\le p\le1 .
\]
Give it counting measure times Lebesgue measure. Test whether the subset on which
\[
                         F_n(p)\le B+L_m J_n(p)                 \tag{7}
\]
has measure at least \(m/16\). On that set (4) implies \(-F'_n\ge (128\log m/m)(F_n-B)\). If any cut already has \(F_n(p)\le B\) then the last one does. Otherwise integrate the logarithm of \(F_n(p)-B\) on the concatenated intervals. Monotonicity on the remaining set gives
\[
            K_m\le2F_{l-1}\le1/20+48tV\,m^{-8}.
\]
For a finite sufficient check one can require \(48tV m^{-8} \le 3/53-1/20\), using the strict logarithm bound. At any fixed logarithmic slope the error tends to zero. Eventually this is below \(\log(53/50)\), which is at least \(3/53>1/20\) by integrating \(1/x\) from 1 to \(53/50\). Exponentiating gives \(50Z_m^2<53Z_{2m}\), hence Six.

Conversely assume a Six hit at \(m_0\ge512\), at this coupling. Take \(m=4C m_0\) with a fixed positive integer \(C\). On the indicated region \(n\ge u=Cm_0\). To show the geometry explicitly write \(Z_j^{[r]}=Z_t(j,2r,2r,2r)\), so \(K(j;r)=2\log Z_j^{[r]}-\log Z_{2j}^{[r]}\) and \(K_u=K(u;u)\). Only the application of the spatial density bound changes the spatial box in this comparison. By the Wilson density comparison in YM-R165 and the rate in YM-R170,
\[
     F_n(p)\le 2K(n;m)\le 2(2m/u-1)^3 K_u
          \le \frac{2\cdot7^3}{1699/100}\,(1/400)^{C/600}.
\]
For example \(C=1200\) makes this less than \(B\). The length interval has at least \(m/16\) indices, so (7) holds throughout it. Consequently on any logarithmic trajectory with \(M\to\infty\), existence of one positive integer multiplier before frequency for (7), including even \(m\), is equivalent to the corresponding frequent Six test. In the forward direction only eventual smallness of \(tV m^{-8}\) was needed. The restriction \(a<1/2\) explains when the permissible coefficient in (7) grows and (6) forces vanishing ratios. It is not needed for the equivalence.

## Not done / not checked

GAP: proving (7) independently of a cost or clustering bound is open. For arbitrary distributions a shared bit repeated in every observed coordinate gives positive mutual information and zero conditional sum. Independent small bit errors give strictly positive examples arbitrarily close to this situation at fixed cut size at least two. The Wilson equilibrium law is special. The time dependence and the joint distribution of the observed links matter. Neither a physical seed nor a continuum mass gap follows unconditionally.

## Resume here

Test what remains true after deleting many links or all links incident to a growing cube on the same slice. Investigate whether conditional laws on the resulting spatial regions can bound the redundancy in (7) using Wilson-specific information.
