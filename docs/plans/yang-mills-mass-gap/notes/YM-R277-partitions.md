# YM-R277 | Nearly equal classes in a frozen transfer law

## Result

Take the projected positive fundamental \(SU(2)\) Wilson transfer \(T\) on a fixed three-dimensional spatial torus of side lengths at least four, with even time period \(m=2r\ge4\), and let \(\lambda_0\) be its largest eigenvalue. Write
\[
 x_i=(\lambda_i/\lambda_0)^m,\quad
 S_j={\rm Tr}(T^j)/\lambda_0^j,\quad
 D_h=\log(S_m/S_{m+r}),\quad
 \delta=1-e^{-2D_h},\quad K_m=2\log S_m-\log S_{2m}.
\]
Use the Wilson transfer properties of YM-R264 and the projected kernel convention of YM-R215. In particular \(T\) is trace class and positive semidefinite as an operator, with continuous strictly positive kernel separately invariant at each endpoint. Pointwise positivity alone would not suffice for the spectral argument. The balancing also uses atomless splitting within the site-invariant sigma algebra, verified for this law in Section 3.

Use the true equilibrium spatial marginal \(\mu\). Let \(\mathcal P\) be the law of opposite spatial slices, and \(A=\sqrt{d\mathcal P/d\mu^2}\) its nonnegative square-root density. Put \(n=\#\{i:x_i\ge1/2\}\), counting multiplicity.

For \(0\le\delta\le1/4\) there is a measurable site-gauge-invariant labeling \(L\) with exactly \(n\) values of equal \(\mu\)-probability such that
\[
 \boxed{\begin{aligned}
   |K_m-\log n|&\le 6\delta,\\
   \iint |A(x,y)-\sqrt n\,{\bf1}_{L(x)=L(y)}|^2\,d\mu(x)d\mu(y)
                  &\le 2^{14}\delta,\\
   \Pr(L(X_0)\ne L(X_j))&\le 2^{14}\delta
                                   &&(0\le j\le m).
 \end{aligned}}                                                     \tag{1}
\]
Here \(X_j\) are actual spatial slices on the ring. The constants allow arbitrarily many labels. In particular the opposite pair has total variation distance at most \(128\sqrt\delta\) from this experiment. Choose a uniform label and take two conditionally independent samples of \(\mu\) in its cell.

In the limit \(\delta\to0\) this describes the best fair binary statistic uniformly even for changing \(n\). Its information about an opposite slice is at most \(\log2+o(1)\) for even \(n\) and at most \((1-1/n)\log2+o(1)\) for odd \(n\), with matching lower bounds. The optimal error of predicting that bit is within \(o(1)\) of zero for even \(n\) and \(1/(2n)\) for odd \(n\). In particular if \(K_m\ge1/20\) along such a sequence, the best information is at least \((2/3)\log2-o(1)\).

## Labels

**conjectured**. Finite paper argument. Uses the normalized transfer construction in YM-R264. Compare the extraction of a single row bit in YM-R275. Here the goal is approximation of the full joint density by a partition, independently of the number of cells. No physical estimate on \(D_h\) is assumed except when stating conditional implications. No measurements or formal replay.

## Evidence

### 1. The square root and its row defect

Write \(u=1/S_m\). Against slice probability Haar \(dx\) the equilibrium density is
\[
 a(x)^2=T^m(x,x)/{\rm Tr}\,T^m,\qquad
 A(x,y)=\frac{T^r(x,y)}{\sqrt{{\rm Tr}\,T^m}\,a(x)a(y)} .
\]
It is strictly positive and continuous. The rows \(H_x=A(x,\cdot)\) are unit vectors in \(L^2(\mu)\) where \(d\mu=a^2dx\). Conjugation by multiplication by \(a\) shows that \(A\) as an operator has eigenvalues \(\sqrt{u x_i}\). Let
\[
                 F(x,y)=\langle H_x,H_y\rangle .
\]
This is the kernel of the operator square \(A^2\). The **pointwise** square of \(A\) is the density of \(\mathcal P\). In particular \(0\le F\le1\) and \(F(x,x)=1\). We have
\[
 \begin{split}
  \int F(x,y)^2\,d\mu(y)&=\|A H_x\|^2\le u,\qquad
                         \iint F\,d\mu^2=\langle1,A^2 1\rangle\le u,\\
  \iint F^2\,d\mu^2&=u^2\sum_i x_i^2\ \ge\ u(1-\delta).
 \end{split}                                                       \tag{2}
\]
The last inequality is Cauchy for \(\sum_i x_i^{3/2}=S_{m+r}\). Put
\[
 d_x=u-\int F(x,y)^2\,d\mu(y),\qquad
 e_x=\int F(x,y)(1-F(x,y))\,d\mu(y).
\]
Both are nonnegative with mean at most \(\delta u\) each. Two other consequences are
\[
 \begin{aligned}
 \|A-F/\sqrt u\|_{\rm HS}^2
      &=u\sum_i x_i(1-\sqrt{x_i})^2\le\delta,\\
 |nu-1|&\le2u\sum_i x_i(1-x_i)\le2\delta.
 \end{aligned}                                                     \tag{3}
\]
Indeed \(|{\bf1}_{z\ge1/2}-z|\le2z(1-z)\) on the unit interval and \((1-\sqrt z)^2\le1-z\). The integer \(n\) is positive and finite. Since \(K_m=\log S_m-\log(S_{2m}/S_m)\), \(1-\delta\le S_{2m}/S_m\le1\) and \(1/2\le nu\le3/2\), the first line of (1) follows by the mean value inequality for logarithms.

### 2. A transitive rule on most rows

Call a point good if \(d_x+e_x\le u/128\). The bad set has \(\mu\)-mass \(\beta\le256\delta\). For a good \(x\) put
\[
                  C_x=\{z:F(x,z)>71/72\}.
\]
On its complement \(F(x,z)^2\le71 F(x,z)(1-F(x,z))\). Thus \(\mu(C_x)\ge u-d_x-71 e_x\ge(57/128)u\).

No two good points \(x,y\) have \(1/5\le F(x,y)\le4/5\). Otherwise, at every \(z\in C_x\),
\[
       |F(y,z)-F(y,x)|\le\|H_z-H_x\|<1/6.
\]
The contribution to \(e_y\) from \(C_x\) alone is at least \((29/900)(57/128)u>u/128\), a contradiction. On the good set declare \(x\sim y\) when \(F(x,y)>4/5\). This is an equivalence relation. In fact two successive such pairs have row distances strictly less than \(\sqrt{2/5}\) each. The distance of the endpoints is strictly less than \(2\sqrt{2/5}\), so their inner product exceeds \(1/5\), hence exceeds \(4/5\).

These classes are relatively open in the good set by continuity. There are at most countably many since the spatial field space is second countable. The definitions up to this point are intrinsic to the normalized rows. Each class is a union of site gauge orbits by the separate endpoint invariance of the transfer. For any measurable measure-preserving bijection \(\sigma\) with measurable inverse and \(A(\sigma x,\sigma y)=A(x,y)\) pointwise, the row defects and good set are invariant and \(\sigma\) permutes the good classes. An arbitrary balancing of classes need not commute with every such symmetry.

### 3. Counting, discarding and balancing

Let \(m_i\) be the masses of the good classes. For good pairs,
\[
   |{\bf1}_{x\sim y}-F(x,y)^2|
                  \le \tfrac94 F(x,y)(1-F(x,y)) .
\]
On a high pair use \((1+F)/F\le9/4\) and on a low one use \(F/(1-F)\le1/4\). Integrate in \(y\), compare the full square row with \(u\), and integrate in good \(x\). The missing integral over bad \(y\) costs at most \(\beta u\) by symmetry and (2). This yields
\[
         \sum_i m_i |m_i/u-1|
                       \le D,\qquad D=\beta+\tfrac{13}{4}\delta .
                                                                    \tag{4}
\]
The total mass of classes of size less than \(u/2\) is at most \(2D\). Among the remaining \(k\) classes, \(\sum|m_i-u|\le2D\), so \(|ku-1|\le\beta+4D\).

Keep at most \(n\) of these \(k\) classes, retaining all when \(k\le n\). In each kept class keep mass \(\min(m_i,1/n)\) in a separate cell and use all unassigned mass to fill the \(n\) cells to \(1/n\). These choices can be made measurably with site invariance. For Wilson slices a fixed spatial plaquette price has no atoms under \(\mu\). Indeed the four distinct links have an absolutely continuous joint law against product Haar, and the real part of their Haar product has no atoms. Restricting to any invariant subset preserves absence of atoms. Cutting repeatedly by this same observable suffices. More generally one needs the ability to split sets in the allowed sigma algebra.

Let \(E\) denote the set of points not kept in place, counting all originally bad points. Charging discarded large classes by \(u\) each, all deviations of the \(k\) large masses by their joint allowance \(2D\), and the change of target size on the kept cells by \(|nu-1|\), gives
\[
 \mu(E)\le\beta+2D+(k-n)_+u+2D+|nu-1|
      \le2\beta+8D+4\delta\le2600\delta.                           \tag{5}
\]
The estimate covers \(k=0\). Outside \(E\) equality of labels is exactly the old equivalence.

### 4. Kernel and path estimates

Set \(B(x,y)={\bf1}_{L(x)=L(y)}\). Integrating over pairs outside \(E\) uses the good-pair inequality, while each changed row costs at most \(u+1/n\) in the integral of \(F^2+B\). Count both positions and use \(1/n\le2u\). This gives
\[
 \frac1u\int |F-B|^2\,d\mu^2
 \le\frac1u\int |F^2-B|\,d\mu^2
 \le \tfrac94\delta+6\mu(E)<125^2\delta
\]
when \(\delta>0\), with zero bound at zero. Changing \(B/\sqrt u\) to \(\sqrt n B\) costs \(|1/\sqrt{nu}-1|\le2\delta\) in second norm by (3). Since \(2\delta\le\sqrt\delta\) in this range, the triangle inequality with (3) proves the second line of (1). For the total variation assertion use Cauchy on the product of the sum and difference of the two unit square roots and divide by two.

At time \(r\) the probability of unequal labels is the integral of \(A(x,y)^2\) where \(B(x,y)=0\). This is bounded by the squared error in (1), with no square-root loss. For any real bounded slice function \(f\) acting by multiplication, the raw pairing at time \(1\le j<m\) is
\[
        \frac{{\rm Tr}(fT^j fT^{m-j})}{{\rm Tr}\,T^m}.
\]
In a transfer eigenbasis its expansion has coefficients \(|f_{ik}|^2\). Average the terms with exchanged indices and apply the arithmetic-geometric mean inequality to \(\lambda_i^j\lambda_k^{m-j}\) and \(\lambda_i^{m-j}\lambda_k^j\). All terms are nonnegative and the result dominates the pairing at \(r\). The sums converge by the Hilbert–Schmidt bounds or the upper arithmetic mean of \(\lambda_i^m,\lambda_k^m\) with the corresponding weights. Sum over cell indicators to prove the last line of (1), with equality of the labels automatic at the two endpoints.

In particular the expected fraction of all times where the observed label differs from the initial one is bounded by \(2^{14}\delta\). This controls a typical time. It need not bound the chance of at least one excursion by the same number. A union bound for the latter would cost a factor of \(m\).

### 5. A fair binary observation

Let \(B_0\) be any fair bit obtained from \(X_0\), using a private independent randomizer if desired. Compare its information about \(Y=X_r\) and the optimal error of predicting it from \(Y\) under the true law and under the equal-cell experiment. The marginal laws of \(X_0,Y\) separately are unchanged. Write \(p_i=\Pr(B_0=1\mid L(X_0)=i)\), so \(\sum_i p_i=n/2\). In the equal-cell experiment the posterior at \(Y\) equals \(p_{L(Y)}\). Conditional entropy and optimal error are therefore
\[
       \frac1n\sum_i h_2(p_i),\qquad
       \frac1n\sum_i\min(p_i,1-p_i),
       \qquad h_2(z)=-z\log z-(1-z)\log(1-z),
\]
using the continuous endpoint values. Both minima over these lists are attained with at most one fractional value. To see this, vary two fractional entries with fixed sum to one of the two extremes using concavity, then repeat. Consequently both minima vanish for even \(n\). For odd \(n\) the fractional value must be \(1/2\), giving minima \((\log2)/n\) and \(1/(2n)\). One deterministic invariant bit realizes the optimizing list by the splitting construction of Section 3.

Write \(b_*=\min(1/2,128\sqrt\delta)\). Applying the same bit channel in both experiments contracts total variation. Since the \(Y\) marginal is identical, the mean absolute difference of posterior probabilities is bounded by \(128\sqrt\delta\). Thus the error changes by at most \(b_*\). The binary entropy difference is at most \(h_2(b_*)\) on average. Indeed \(|h_2(s)-h_2(t)|\le h_2(|s-t|)\) by concavity and symmetry, and one can use Jensen for the average or the trivial \(\log 2\) when the bound is large. These errors hold for every bit, hence also after separate optimization. They prove the information and error statements by subtraction from the fair entropy.

For a concrete lower bound on information one can use the actual label mismatch \(\epsilon=\Pr(L(X_0)\ne L(Y))\) instead. Reveal the mismatch flag in an upper estimate of \(H(B_0\mid Y)\), paying \(h_2(\epsilon)\). On a match the initial label is known. Dropping the rest of the data after retaining this label and the flag costs at most the following amount from matches.
\[
 \Pr({\rm match}) H(B_0\mid L(X_0),{\rm match})
 \le H(B_0\mid L(X_0),{\rm flag})
 \le H(B_0\mid L(X_0)).
\] On a mismatch the cost is at most \(\epsilon\log2\). Thus the optimizing deterministic list gives information within \(h_2(\epsilon)+\epsilon\log2\) from below of the ideal value. At even \(n\) one can predict the initial bit by the same label rule at the opposite slice with error at most \(\epsilon\).

### 6. Limits of the conclusion

The integer estimate in (1) implies \(n\ge2\) eventually on the stated failures. The least ideal information for \(n\ge2\) occurs at three. For an abstract check, split a unit interval with Lebesgue probability into three equal cells and use the transition
\[
 T=(1-\epsilon)P+\epsilon P_1
\]
where \(P\) is averaging within each cell and \(P_1\) is averaging on the whole space. For \(0\le\epsilon\le1\) this is a positive semidefinite operator. Use a disjoint union of three closed intervals of total length one if a continuous kernel is desired. The spectrum is \(1,1-\epsilon,1-\epsilon\) and zero on the remaining subspace. With \(\epsilon>0,\ m\epsilon\to0\), one has \(\delta\to0,\ K_m\to\log3\) and the opposite pair approaches the equal-cell experiment. This example is neither a connected Wilson slice nor a counterexample to its physical trace bound. It shows the parity issue in positive transfers. On a purely atomic space the balancing in Section 3 may be impossible. Without it the good-class construction and (4) still apply.

## Not done / not checked

GAP: the argument gives no reason why the Wilson trajectory has small \(\delta\), or why more than one persistent label is impossible if it does. The labels need no locality or smoothness. Their covariance under additional symmetries can be lost during balancing. A large number of labels is allowed, so a total variation estimate alone gives no uniform continuity bound for their full entropy. No continuum construction or physical gap is obtained.

## Resume here

Test the labels against spatial shifts, center operations and conditional heat flow. To exclude persistent bits using a small-variance or derivative argument one must first smooth them with a controlled cost under the actual field law.
