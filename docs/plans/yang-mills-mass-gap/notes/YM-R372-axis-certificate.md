# YM-R372 | One additional finite length for the spatial excess

## Result

Let \(g\) be a finite log partition function on integer boxes of four positive lengths, invariant under permutations. For each transverse triple \(A\), assume \(f(u)=g(u,A)\) has nondecreasing increments and \(f(u)/u\) nonincreasing for \(u\ge1\). The same comparison on lengths at least two works with both hypotheses restricted to that range. Define
\[
 \begin{aligned}
 K(h;x)&=2g(h,x_1,x_2,x_3)-g(2h,x_1,x_2,x_3),\\
 K_b&=K(b;(2b,2b,2b)),\qquad F(u)=g(u,b,2b,2b),\\
 Z_l&=F(2b)-\frac{2b}{l}F(l),\qquad
 P(x)=\prod_{i=1}^3(x_i/b-1).
 \end{aligned}
\]
For **every** \(l\ge2b,\ h\ge b,\ x_i\ge2b\) in the allowed range we obtain
\[
       \boxed{\quad 0\le Z_l\le K_b,\qquad
          0\le K(h;x)\le Z_l+P(x)(K_b-Z_l).\quad}                  \tag{1}
\]
Thus the common term can be specified by just one additional finite log integral. Its length may be unrelated to the target periods, including smaller than all of them. Every real \(z\le\sup_{l\ge2b}Z_l\) may replace \(Z_l\) on the right of the cost bound. The case \(z=0\) recovers the direct product of stretch factors.

## Labels

**conjectured**. Finite paper certificate for the comparison in YM-R370 Section 2. It uses the convexity and ratio inequalities in YM-R165 and YM-R168 for the Wilson application. No new measurement. A separate formal packet is YM-R385.

## Evidence

### 1. A slope estimate with an arbitrary reference

The key is that for every allowed \(j,l\),
\[
                         f(j+1)-f(j)\le f(l)/l .                    \tag{2}
\]
Indeed the left side is at most \(f(j)/j\) by the ratio inequality. If \(l\le j\), use \(f(j)/j\le f(l)/l\). If \(j\le l\), increase the increment up to \(l\) before applying the first assertion there. The sign of \(f(l)\) is unrestricted. Equivalently, use the increment at \(\max(j,l)\) and then decrease the ratio index to \(l\). Hence
\[
                 f(v)-f(u)\le(v-u)f(l)/l,\qquad v\ge u .           \tag{3}
\]
Also \(2f(h)-f(2h)\) is nonnegative by the ratio bound and nonincreasing by comparing the two increments at \(2h,2h+1\) against two copies of that at \(h\).

Set \(G(u)=g(u,2b,2b,2b)\). By symmetry \(G(b)=F(2b)\). Comparing at \(l\) on the second axis gives \(G(l)\le2F(l)\). Formula (3) on \(G\) yields
\[
 G(2b)-G(b)\le b\,G(l)/l\le 2b\,F(l)/l.
\]
Thus \(Z_l\le K_b\). The nonnegativity follows from the ratio comparison at \(2b,l\).

### 2. A common linear subtraction

Use \(q=g(l,b,2b,2b)/(l b(2b)^2)\), \(R(N)=g(N)-q|N|\), with \(|N|\) the volume. For periods \(c,d\ge2b\), the axial ratio in each transverse direction gives
\[
                      g(l,b,c,d)/l\le q b c d .
\]
Applying (3) in the remaining direction gives \(R(v,b,c,d)\le R(2b,b,c,d)\) at \(v\ge2b\). Increasing each spatial side in turn therefore gives
\[
                     R(b,x_1,x_2,x_3)\le Z_l .                     \tag{4}
\]
At \(C=(2b,2b,2b,2b)\), \(R(C)=2Z_l-K_b\). To propagate this lower value it suffices to prove, with \(u\ge2b\) and the other three sides all at least \(2b\), that
\[
     Z_l-R(u,A)\le (u/b-1)\big(Z_l-R(2b,A)\big).                    \tag{5}
\]
The convex increments give
\[
     b(R(u,A)-R(2b,A))\ge(u-2b)(R(2b,A)-R(b,A))
\]
by comparing the intervals \([b,2b]\) and \([2b,u]\). Use the upper bound (4) on the last term with the nonpositive coefficient. Rearrangement proves (5). This also holds at \(u=2b\). Applying (5) in the three axes in succession gives the product bound on the deficit starting from \(K_b-Z_l\). Together with (4) this proves (1) at \(h=b\) because the linear subtraction cancels exactly. Time monotonicity gives (1) for all \(h\ge b\).

### 3. Precision of the certificate

The numbers \(Z_l\) are nondecreasing in \(l\). They are bounded above by \(K_b\) by Section 1. Since \(P(x)\ge1\), a smaller common term gives a weaker upper bound. The supremum version follows by continuity, also if it is not attained. For \(x_i=2n\), \(n\ge b\), and \(0\le z\le\sup Z_l\),
\[
      \frac{K(h;x)}{(2n)^3}\le \frac{z}{(2n)^3}+\frac{K_b-z}{b^3}.
\]
For a positive compact transfer in the \(F\)-direction with finite trace at \(2b\) put \(z_F(u)=\log{\rm Tr}(T_F/\|T_F\|)^u\). Then
\[
                 Z_l=z_F(2b)-(2b/l)z_F(l),\qquad
           0\le z_F(2b)-Z_l\le(2b/l)K_b .
\]
For the last inequality first use \(z_F(l)\le z_F(2b)\), then \(z_F(2b)=\lim_{v\to\infty}Z_v\le K_b\). In particular \(l\ge 2b\max(1,K_b)\) gives a loss at most one. This does **not** show that the finite input itself is large. A single doubled reference \(l=4b\) can lose half the common term, as occurs with a flat multiplicity of equal top values. The certificate introduces no assumption of a spectral gap and no bound on the rate of convergence of the individual eigenvalues.

## Not done / not checked

GAP: The finite inequalities need independent review. In the physical application the size of the excess \(K_b-z\) remains an additional issue. Even its boundedness at \(b\) of order \(\sqrt t\) allows a divergent total cost on the physical trajectory. The argument gives neither the seed nor the mass gap.

## Resume here

Keep the period \(l\) free when proving (2), and keep the direction of (4) in the extrapolation. The finite statement may be formalized before using any infinite-dimensional transfer comparison.
