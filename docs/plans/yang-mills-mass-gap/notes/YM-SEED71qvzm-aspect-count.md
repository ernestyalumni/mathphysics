# YM-SEED71qvzm. A longer time at the same spatial volume for the excited-state test

## Result

Let \(Z\) satisfy the exchange and positive trace hypotheses of YM-R138 §1 at one fixed coupling. Write \(g=\log Z\), \(g(h,L^3)=g(h,L,L,L)\), and
\[
 K_m=2g(m,(2m)^3)-g((2m)^4),\qquad
 F_\tau(L)=\tau^{-1}g(\tau L,L^3)-g(L^4).
\]
The notation \(L^4\) in a box argument means four sides of length L. For \(r>1\) set \(\phi_r(w)=r\log(1+w)-\log(1+w^r)\).
Two sufficient tests are
\[
\begin{array}{ll}
 L\in16\mathbb N,\ L\ge200000,\quad
 F_{9/16}(L)\le\phi_{16/9}(.02165)
     &\Longrightarrow\quad K_{2048L}<1/45,\\[2pt]
 m\ge200000,\quad K_m\le .064
     &\Longrightarrow\quad K_{4096m}<1/45 .
\end{array}                                                        \tag{1}
\]
In the first line the spatial side at entry is L. On the SU(2) Wilson sequence of SEED71qvzl with \(L=2m\), a sufficient limiting test for that line uses just the eigenvalues of the same two short-cylinder matrices as there. With \(e_i=(m/b)\log(\rho_1/\rho_i)\), it is
\[
                       \sum_{i\ge2} e^{-9e_i/8}\le .0209.          \tag{2}
\]
Here and below the comparison to fixed numerical gates uses sufficiently large parameters in that note's regime. The new weight can remove an arbitrarily large tail in the original sum as a matter of spectral algebra. Lattice compatibility across rectangles is essential to (1).

For every fixed rational \(1/2<\tau<1\) there is also a strictly positive sufficient threshold for \(F_\tau(L)\) on sufficiently large sides divisible by the denominator of \(\tau\). The physical multiple needed in the conclusion can depend on \(\tau\).

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson transfer realization, the geometric meaning of the physical threshold and the two-matrix approximation. This is a paper proof. Two author-side readers checked the rotations, numerical gates and the matrix implication. It gives no measured seed. The aspect change and numerical constants came from an author-side parallel scalar check.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 392e5cbd6:"$N/YM-R138-sharp-entropy.md"
git show 392e5cbd6:"$N/YM-R138b-diagonal.md"
git show 392e5cbd6:"$N/YM-SEED71qvzl-short-cylinder.md"
~~~

### 1. Entropies at a pair of powers

For each fixed triple of transverse sides assume simultaneous convergence at all positive integer times of the power traces of one sequence of finite positive semidefinite matrices. The limiting partition functions are positive and invariant under permutation of the four sides. We work on one finite spectrum at a time.

Fix \(1<r\le2\). Let \(p\) be a probability vector with \(\sum p_i^r=e^{-\phi_r(w)}=c\). Take \(0<w<1\), and write \(\ell(w)=-\log w\). We show
\[
 \begin{split}
 \sum p_i^t &\le \frac{1+w^t}{(1+w)^t}\quad(1<t<r),\\
 H(p)&\ge \log(1+w)+\frac{w\ell(w)}{1+w},\\
 H(q)&\le H_r(w):=\log(1+w^r)+\frac{r w^r\ell(w)}{1+w^r},
       \qquad q_i=p_i^r/c .                                        \tag{3}
 \end{split}
\]
Here \(H\) is Shannon entropy in nats. All formulas have their rank-one interpretation at zero.

Put \(A_t(x)=(1-x)^t+x^t\), \(d=w/(1+w)\). Since \(c=A_r(d)>2^{1-r}\), the largest mass is at least \(c^{1/(r-1)}>1/2\). Write it as \(1-s\), and the remaining masses as \(s\mu_i\), so \(s\le d\) by \(c\le A_r(s)\). For \(s\le x\le d\), integrating powers on \([x,1-x]\) gives
\[
        -A_t'(x)\le\frac{t(t-1)}{r(r-1)}s^{t-r}(-A_r'(x)).
\]
Also \(A_r(s)-A_r(d)=s^r(1-\sum\mu_i^r)\) and
\(1-\sum\mu_i^t\ge(t-1)(1-\sum\mu_i^r)/(r-1)\) by concavity in t. Integration and subtraction of \(s^t(1-\sum\mu_i^t)\) prove the first line. Differentiating at \(1+\) gives the second.

At \(r-\) there is equality of the two power sums at r, so the derivative of the left side is at least that of the right side. Multiplying by \(-r/c\) and adding \(\log c\) gives exactly the bound on \(H(q)\) in (3). This avoids a size restriction on the logarithm of w.

### 2. The comparison on actual integer boxes

Set \(\tau=1/r\). For any fixed transverse triple write \(f\) for the log trace on the variable axis and
\[
 P(v)=r f(\tau L v)-f(Lv),\qquad
 \phi_r(w_v)=P(v).
\]
On a finite approximant, the entropy vectors at the two lengths have the form in (3). Convexity of f makes P nonincreasing. In the range of (3), for \(v\ge1\),
\[
       -vP'(v)=rH(p)-H(q)-P(v)
             \ge w_v\phi_r'(w_v)\ell(w_v).
\]
The right hand side is the binary equality case. Thus \(w_v\le w_1^v\). The long-axis cost satisfies
\[
             0\le v f(L)-f(vL)\le(v-1)H_r(w_1),                    \tag{4}
\]
since the derivative of this cost divided by v, meaning the derivative of \(f(L)-f(vL)/v\), is \(H(p_L(v))/v^2\), where \(p_L(v)\) uses length vL. The entropy there is at most \(H_r(w_v)\le H_r(w_1)\). The lower bound holds without smallness. All these conclusions hold at zero by rank one. For limiting initial w strictly inside the allowed upper range, both endpoint comparisons pass through the common sequence at integer lengths.

For a change of one transverse side from L to \(vL\), the old cost at \((\tau L,L)\) on the distinguished axis is \(P=\phi_r(w)\). The other two transverse sides are fixed. Exchange gives the new cost
\[
           vP-rE_{\tau L}+E_L\le vP+(v-1)H_r(w),                  \tag{5}
\]
where the E terms are dilation costs on the changed axis, with the distinguished side fixed at the indicated length. In the last term both old sides equal L, so the rotated short-time test on the changed axis is exactly P. This is the point where permutation symmetry is used.

While the upper argument y of \(\phi_r^{-1}\) on the right of (5) stays below \(\phi_r(W)\), its inverse has logarithmic growth per unit v bounded above by
\[
 b_r(W),\qquad
 b_r(w)=\frac{\phi_r(w)+H_r(w)}{w\phi_r'(w)}
  =\frac{(1+w)(1+w^r)\log(1+w)/w+(1+w)\ell(w)w^{r-1}}{1-w^{r-1}}.   \tag{6}
\]
Indeed \(y'\le y+H_r(\phi_r^{-1}(y))\), and the two terms in (6) increase. For the first use monotonicity of \((1+w)\log(1+w)/w\) by differentiation. For the second, \(\ell/(e^{(r-1)\ell}-1)\) decreases in \(\ell>0\).

Use a step size d making \(\tau d\) integral, and start with \(L_0\) divisible by d. Choose \(0<u<W\) strictly in the above small range and A such that
\[
 \frac{3b_r(W)d}{L_0}<\log(W/u),\qquad
 3b_r(W)(1+d/L_0)< A<\ell(u).                                     \tag{7}
\]
Start with \(F_\tau(L_0)\le\phi_r(u)\). For a step from L to \(L+d\), first make all three transverse changes, rotating the next old side into position. The first inequality in (7) excludes a first hit of W even in those intermediate comparisons. Then rescale the two times by \(1+d/L\). Section 2's short-axis inequality gives, with \(\ell_L=\ell(\phi_r^{-1}(F_\tau(L)))\),
\[
        \ell_{L+d}\ge(1+d/L)(\ell_L-3b_r(W)d/L),\qquad
        \ell_L\ge A+\frac{L}{L_0}(\ell(u)-A).                       \tag{8}
\]
The latter follows by subtracting A and iterating. The zero-cost case persists. These bounds use real interpolation of one finite spectrum or a scalar comparison only.

To return to \(K_n\), take n divisible by d with \(n\ge L_0\). Suppose the intermediate mixed costs at every L from n to \(2n-d\) in steps d give \(H_r(w)\le h\). In growing the cube through the four one-axis changes of each step, (4) then gives \(g_{\rm new}-h\ge(1+d/L)(g_{\rm old}-h)\) on each change. On the other hand \(g(n,(2n)^3)\le8g(n^4)\) by three applications of the unrestricted lower half of (4). Consequently
\[
       0\le K_n\le16g(n^4)-g((2n)^4)\le15h .                       \tag{9}
\]
In this use of (4) each of the four rotations has the old unexpanded side available. Its short-axis test is one of the four costs before or during the three transverse changes in (8).

### 3. Rational checks for (1)

Use \(r=16/9,\ d=16,\ u=.02165,\ W=.02170,\ A=3.830\). The bounds
\[
 3.830<\ell(W)<3.831,\quad W^{16/9}<.001104,\quad
 \frac W{1+W}>.021239,\quad \log(1+W)<.021468
\]
follow respectively by expanding \(5\log 2+\log(625/434)\), raising to the ninth power, cross multiplication, and the first three alternating terms. For the first check, use \(2\sum_{j=0}^5 z^{2j+1}/(2j+1)\) for \(z=1/3,191/1059\), each with remainder between 0 and \(2z^{13}/(13(1-z^2))\). By (6),
\[
            3b_r(W)\le
       \frac{3(.021468+3.831\cdot .001104)}{.021239-.001104}<3.829.
\]
Since \(\log(W/u)>1/434\), (7) holds for \(L_0\ge200000\). If \(n\ge1024L_0\) and n is divisible by 16, (8) minus the intermediate loss \(3b_r(W)d/n\) is greater than 6 at every step in (9). Thus \(h\le(1+6r)e^{-6r}<12/30000\), which suffices. Taking \(n=2048L_0\) proves the first line of (1).

For the second, first move m to \(m'\), the next multiple of 8 including m itself. Write \(w_*=\phi_2^{-1}(K_m)\). Then \(w_*\le .03309\), since at \(z=.03309\)
\[
          2(z-z^2/2+z^3/3-z^4/4)-z^2>.064 .
\]
For \(r=2,\ W=.04\), (6) gives \(3b_2(W)<6\). In up to seven steps increasing m by one at a time, use the three transverse changes with \(v=1+1/m\) at the current m, then short contraction. The total possible logarithmic loss is at most \(42/200000<\log(.0331/.03309)\). This also excludes a first hit of .04. Hence \(\phi_2^{-1}(K_{m'})\le .0331\).

Put \(L_0=2m'\). At the old time \(m'\) the first line of (3) with exponent \(9/8\) at fixed collision gives
\[
                 F_{9/16}(L_0)\le\phi_{16/9}(.0331^{9/8}).
\]
Indeed the normalization cancels since \((9/8)(16/9)=2\). Now \(.654^8>.0331\) and \(.654\cdot .0331<u\). Apply (9) at \(n=4096m\ge1024L_0\) to finish. In particular no divisibility of the original input m is needed for the second line.

### 4. What the two matrices must bound

For fixed \(1/2\le\tau\le1\) with \(\tau L\) integral and \(L=2m\), the argument of SEED71qvzl §6 gives
\[
 F_\tau(L)=\tau^{-1}\log\left(1+\sum_{i\ge2}e^{-2\tau e_i}\right)
                    -\log\left(1+\sum_{i\ge2} e^{-2e_i}\right)
                    +O(\beta^{-180N}).                              \tag{10}
\]
In fact the two powers on the ordered eigenvalues now lie in \([m/b,2m/b]\). The common scale cancels. For the fixed-ridge random construction, the same input guard there gives \(O(\beta^{-140N})\) with clipped enclosed eigenvalues, on the same success event and with the same arithmetic qualifications. At \(\tau=9/16\), (2) gives a strict margin since
\[
 r\log\frac{1+.02165}{1+.0209}
 \ \ge\ \frac{16}{9}\frac{.00075}{1+.02165}
 \ >\ .001104\ >\ \log(1+.02165^{16/9}).
\]
The new sufficient test ignores the favorable second term of (10).

To see what the exponent buys, take a single spectrum with one vacuum and R equal excited ratios \(R^{-15/8}\) at time L. Then \(\sum e^{-9 e_i/8}=R^{-7/128}\), whereas \(\sum e^{-e_i}=R^{1/16}\). This illustrates only the difference between the two input requirements. It makes no assertion of a compatible Wilson family on other spatial boxes. The gain in (2) is distinct from a uniform bound on the original critical sum at the starting box.

### 5. Scope in aspect and physical scale

For each fixed rational \(1/2<\tau<1\), choose d to be its denominator. Choose W small enough for (3), then for \(3b_r(W)<\ell(W)\), possible since \(b_r(w)\to1\). Take \(u<W\) and fix \(3b_r(W)<A<\ell(u)\). Equation (7) now holds eventually. Taking \(n=2^jL_0\) for a sufficiently large fixed j makes (9) as small as desired, since the right hand side of (8) grows with \(2^j\). The method has no uniform threshold as \(\tau\uparrow1\).

On a physical return one must first fix the aspect, the starting physical upper length, the thresholds and the enlargement. Apply the comparisons at a common coupling and integer lengths on the same return. In particular (1) at fixed multiples preserves an upper bound on length in physical units up to a fixed multiplier. A gate supplied only at a drifting physical length, or a result from a different Wilson family, does not furnish this premise. Further source and limit hypotheses are required in the continuum argument.

## Not done

**GAP.** There is no uniform bound here on (2) or (10) at a fixed physical scale on the issued family. The number of retained states can still be enormous. The entropy proof does not evaluate their weighted count. Neither a numerical contraction nor a continuum mass gap is claimed.
