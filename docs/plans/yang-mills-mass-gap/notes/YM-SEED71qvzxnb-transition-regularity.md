# YM-SEED71qvzxnb. Regularity of relative gauges on overlapping Wilson patches

## Result

Work on a lifted rectangular overlap of side lengths comparable to D in four dimensions. D is an integer comparable to \(t^\alpha\), where \(1/2<\alpha<1\) is fixed. Put \(\lambda=t^{-1/2}\) and \(L=\log t\). The notation \(O_L\) allows a fixed power of L. Constants may depend on fixed overlap fractions. Take two gauges of the **same** array of unit quaternion links. In their respective frames the arrays are
\[
        e^{v_{x,i}}A_i+O_L(\lambda/D),\qquad
        e^{w_{x,i}}C_i+O_L(\lambda/D),                              \tag{1}
\]
with the errors measured in chord, \(|A_i-1|+|C_i-1|\le c_1/D\), and \(\|v\|_\infty+\|w\|_\infty\lesssim_L\lambda\). Assume
\[
   v=d_1^* B,\qquad w=d_1^* B',\qquad
   \|B\|_\infty+\|B'\|_\infty\lesssim_L\lambda                      \tag{2}
\]
on the interior. Here \(B,B'\) are imaginary quaternion face arrays. Only the displayed local equations are needed. Set
\[
  \chi=\max_{i,j}\max\{|A_i A_j-A_j A_i|,\ |C_i C_j-C_j C_i|\}.
\]
In particular \(D^2\chi=O(1)\).

For each frame take a common interior site as origin on the lift and use the **same** coordinate order. Peel the angles by the site changes
\[
        Q_x=\prod_{i=1}^4 A_i^{x_i},\qquad
        Q'_x=\prod_{i=1}^4 C_i^{x_i}
\]
in that order. A site change Q acts by multiplication on the left by \(Q_x\) and on the right by \(Q_{x+i}^{-1}\). Let k be the relative gauge after these changes, taking the second array to the first. On the overlap shrunk by a fixed fraction at each end, with the origin still in its interior, we propose
\[
  \boxed{\begin{aligned}
   \|d_0k\|_\infty &\lesssim_L \lambda/D+D\chi,\\
   \|d_0k\|_\infty &\lesssim_L \lambda/D
                       &&\text{if } D^2\chi\le C t^{-\delta}
                                      \text{ for fixed }\delta>0 .
  \end{aligned}}                                                   \tag{3}
\]
The second bound also gives oscillation \(O_L(\lambda)\) on the smaller rectangle. It uses the common origin and order. Different original peeling choices must be converted by their deterministic site changes. No assertion about an arbitrary relative angle background in unrelated frames is made.

## Labels and evidence

**Conjectured**, pending independent review. Sections 1–4 are deterministic. Section 5 gives the conditional Wilson application using the sharp chart of SEED71qvzxma, the linear concentration of SEED71qvzxmft (9), and the angular estimate of SEED71qvzxml (3). The last step to larger stationary periods needs the comparison pressure and coverage stated there.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 00a20432c "$N" | grep -E '/YM-(R(373|374|379|380)-|SEED71qvzx(mft|ma|ml)-)'
~~~

### 1. A local Hodge estimate

Use \(\partial_i f(x)=f(x)-f(x+i)\), \(\partial_i^* f(x)=f(x)-f(x-i)\), with i denoting a positive unit shift. Write \((d_0 f)_i=\partial_i f\), \((d_1 Y)_{ij}=\partial_i Y_j-\partial_j Y_i\). The adjoint is \((d_1^* T)_j=\sum_i\partial_i^* T_{ij}\) with antisymmetric T. These operations apply componentwise to real quaternions. Write \(\Delta=\sum_i\partial_i^*\partial_i\) for the positive scalar Laplacian.

On a box of sides comparable with D let a link field Y satisfy
\[
          d_1 Y=0,\qquad Y=d_1^*T+E .
\]
On a concentric smaller box with a fixed fractional buffer, one has
\[
        \|Y\|_{\rm inner,\infty}
             \le C\log(2D)
               \left(D^{-1}\|T\|_\infty+\|E\|_\infty\right).        \tag{4}
\]
The same proof allows smaller boxes obtained by moving each boundary inward by a fixed fraction, with all side lengths still comparable to D. No condition on boundary values of Y is needed.

Indeed embed the box in a comparison torus of side \(C D\), choosing an integer side sufficiently large to leave a buffer. Take a scalar cutoff \(\varphi\) equal to one on the smaller box, supported well inside the given box and with first and second differences \(O(D^{-1}),O(D^{-2})\). All surrounding shifts in the computation stay inside the original box, using zero extension outside when necessary. Put \(Z=\varphi Y\), taking the multiplier at the base of each link. The product rule gives
\[
 Z=d_1^*(\varphi T)+R,\qquad
         \|R\|_\infty\le C(\|T\|_\infty/D+\|E\|_\infty).
\]
The projection to constants plus gradients kills the first term, and has maximum-norm cost \(C\log(2D)\). This follows from the inverse Laplacian with two differences. The complement applied to Z is \(d_1^*\Delta^{-1} d_1 Z\), omitting the constant in the inverse. These identities follow from \(d_0 d_0^*+d_1^* d_1=\Delta\) on links and \(d_1d_0=0\).

For this complement use
\[
 (d_1 Z)_{ij}(x)=(\partial_i\varphi)(x)Y_j(x+i)
                     -(\partial_j\varphi)(x)Y_i(x+j).
\]
Substitute the expression for Y on the support of the differences. A term \((\partial_i\varphi)(x)\partial_l^* T_{lj}(x+i)\) is a backward difference of \((\partial_i\varphi)(x)T_{lj}(x+i)\) plus an error bounded by \(C\|T\|_\infty/D^2\). The E terms cost \(C\|E\|_\infty/D\). Thus the total is a bounded number of differences of arrays of size \(C\|T\|_\infty/D\), plus a remainder of size \(C(\|T\|_\infty/D^2+\|E\|_\infty/D)\). Apply \(d_1^*\Delta^{-1}\). The counting kernels of \(\Delta^{-1}\) with one and two differences have first norms at most \(C D\) and \(C\log(2D)\) respectively. For example, on smooth dyadic frequency shells of radius q down to \(c/D\), the bounds are \(Cq^{-1}\) and C by the summation-by-parts proof of R379 (8), with the finitely many bottom frequencies estimated directly. This proves (4).

### 2. The relative-gauge equation

Define
\[
 \Omega_i(x)=Q_x A_i Q_{x+i}^{-1},\qquad
 \Omega'_i(x)=Q'_x C_i (Q'_{x+i})^{-1},\qquad
 u_{x,i}=\operatorname{Ad}(Q_x)v_{x,i},\quad
 u'_{x,i}=\operatorname{Ad}(Q'_x)w_{x,i}.
\]
Then \(|\Omega_i-1|+|\Omega'_i-1|\le C D\chi\) by exchanging one factor through \(O(D)\) others, using the same commutator bound for inverses. Both Q arrays have first differences \(O(1/D)\). By (1) the exact k satisfies
\[
              e^u\Omega_i k_{x+i}
                      = k_x e^{u'}\Omega'_i+O_L(\lambda/D).         \tag{5}
\]
In this section use nested boxes of side comparable to D inside the original overlap, and let X be the supremum of \(|d_0 k|\) in the current larger box. Always \(X\lesssim_L\lambda+D\chi\).

The difference \(u-\operatorname{Ad}(k_x)u'\) is \(O_L(X+D\chi+\lambda/D)\) by (5) and the local Lipschitz logarithm. In subtracting the two exponentials the Taylor remainder beyond the linear difference is bounded by
\[
           C(|u|+|u'|)\,|u-\operatorname{Ad}(k_x)u'|.
\]
This control of the **difference** is needed when \(D\lambda\) is large. Expand \(e^u\Omega_i k_x-k_x e^{u'}\Omega'_i\), which equals \(e^u\Omega_i(d_0 k)_i+O_L(\lambda/D)\). The mixed products cost \(O_L(\lambda D\chi)\), and removing the left factor on \(d_0 k\) costs \(O_L((\lambda+D\chi)X)\). Since \(D\chi=O(1/D)=O(\lambda)\),
\[
       (d_0 k)_i=u k_x-k_x u'+\Omega_i k_x-k_x\Omega'_i
                                  +O_L(\lambda/D+\lambda X).
\]
In the first two terms use (2) and move all site multipliers into \(d_1^*\). The error costs \(O_L(\lambda/D+\lambda X)\) by the product rule. Explicitly take the face array
\[
       T_{ij}(x)=(\operatorname{Ad}(Q_x)B_{ij}(x))\,k_x
                      -k_x(\operatorname{Ad}(Q'_x)B'_{ij}(x)).
\]
Thus on the interior,
\[
     d_0 k=d_1^*T+\Omega k-k\Omega'+E_0,\qquad
     \|T\|_\infty\lesssim_L\lambda,\qquad
     \|E_0\|_\infty\lesssim_L\lambda/D+\lambda X,                   \tag{6}
\]
where both k factors in the angular term are at the tail.

Using the trivial bound \(C D\chi\) on that term, (4) gives
\[
        X_{\rm inner}\lesssim_L\lambda/D+D\chi+\lambda X .
\]
Apply this twice through two fixed buffers, starting at \(X\lesssim_L\lambda+D\chi\). Since \(\lambda^2 D\le C\), this proves the first line of (3).

### 3. A smooth test for a bounded number of frequencies

We use the following elementary observation. Let G be an array on the integer points of a rectangle with sides comparable to D, given by a sum of at most K complex exponentials in \(x/D\) with real frequencies of lengths at most K. The coefficients may be arbitrary. For fixed K,
\[
 \|G\|_\infty
 \le C_K \sup_\psi\left|D^{-4}\sum_x G(x)\psi(x)\right| ,           \tag{7}
\]
where one can take tests supported a distance \(c_KD\) inside the rectangle with maximum norm at most one and first and second differences bounded by \(C_K/D\) and \(C_K/D^2\). It suffices to use one real component at a time. The same statement holds for real parts by including the opposite frequencies.

To see uniformity even when frequencies approach each other, extend the sum to the continuous scaled rectangle. Along each coordinate it solves the constant-coefficient equation with monic polynomial \(\prod_{\ell=1}^K(z-\mathrm i\omega_{\ell})\) in the derivative, padding the coordinate frequency list by zeros if necessary. In the state of the first K derivatives starting at order zero the companion matrices form a compact family. On every fixed interval of positive length the \(L^2\) norm of the solution controls its initial state uniformly. Indeed a sequence with unit initial states and integral norm tending to zero would converge along a subsequence to a solution vanishing on that interval, hence to zero initial state. Bounded matrix exponentials on bounded intervals now bound the first derivative by a constant times the supremum of the function. This also holds for \(K=1\) directly. Apply the argument to each coordinate line. A real component attaining its absolute maximum therefore has the same sign and at least half this magnitude on a ball of fixed small radius wholly inside the scaled rectangle, moving a fixed small distance inward if necessary. A smooth nonnegative bump there has counting mass at least \(c_K D^4\) for large D, proving (7). The bounds depend on the aspect limits and K, with no separation condition on the frequencies.

### 4. Removing the angular error on a common ordered patch

In a current larger box containing the origin freeze \(K_0=k_0\) and write
\[
            F_i(x)=\Omega_i(x)-K_0\Omega'_i(x)K_0^{-1}.
\]
In (6) the difference of the angular term from \(F_i(x)K_0\) has size at most \(C D^2\chi X\). Indeed the two identity terms cancel, and \(|k_x-K_0|\le C D X\) by a coordinate path in the box. Thus
\[
         d_0 k=d_1^*T+F K_0+E,\qquad
         \|E\|_\infty\lesssim_L\lambda/D+(\lambda+D^2\chi) X.       \tag{8}
\]
The K in the frequency bound (7) for **every component of \(d_1 F\)** is an absolute constant for fixed \(c_1\). Each power \(A_i^{x_i}\) is a linear combination of exponentials of the two frequencies \(\pm D|\log A_i|\) in the scaled coordinate. The zero angle is allowed. Products have boundedly many factors, translations change only the coefficients, and the same holds for the other angle list. Freezing the relative gauge is important for this step.

Apply \(d_1\) to (8) and test against the compactly supported rows of (7). Exactness kills \(d_1d_0 k\). After moving two differences to the test for T and one for E, (7) gives
\[
       \|d_1 F\|_\infty
                    \le C(\|T\|_\infty/D^2+\|E\|_\infty/D).
\]
Take the bound on all internal faces of a slightly smaller box containing the origin, so the equations are used only in their interior range. Each orientation has anchor lengths comparable to D. The frequency argument estimates the whole box by interior tests.

Now \(F_i(x)=0\) whenever \(x_{i+1}=\cdots=x_4=0\). In fact each ordered angular residual equals one on these edges. Thus the additive line integral of F vanishes along the coordinate-ordered path from zero to any vertex, also with negative runs. Compare that path to x followed by the positive i edge with the ordered path to \(x+i\). Moving the last step past the later runs uses at most \(C D\) squares inside the box, then same-axis concatenation or cancellation. Each exchange costs at most \(\|d_1F\|_\infty\) by the additive plaquette identity. This proves
\[
       \|F\|_\infty\le C D\|d_1 F\|_\infty
                       \le C(\|T\|_\infty/D+\|E\|_\infty).
\]
This argument uses the curl of a **difference of two quaternion arrays**. No product of approximate flatness errors is discarded.

Apply (4) to (8) on the smaller box and use the last bound. For a fixed inward buffer this gives
\[
              X_{\rm inner}\lesssim_L
                           \lambda/D+(\lambda+D^2\chi)X .            \tag{9}
\]
If \(D^2\chi\le C t^{-\delta}\), iterate a fixed number n of times, choosing \(n\min(1/2,\delta)>\alpha\). Allocate that many nested rectangular buffers between the prescribed outer and inner boxes. They can all contain the origin. Constants depend on n and the fractions, with no t dependence except the indicated logarithms. The initial bound \(O_L(\lambda+D\chi)=O_L(\lambda)\) gives the second assertion of (3).

In particular throughout the final box the two peeled angular arrays themselves obey \(\|\Omega-K_0\Omega' K_0^{-1}\|_\infty\lesssim_L\lambda/D\), by one extra application of (8) and the axial estimate, allocating one more fixed buffer. This controls the ordered angular residuals without identifying the unpeeled constants \(A_i,C_i\).

There is also a comparison independent of the chosen peeling order. Let \(P_{ij}(A)=A_i A_j A_i^{-1}A_j^{-1}\), and similarly for C. On each face of the final box,
\[
  \left|Q_x P_{ij}(A) Q_x^{-1}
       - k_x Q'_x P_{ij}(C)(Q'_x)^{-1} k_x^{-1}\right|
                     \lesssim_L \lambda/D^2 .                       \tag{10}
\]
First use \(K_0\) in place of \(k_x\). Take the difference of plaquette products for \(\Omega\) and \(K_0\Omega'K_0^{-1}\), extending the inverse by the smooth quaternion inverse near one. The linear difference at identity is the signed sum of F around the face, bounded by \(\|d_1 F\|_\infty\lesssim_L\lambda/D^2\) as above. The remaining difference costs \(C D\chi\|F\|_\infty\lesssim_L\lambda/D^2\). Replacing \(K_0\) by \(k_x\) costs \(O_L(\lambda\chi)\), using the oscillation estimate against a plaquette at distance at most \(\chi\) from one. This proves (10). Undoing the site changes compares the two constant plaquette arrays in the original gauges at x.

### 5. A conditional Wilson input, including reflections

On the comparison torus with all periods \(2D\), use the sharp chart of SEED71qvzxma with b taken to be D. Fix \(\alpha-1/2<\gamma<\alpha/2,\ r=t^{-\gamma}\). At each allowed angle in the unselected transverse law the mean-zero co-closed v has the exact representation
\[
            B=d_1\Delta^{-1}v,\qquad d_1^* B=v
\]
on the torus. By SEED71qvzxmft (9), each real entry of B has a centered sub-Gaussian bound with variance parameter at most
\[
        C\lambda^2(2D)^{-4}\sum_{p\ne0}\rho_p^{-4}
                        \le C\lambda^2\log(2D).
\]
Here \(\rho_p^2\) is the symbol of \(\Delta\). Indeed the row of \(d_1\Delta^{-1}\) contributes at most one inverse power of \(\rho_p\), and the covariance test contributes one more in the norm. Thus \(\|B\|_\infty+\|v\|_\infty\le C_P\lambda L\) outside any prescribed polynomial failure power by a union bound. This also follows deterministically from smooth band maxima \(O_L(\lambda q)\) of v down to \(q\asymp1/D\), using the shell estimate \(C/q\) for \(d_1\Delta^{-1}\) on each band and absence of constant modes.

SEED71qvzxml (3) gives, in the chart after integrating its angle weight,
\[
                 D^2\chi\lesssim_L D\lambda r\ll_{\rm pow}1 .
\]
This is a marginal statement. The angular bound need not hold at every fixed angle. Together with original-law coverage with the needed failure exponent, the estimates hold on a covering sign chart except for the total exceptional mass, using injectivity and summing the unnormalized errors over the sixteen signs.

Restrict this witness to a lifted closed D-cube of the comparison torus. The internal sites are distinct modulo \(2D\), including the two ends of each interval. The wrapping signs restrict to a site change because their plaquettes equal one and the cube is contractible. The witness can therefore be used for the ordinary unsigned field. Rigid translations and permutations preserve the equations with the direction labels changed. For a coordinate reversal use the cochain pullback of v and B, including the shifted base of each reversed cell and its orientation. The pullback commutes with \(d_1^*\) on the interior since it is an orthogonal permutation with signs commuting with the cellular boundary. A reversed i link in the original frame becomes
\[
             (e^{v_e} A_i)^{-1}
                  =e^{-\operatorname{Ad}(A_i^{-1})v_e} A_i^{-1}
                  = e^{-v_e} A_i^{-1}+O_L(\lambda/D).
\]
The new constant is \(A_i^{-1}\), the log used in (2) is exactly \(-v_e\), and the error goes in (1). The reflected ordering of the old peeling is unnecessary. Choose the new ordered peel on the overlap **after** taking the reflected witness. This convention keeps (2) exact.

For a local existence event one may require (1) with the indicated deterministic tolerances, angles and commutator cap, and (2) on interior links with the fixed maximum bounds. Require existence of gauges at the vertices and of the bounded arrays of site, link and face data on the cube only. For fixed non-strict thresholds this is a projection of a compact set and is Borel. Missing exterior face data are unnecessary at interior links. One may also require validity in each of the finitely many oriented versions, with the additional tolerance from the last display. Alternatively, take the union of all pullbacks of the **exact** chart witnesses on that cube. Each member gives the stated local bounds in any orientation by applying the pullback to the original exact witness. This latter choice makes the event invariant under axis reversals and permutations.

To use this on stationary larger tori of polynomial periods \(\ge4D\), one sufficient input is the pressure comparison SEED71qvzxmft (11) for periods \(\ge 2D\), and comparison-box coverage with appropriately high polynomial success. Indeed that note's §4 applies to a failure indicator of the closed D-cube, using the reflected choices above. An upper bound \(\varepsilon\) on each reflected failure probability on \((2D)^4\) gives at most \(e^{C L}\varepsilon^{1/16}\) on the larger torus. The power must be chosen before the union bound over the desired polynomial list. Hence all eligible overlaps of the successful cubes obey (3) simultaneously. This step uses actual stationary probabilities and no conditions on arbitrary fixed exterior values.

## Checks and scope

The inverse in §1 acts on a cutoff of the **gradient** of the relative gauge, avoiding any assumption on exterior boundary values. In §4 the finite-frequency comparison uses only the two ordered background fields. The raw relative gauge is frozen at the common origin in this comparison.

**GAP.** The deterministic bounds do not provide chart coverage, a pressure comparison, or a common gauge over a growing collection of patches. They compare witnesses on overlaps large enough to contain a fixed fraction of D in every direction. Any use of a fixed, previously chosen patch peel must account for the site change to the common overlap order and origin. The sharper bound is local and does not on its own establish a thermal estimate at a larger width. No measurement or formal replay was used.
