# YM-SEED71qvze. A positive cubature of surface exponential size for the thermal test

## Result

Consider the fundamental periodic SU(2) Wilson measure in four dimensions with isotropic coupling \(\beta\ge0\), product probability Haar and face price \(c_f=1-\operatorname{ReTr}(U_f)/2\). For integer \(m\ge3\) put
\[
 Z_h=\int \exp(-\beta\textstyle\sum_f c_f),\quad
       \text{on sides }(h,2m,2m,2m),\qquad K_m=2\log Z_m-\log Z_{2m}.
\]
The constant shift in price cancels from this combination. Let \(\epsilon=2^{-r}\) with \(r\ge1\) integral, \(B=1+\beta\). For rational \(\beta\) of input bit length b there is a deterministic paper algorithm to enclose \(K_m\) to absolute error at most \(\epsilon\) using at most
\[
                 \boxed{\quad e^{C m^3}
                     ( B(1+b)/\epsilon )^C\quad}                   \tag{1}
\]
bit operations, with an absolute constant C. The transfer calculation uses **one** entrywise positive matrix A of order at most \(e^{C m^3}(B/\epsilon)^C\). Its trace powers at m and \(2m\) approximate the two complete partition functions to relative error. No truncation of an unknown physical spectrum is assumed.

The distinction from SEED71qvzd (1) is that (1) here includes the calculation of the positive sums for this **thermal** quantity. The output is the full finite scalar \(K_m\), a direct target of R138b and SEED71qvy. The theorem has no useful small constant in its exponential and gives no upper value on the issued family. A bound on computation does not prove that a thermal comparison passes.

## Labels

**Conjectured** pending independent review. **Source-claims** for the simultaneous Wilson face comparison of R552ch and SEED41e. The PI emphasized the cost of prefix enumeration and the separate complex Taylor parameter per slice in the cubature error. Three author-side readers checked the slice geometry, mixed error and bit estimates. No implementation, measurement or formal replay.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R428c-wilson-jumps R552ch-wilson-seam SEED41e-odds R138b-diagonal SEED71qvy-native-scale SEED71qvzc-wall-information SEED71qvzd-positive-queries
do
    git show 9bbe4b935:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The actual slice and its four free coordinates

Write \(N=(2m)^3\) for the spatial volume. On every spatial slice use the same tree of ordered coordinate paths from zero inside the nonwrapping cube. Gauge the tree edges to identity with the root rotation fixed at identity. Use the resulting spatial chords and **all** outgoing positive time links as the variables of that slice. Conditional on the original tree variables across time, all the remaining transformed links are independent Haar under the base measure. This follows from fixed left and right multiplications, even on the time seam. The face prices are unchanged. Thus the partition integral is exactly a product Haar integral with
\[
                  n=3N-(N-1)+N=3N+1
\]
coordinates per slice. Its action is a sum of prices within one slice or between neighbors in time.

In each slice choose \(n-4\) distinct pivot plaquettes. Their prices depend only on the slice and they give a triangular Haar change of variables together with four initial free links.

1. For the open spatial cube use SEED71qvzc §2. A nontree link in axis i has a later coordinate that is positive. Take the last such axis j, step back one unit in j and use that square. Both j edges are tree edges, and the parallel i edge has smaller base coordinate sum. Solve in increasing sum.
2. For each spatial axis i the wrapping i links form a transverse square array. Leave the corner link at the two zero transverse coordinates free. Solve outward by any nonwrapping transverse tree. The pivot face for a successor uses one predecessor wrapping link and two already known nonwrapping transverse edges. These faces wrap in exactly one axis and are distinct across axes.
3. Use the time link at the root as the last free coordinate. For each spatial tree edge from x to y, its temporal square has trace equal to the trace of \(T_x T_y^{-1}\) in normalized units, with \(T_z\) the outgoing time link. The same spatial tree is fixed on the next slice, also on the closing step. Solve in increasing tree distance from the temporal root.

List the four free coordinates first and order the others as above. Every pivot word uses its newly solved link exactly once and otherwise only preceding or identity links. Under product Haar the pivot quaternion and all its predecessors are independent in these new coordinates, by Haar invariance and inversion. This holds for every prefix. In particular the four free coordinates account for all remaining unconstrained directions of this **triangular list**. No assertion about the dimension of the flat moduli space is involved.

### 2. Retaining and finding a small positive region

For any k distinct faces on either torus use
\[
            E_\beta\exp\big((\beta/2)\sum_{i=1}^k c_{f_i}\big)
                                  \le 2^{3k/2}.                   \tag{2}
\]
Here and below expectations refer to the full Wilson law. The proof of SEED41e (3) applies unchanged. R552ch (1) permits arbitrary rectangular periodic lengths at least three, using the multiplier comparison of R428c K3a §1 for the selected faces with halved coupling. Undoing normalization costs at most \(2^{3/2}\) per face. Neither tilt nor geometry in (2) requires time to be even.

Set
\[
       v=r+\lceil\log_2(128m)\rceil,\quad
       T=8n+4v,\qquad a=\lceil10^4\sqrt B\rceil .
\]
Use the eight signed largest-coordinate charts of SEED71qvzc §3 with a equal subdivisions per scalar axis. In each chart use \(x=x_0+z/a\), \(z\in[-1,1]^3\), and the unit quaternion obtained by normalizing \((\pm1,x)\) after the chosen permutation. Use fixed boundary conventions. A one-link cell has diameter at most \(4/a\) and Haar mass at least \(1/(40a^3)\). Its density relative to normalized cube volume is
\[
              J(z)=\frac{8}{2\pi^2 a^3}
                                 (1+\textstyle\sum_i x_i^2)^{-2}.
\]

In a slice denote the sum of its pivot prices by P. By (2) and \(c_f\le2\),
\[
             \Pr_\beta(BP>T)
                   \le 2^{3n/2}\exp(-(T-2n)/2)\le 2^{-v}.
\]
We retain every product cell meeting \(BP\le T\), allowing some extras. The omitted mass in either full integral is at most \(h2^{-v} Z_h\le\epsilon Z_h/64\), by a union bound. There is no independence assumption between slices.

Here are the search rule and its cost. Enumerate the first four one-link cells, then extend one link at a time. At each prefix compute the sum of B times the **completed** pivot prices at the cell midpoints, to additive error at most one. Retain if the computed value is at most \(2T+n+1\). A pivot price at another point in the cell obeys
\[
                     B c'_f\le 2 B c_f+1,
\]
since the face chord changes by at most \(16/a\). Thus the rule can discard no prefix of a required cell. Everywhere in a retained prefix, B times the completed pivot sum is at most \(4T+3n+4\). Use the same deterministic midpoint calculation in every slice.

For \(4\le k\le n\) the Haar volume in the first k coordinates obeying that enlarged bound is at most
\[
      e^{4T+3n+4}
         \left(\int_{S^3} e^{-B(1-u_0)}\,du\right)^{k-4}
                   \le e^{4T+3n+4}(C B^{-3/2})^{k-4}.
\]
This uses the prefix change in §1 and the density proportional to \(\sqrt{1-u_0^2}\). Divide by the lower volume \((40a^3)^{-k}\) of a product cell. At most \(e^{C(n+v)}B^6\) prefixes survive at each stage. Scanning \(8a^3\) candidates per live prefix adds only a fixed power of B. The four free cells at the beginning cost \(O(B^6)\) candidates in total. Thus the entire list, including the search, fits (1). Midpoint tests require only bounded products of real algebraic coordinates. Rational bisection to absolute precision \(c/(n B)\) per face suffices. Rounding slack above avoids exact comparisons of sums of radicals.

### 3. Total-degree positive integration on one slice cell

Take
\[
                         d=64n+2v+4.
\]
Apply a positive probability rule Q exact for total degree at most d on the normalized \(3n\)-dimensional cube in each retained slice cell. Use the same rule everywhere. All Jacobians J stay in the integrand. The rule can be built with rational nodes and weights, at most \(\binom{3n+d}{d}\) nodes and \(e^{C(n+d)}\) bit operations. We give an elementary construction to include setup cost.

For one scalar axis let \(\phi_i\) be the Legendre polynomial of degree i normalized for probability Lebesgue on \([-1,1]\), \(0\le i\le d\), with \(\phi_0=1\). Both values and first derivatives have absolute bound \(H=2^{10(d+1)}\) there. For example Rodrigues' formula gives the ordinary polynomial as
\(2^{-i}\sum_{j=0}^i\binom ij^2 (x-1)^{i-j}(x+1)^j\).
Use the absolute bounds on these factors and their differentiated products and multiply by \(\sqrt{2i+1}\). For clarity, orthogonality follows by i integrations by parts in the Rodrigues derivative of \((x^2-1)^i/(2^i i!)\). Pairing against the degree-i polynomial itself gives squared norm \(1/(2i+1)\) under probability Lebesgue, using its leading coefficient \(2^{-i}\binom{2i}i\) and the integral of \((1-x^2)^i\).

Choose \(M=2^{60(d+1)}\) equally spaced rational midpoints \(x_j\) and let
\[
        G=M^{-1}\sum_j \phi(x_j)\phi(x_j)^{\mathsf T},
                \qquad
        w_j=M^{-1}\phi(x_j)^{\mathsf T}G^{-1}e_0 .
\]
The entrywise quadrature error from the identity matrix is at most \(2H^2/M\) by the derivative bound. Hence
\(\|G-I\|\le 2(d+1)H^2/M<1/2\), and
\[
       |M w_j-1|\le
            \sqrt{d+1}H\,4(d+1)H^2/M<1/2 .
\]
Thus all weights are positive. The weighted moments equal \(e_0\) in this orthonormal basis. The same formula in the monomial basis, replacing \(e_0\) by the vector of exact uniform moments, gives identical weights by invertible change of basis. In particular all computations can be rational. With a common power of \(2M\) clearing node monomials and with factorials clearing the moments, determinant bounds give polynomial bit length in d for the one-axis calculations, including a common denominator of the weights.

Append one axis at a time. After forming the product with this one-axis rule, retain only the moments of total degree at most d in the current variables. As long as the moment columns are dependent, take an integer dependence after clearing denominators. It has both signs by the constant row. Subtract the largest nonnegative multiple of it from the weights that preserves nonnegativity. At least one weight vanishes. Removing these entries leaves all the prescribed moments fixed. The next product still matches total degree d by factorization of monomials. At every stage the input size is at most \(M\binom{3n+d}{d}\), and at completion the stated support bound holds.

To see the bit bound, each monomial entry uses denominator dividing \((2M)^d\). An integer dependence can be taken on at most one more column than the current rank, using minors of the cleared matrix. Their bit lengths are polynomial in d and the matrix dimensions by the determinant bound. Exact elimination by rational pivots with reduction has the same polynomial size bound from the ratios of minors. Maintain one common denominator of all current weights. A deletion need multiply it only by the absolute pivot coefficient of the dependence that attained the minimum ratio. Appending an axis multiplies it by the one-axis common denominator. Bit lengths therefore grow additively by polynomial amounts per operation of this type. There are at most \(3n M\binom{3n+d}{d}\) deletions. All numerators are bounded by the common denominator since the weights remain probabilities. With \(\binom{3n+d}{d}\le2^{3n+d}\) this proves the claimed bit bound.

### 4. The cubature error at the true normalization

For a tuple of retained cells set
\[
       F(z)= \exp(-\beta\textstyle\sum_f c_f)
                                \prod_{\text{all slice links}} J(z_e).
\]
The notation for slice links here means the variables left after tree fixing. Write I for normalized Lebesgue integration on a slice cube. Expand
\[
    \prod_{t=1}^h Q_t-\prod_{t=1}^h I_t
       =\sum_{\varnothing\ne D\subseteq\{1,\ldots,h\}}
          \prod_{t\in D}(Q_t-I_t)\prod_{t\notin D} I_t .             \tag{3}
\]
For one subset put \(k=|D|\). Let \(\mathcal A_D\) be the fixed set of original faces meeting a variable of any of its slices. Its size is at most \(6nk\). Hold all other slices at arbitrary real points of their cells. In the selected slices choose arbitrary real cube points \(z_t\), and separately real reference points \(y_t\) in the same cells. On other slices set \(y_t=z_t\).

Substitute \(z_t\mapsto\lambda_t z_t\) for \(t\in D\), with **one independent scalar** per selected slice. On \(|\lambda_t|\le2\) the function is holomorphic and bounded in modulus by
\[
       e^{20nk}\,F(y)
            \exp\!\left(\frac\beta2\sum_{f\in\mathcal A_D}c_f(y)\right).
                                                                    \tag{4}
\]
Here is the local verification.

* Moving to the real parts of the complex parameters changes a real unit link from its reference by at most \(3\sqrt3/a\) by normalization in the chart. Thus the face chord changes by at most \(24/a\). The new price is at least \(c_f(y)/2-288/a^2\), since the square of the old chord is bounded by twice the new square plus twice the squared change.
* Move from the real parts along the line \(\operatorname{Re}\lambda_t+w\operatorname{Im}\lambda_t\) for all selected t. For \(|w|\le a/16\) the chart vectors have imaginary components of modulus at most \(1/8\) before normalization. The normalization denominator before taking the square root has real part at least \(1-3/64\). The normalized vectors have complex Euclidean norm at most three. Continue the inverse by quaternion conjugation without complex conjugation and continue the normalized trace by the scalar component. The modulus of a trace is at most \(6^4\) by the coordinate absolute sums. At \(w=i\) the linear term is imaginary. Cauchy's estimate bounds the real change by \(6^4(16/a)^2/(1-16/a)\le400000/a^2\). The product of this bound plus \(288/a^2\) with \(\beta\) is below one. In particular \(\beta\operatorname{Re} c_f\ge\beta c_f(y)/2-1\) on touched faces.
* The ratio of each changed complex Jacobian in modulus to the reference Jacobian is at most 80 from the chart bounds. The other Jacobians remain unchanged. This proves (4), with room in the exponent. The same denominator bounds prove analyticity on a neighborhood of the closed polydisk.

Now take the multivariate Taylor series in the k scalars at zero. The coefficient with indices \(j_t\) is a polynomial homogeneous of total degree \(j_t\) in the real coordinates \(z_t\) of each selected slice. Its absolute value is bounded by (4) times \(2^{-\sum j_t}\). At all \(\lambda_t=1\) the series is absolutely uniformly summable. Terms with **any** \(j_t\le d\) vanish under the product of differences in (3). The signed norm of each difference is at most two. The output after integrating these k slices thus has absolute value at most
\[
              2^{(1-d)k} e^{20nk}
             F(y)\exp\!\left(\frac\beta2
                             \sum_{f\in\mathcal A_D}c_f(y)\right).   \tag{5}
\]
The right side works for every real reference in the chosen cells. Integrate it over those k reference cubes, then take the remaining Lebesgue integrals. Sum over the cell tuples, enlarging the nonnegative integral to all cells. Tree fixing preserves the tilted integral too, since all face prices are gauge invariant. Dividing by the true \(Z_h\), (2) bounds the result by
\[
                    (2^{1-d} e^{20n}2^{9n})^k
                         \le 2^{-2vk}.
\]
No conditional Gibbs normalization has been estimated here. Summing (3) gives at most \((1+2^{-2v})^h-1\le2h2^{-2v}\le\epsilon/64\). With the omitted cells from §2 the relative error on **each** partition is at most \(\epsilon/32\).

### 5. The two complete traces and bit arithmetic

Make a matrix index i from a retained cell and a surviving cubature node on it. Let \(w_i\) be its positive cubature weight times the product of the n Jacobians. Let \(H(i,j)\) be the sum of all face prices with anchor time at the current step i, using j as the next step. Purely spatial plaquettes lie in i, and temporal plaquettes use the outgoing time links from i and spatial links from both steps. Then
\[
                  A_{ij}=w_i e^{-\beta H(i,j)},\qquad
                  \widehat Z_h=\operatorname{Tr}(A^h).             \tag{6}
\]
Indeed expanding this cyclic product uses every weight exactly once. The nodes, cell list and steps were the same on both tori. A is entrywise positive. We use no self-adjointness or spectral-gap property of this finite surrogate. By §4 the two traces give
\[
        |2\log\widehat Z_m-\log\widehat Z_{2m}-K_m|
                           \le 3\epsilon/16 .                      \tag{7}
\]
One can omit the common constant involving \(\pi^{-2n}\) from every entry during computation of this contrast, since it cancels exactly.

Here are details that allow positive rational arithmetic without a lower bound on either partition. Denote the matrix with that constant omitted by \(A^0\), and choose
\(\kappa=\epsilon/(128 m)\).
Approximate every entry by a positive rational within a multiplicative factor \(e^{\pm\kappa}\). Then the trace at h changes by a factor in \(e^{\pm h\kappa}\), by positivity of each product. The error on the contrast is at most \(4m\kappa\).

* With the constant omitted, all factors outside the exponential are positive rationals. Each node has rational chart coordinates, by §3. The chart square roots can be enclosed by dyadic bisection with the denominators bounded away from zero. Compute \(\beta H(i,j)\) to error at most \(\kappa/4\) by refining the individual normalized links to \(c\kappa/(Bn)\) coordinate error, with c an absolute sufficiently small constant. The sum has \(6N\) bounded-degree terms, and all products have at most four bounded factors. Clip the resulting rational argument x below at zero.
* For \(x\ge0\) truncate \(\exp(x)\) after degree \(D\ge 4x+\log(16/\kappa)+1\). The relative omitted tail is at most \(e^{-D+(\mathrm e-1)x}\), by multiplying the omitted terms by \(e^{j-D}\) at order j and summing. Any integer upper choice using \(\log_2(16/\kappa)\) suffices. Invert the rational sum. Including the argument error, the entrywise log error is below \(\kappa\). The degree needed is \(O(Bn+v)\).
* The index count is at most \(e^{C(n+v)}B^6\) by §§2–3. Building every entry to the stated accuracy uses rational operations with bit lengths bounded by a fixed polynomial in the rule sizes, input length, \(Bn\) and v. Put all rational entries over one common denominator, even the product of the denominators. Its bit length is bounded by the sum of their bit lengths. Exact integer matrix powers up to \(2m\) use bit lengths at most a constant times \(2m\) times the sum of the maximum entry bit length after clearing and the log of the matrix size, by the elementary product expansion. Thus straightforward repeated multiplication already fits (1).
* Finally take logs of the two positive rational traces to absolute error at most \(\epsilon/32\) each. Factor out a power of two to reduce the argument y to \([1,2]\). Use \(2\sum_{j\ge0} z^{2j+1}/(2j+1)\) with \(z=(y-1)/(y+1)\le1/3\), also for \(\log 2\). Include the absolute exponent of the extracted power of two in the error budget for \(\log 2\). The geometric tail gives polynomial bit cost in the trace bit lengths and r.

Adding (7), \(4m\kappa\) and \(3\epsilon/32\) gives less than \(\epsilon/2\). The reported center with this conservative error therefore yields an interval of width at most \(\epsilon\). All the stated polynomial costs in \(e^{C(n+v)},B,1+b\) are of the form (1), since \(n=3(2m)^3+1\). In particular there is no exponent proportional to \(m^3\) on B.

### 6. Connection to the issued parameter

If an issued coupling is specified only by an enclosure, account separately for its displacement from the rational used above. For \(S_h=\sum_f c_f\), \(0\le S_h\le 12 h N\). Differentiating the two log integrals gives \(K_m'=E_{2m}S_{2m}-2E_m S_m\), hence \(|K_m'|\le24 m N\). A displacement bounded by \(\gamma\) adds at most \(24mN\gamma\) to the absolute error. This simple price can be large. An assertion about the leading logarithm alone is inadequate.

For \(m\ge16384\) an upper endpoint at most \(61/1000\), including all parameter errors, certifies the corresponding finite scalar premise of SEED71qvy (6). Using that row at a specified native half-side \(n_{\rm native}\) also requires \(m\le2n_{\rm native}/9\). A lower endpoint strictly above the scalar threshold rules it out for that size. A verified occurrence at one lattice size by itself supplies no statement of frequency in the returned family.

## Not done / not checked

**GAP:** No such passing value at physical scale has been derived. The bound (1) allows an enormous computation. Neither the asymptotic count nor the pruned rank guarantees practical feasibility. There has been no numerical run, formal replay or proof that the thermal ratio approaches any particular value.

## Resume here

The next analytic target is a bound on the **contrast** of the two trace powers in (6) in a growing-parameter regime. In using this construction, charge the relative partition errors before inferring any statement about the true thermal statistic. The entrywise positive quadrature alone gives no uniform contraction in the relevant sectors.
