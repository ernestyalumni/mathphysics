# YM-SEED71qvzf. A finite approximation of the entire transfer spectrum

## Result

Fix spatial side \(2m\ge6\) and coupling \(\beta\ge0\). Use the isotropic Wilson conventions of SEED71qvze. Let T be the full positive transfer with nonzero spectrum on gauge-invariant states, so the full partition function at time period h is \(Z_h=\operatorname{Tr} T^h\). For integer \(v\ge4\) we construct a real symmetric, entrywise positive matrix C of order at most
\[
                          e^{C_0(m^3+v)}(1+\beta)^{C_0}.             \tag{1}
\]
Use this **same** matrix for every even \(h\ge4\), and for \(h=\infty\). For a compact operator A let
\(E_h(k,A)=(\sum_{i>k}s_i(A)^h)^{1/h}\)
in decreasing singular values beginning at 1, with \(E_\infty(k,A)=s_{k+1}(A)\) and zero padding. Then
\[
       \boxed{\displaystyle
       |E_h(k,T)-E_h(k,C)|\le 6\cdot 2^{-2v}\|T\|_{S_h}
                        \quad(k=0,1,\ldots).}                       \tag{2}
\]
An entrywise positive **rational symmetric** matrix satisfies (2) with 8 in place of 6 and costs at most (1) times a polynomial in the bit length for rational input. Its square is positive semidefinite and gives the corresponding squared singular values for two steps. There is also a positive semidefinite intermediate Gram matrix B with exact temporal integration, and a positive semidefinite one-step approximation by a separate polynomial rule in §6.

Increasing v to \(O(m^3+\log(1+\beta)+\log(1/\epsilon))\) bounds the **sum of absolute errors of the whole sorted list**, including multiplicities, by \(\epsilon\|T\|_{\rm op}\) for \(0<\epsilon<1/2\). This gives simultaneous rank-tail control at every real \(h\ge1\), with the bit bound of SEED71qvze (1). This estimate gives no value for the second level or the tail of C. The positive bound needed for a physical mass gap remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson transfer convention and the estimates of SEED71qvze. The PI suggested using a pointwise relative kernel error for a positive semidefinite implementation, the Hopf rule in §6 and the negative-part bound. Three author-side readers checked the even-power argument and two checked the extension to the entire list. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R552ch-wilson-seam SEED71qvy-native-scale SEED71qvze-thermal-cubature
do
    git show bf99fd29a:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The positive feature space

Write \(N=(2m)^3\), \(n=3N+1\). Use one spatial tree and the same gauge on every slice as in SEED71qvze §1. A spatial configuration x has \(2N+1\) free chord links after that rotation. Write \(X_e\) for the reconstructed spatial link, identity on the tree, and M(x) for the sum of its spatial plaquette prices. Write \(t=(t_z)\) for the N outgoing time links. Define
\[
 \begin{split}
 L(x,y,t)&=\prod_{e=(z,w)}
       \exp[-\beta(1-X_e\cdot t_zY_e t_w^{-1})],\\
 K(x,y)&=e^{-\beta(M(x)+M(y))/2}\int L(x,y,t)\,dt .
 \end{split}                                                        \tag{3}
\]
Here the dot is the real quaternion inner product, e ranges over the \(3N\) positive spatial edges and the integral uses product probability Haar. Inverting all t interchanges x and y in L.

There is a bounded continuous Hilbert feature \(\phi(x)\) with
\(K(x,y)=\langle\phi(x),\phi(y)\rangle\). Indeed the one-link exponential dot kernel has the inner-product expansion from the vectors
\(e^{-\beta/2}\sqrt{\beta^j/j!}\, X_e^{\otimes j}\)
in the orthogonal sum over \(j\ge0\). Tensor over the edges and call the resulting vector \(\Phi(x)\). Site rotations act by orthogonal maps on the full edge variables, and therefore unitarily on the features. Their Haar average is the orthogonal projection onto the invariant feature space, by invariance and inversion. Apply this projection to \(\Phi(x)\) and multiply by \(e^{-\beta M(x)/2}\) to obtain \(\phi(x)\). This argument applies on the full raw slice before restriction to the tree section. In particular the projected vector is unchanged by site rotations.

Use the representative
\[
                        T=\int\phi(x)\otimes\phi(x)\,dx
\]
on that space, with product Haar on the spatial chords. This is positive trace class by boundedness. Its nonzero spectrum agrees with the full symmetric transfer (3) acting on the raw spatial variables with gauge average. Indeed mapping a raw scalar function to its integral against the features gives the two operators as the two orders of the map and its adjoint. Forest fixing leaves the feature integral unchanged. The raw kernel annihilates the orthogonal complement of the site-invariant functions because one may gauge each argument separately. The product of kernels around the period uses every magnetic weight once and all temporal links independently, giving the stated partition identity.

### 2. Product rules held fixed in h

Use the cell charts, prefix construction and triangular pivot lists of SEED71qvze §§1–3 with the following modifications.

* Split a slice into the spatial group x with three free wrapping links and \(2N-2\) pivots, and the temporal group t with one free root and \(N-1\) pivots. Use separate cell lists and cubatures. A temporal pivot is the square over a spatial tree edge with price \(1-t_z\cdot t_w\) after tree fixing. Inverting all temporal links preserves these prices. All spatial and temporal pivots are distinct, also between steps.
* Use the same \(n,v\) for each group with chart subdivision \(\lceil10^4\sqrt{1+\beta}\rceil\), retention threshold \(16n+8v\) on \(1+\beta\) times the group's pivot sum, and cubature degree \(d=128n+4v+10\). Enlarge the midpoint tests in the prefix search with this threshold. Every omitted cell fails its group's energy test throughout. Neither threshold nor degree depends on h.
* For each group let I denote its exact product Haar integration, \(I_G\) restriction to the retained cells, \(I_b=I-I_G\) the omitted part, and Q the positive cubature on the retained cells. Include the chart Jacobians in the cubature weights. For the temporal group only, average the rule and its image under inversion of all t, writing the answer as \(Q_t\). In using \(I_b\) and \(I_G\) for this group, take the corresponding original or inverted sets before averaging. The inverted cells admit the same parametrization followed by inversion. Their Jacobians and price tests are identical in that parametrization.

Each group has size bounded by (1) including the search, by the same prefix volume proof with the appropriate number of roots. Before symmetrizing, the elementary identity for a group is \(I-Q=I_b+(I_G-Q)\).

Here is a uniform bound for mixed integrals on these groups. Use the product of the Wilson weights before temporal integration over any period \(h\ge4\). In any of the \(2h\) groups take \(I_G-Q\), in some others take \(I_b\), and in the rest take I or \(I_G\). Let j be the number of differences and l the number of omitted-group integrals. For any fixed inversion choices, the absolute value of the resulting integral is at most
\[
                              2^{-2v(j+l)} Z_h.                    \tag{4}
\]
To prove it, for each selected cell tuple in the j differences apply the Taylor argument of SEED71qvze §4, with one complex scalar per **group**, even when two groups occur on the same slice. The face set \(\mathcal A\) touched by their variables has at most \(6nj\) faces. To leave room for simultaneous omissions, strengthen the real comparison there to
\[
       \beta\operatorname{Re}c_f(\text{complex})\ge
                              \tfrac34\beta c_f(\text{real})-1.
\]
Indeed a chord change \(\Delta\le24/a\) at chart subdivision a costs at most \(3\Delta^2/2\) when retaining \(3/4\) of the squared-chord price, by weighted Cauchy. The imaginary motion costs at most \(400000/a^2\) before multiplication by \(\beta\), as in that proof. Inversion preserves these estimates. The Jacobians obey the same bounds. Thus after all terms of total degree at most d in any one of these groups are killed, the cost is \(2^{(1-d)j}e^{20nj}\) with weight
\(\exp((\beta/4)\sum_{\mathcal A} c_f)\)
in the full real integral. The reference points in the selected cells are arbitrary, so they can be integrated before summing the cells.

For each omitted group use
\[
              1_{\rm omitted}\le e^{-(14n+8v)/4}
                                e^{(\beta/4)\sum_{\rm pivots}c_f}.
\]
There are at most \(n l\) such pivot faces, with no repetitions there. They may overlap \(\mathcal A\). The total tilt on any face is at most half its coupling. Drop any further real restrictions and apply SEED71qvze (2) after restoring the tree gauges. The factor relative to \(Z_h\) is bounded by
\[
  [2^{1-d} e^{20n}2^{9n}]^j
               [e^{-(14n+8v)/4}2^{3n/2}]^l
                        \le 2^{-2v(j+l)} .
\]
This proves (4). No assertion of a small conditional integration error given arbitrary external links was needed.

### 3. From mixed errors to a spectral bound

Let \(x_i,w_i\) be the spatial cubature points and positive weights, and set
\[
 T_G=\int_G\phi(x)\otimes\phi(x)\,dx,\qquad
 T_Q=\sum_i w_i\phi(x_i)\otimes\phi(x_i),\qquad
 B_{ij}=\sqrt{w_iw_j}\,K(x_i,x_j).
\]
B is the positive semidefinite Gram matrix with the nonzero spectrum of \(T_Q\). Let C be the same matrix with temporal integral replaced by \(Q_t\). By temporal inversion it is real symmetric, with positive entries. Put \(\tau=2^{-2v}\).

For every even \(h\ge4\),
\[
  \|T-T_G\|_{S_h}\le\tau\|T\|_{S_h},\qquad
  \|T_G-T_Q\|_{S_h}\le\tau\|T\|_{S_h},\qquad
  \|B-C\|_{S_h}\le4\tau\|T\|_{S_h}.                                  \tag{5}
\]
For a self-adjoint difference, its h-th Schatten power is the trace of its h-th power. In the first difference every spatial integral in the closed product uses \(I_b\), and every temporal integral uses I. Apply (4) with \(l=h\). In the second difference every spatial integral uses \(I_G-Q\). Apply (4) with \(j=h\). These trace expansions follow by multiplying the rank-one feature operators, with bounded integrands and finite measures.

For the third difference the **same** spatial cubature appears in both matrices. Every temporal edge now carries \(I-Q_t\). Expand each temporal difference as in §2 and each spatial cubature as \(I_G-(I_G-Q)\). At fixed inversion choices there are at most \(4^h\) terms. In every term \(j+l\ge h\) because all h temporal differences are present. The weights for the temporal inversion choices sum to one. Thus (4) gives at most \((4\tau)^h Z_h\), which proves (5). Keeping the extra \(\tau\) on each spatial difference even gives \([2\tau(1+\tau)]^h Z_h\) by summing over the chosen spatial groups. This step bounds an actual signed difference, including all mixed products. No commutation of B and C is assumed.

The same estimates hold in operator norm by letting h tend to infinity through even integers, since the operators and rules are fixed and the singular values are fourth-power summable. For any compact A with finite indicated norm,
\(E_h(k,A)\) is its distance to rank at most k in that norm. Truncating a singular expansion gives the upper bound. For any rank-k perturbation L the variational formula for singular values gives \(s_i(A-L)\ge s_{i+k}(A)\), by intersecting the test subspace with the kernel of L. This gives the lower bound. The distance function is therefore 1-Lipschitz. Apply it to (5) and use equality of the tails for \(T_Q\) and B, proving (2).

For a positive semidefinite correction, write \(C=C_+-C_-\) for its spectral parts, and let P project onto its negative eigenspace. Then
\(0\le C_-\le P(B-C)P\), so \(\|C_-\|_{S_h}\le\|B-C\|_{S_h}\) by eigenvalue order and compression. Thus (2) holds with \(C_+\) and 10 in place of 6. The correction need not preserve entrywise positivity.

### 4. A rational matrix

For rational coupling, evaluate each entry of C to relative error at most \(\tau\), preserving its sign and symmetry by reflecting just the upper triangle. This is possible in the bit bound of (1) times a polynomial in the input bit length. The rational rules before multiplication by the Jacobians have the construction and bit sizes of SEED71qvze §3. In C the spatial Jacobians contribute a common constant \((4/\pi^2a^3)^{2N+1}\) and the temporal ones a common \((4/\pi^2a^3)^N\), times rational factors. After extracting the common constants the weights are rational. Their positive square roots and all local chart denominators can be approximated relatively by bisection. Compute the constants with relative precision \(c\tau/n\) before taking powers. For instance the integral \(4\int_0^1(1+x^2)^{-1}dx=\pi\) has bounded derivative in the integrand, so even an elementary equal-mesh rule with \(O(n/\tau)\) terms suffices up to an absolute multiplier. The remaining positive sums with exponential weights have the entrywise control of SEED71qvze §5 with the log error chosen below \(\tau/4\). Products of the spatial and temporal table sizes still obey (1) after increasing the absolute constant.

Let \(\bar C\) be the resulting rational matrix. Since C is entrywise positive, termwise comparison in the closed-product sum gives, for even h,
\[
   \operatorname{Tr}(\bar C-C)^h\le\tau^h \operatorname{Tr} C^h.
\]
Thus \(\|\bar C-C\|_{S_h}\le\tau\|C\|_{S_h}\le
\tau(1+6\tau)\|T\|_{S_h}\). The operator bound follows by the same limit. This proves the rational version. No eigensolver or lower bound on the smallest eigenvalue enters the construction.

### 5. The whole sorted spectrum and the thermal test

**Counting the spatial rank more closely.** Write \(B_0=1+\beta\), \(A=\lceil 2^{200n}B_0^{9/2}\rceil\) and \(R_j=A2^j\). We claim that the number of spatial nodes at precision parameter j is at most \(R_j\), for every integer \(j\ge4\).

In the prefix volume proof of SEED71qvze §2, use \(\eta=n/(n+j)\) in the exponential test instead of 1. At completion of the spatial list, write \(l=2N+1\) and \(T_*=16n+8j\). Its retained cells have \(B_0\) times the pivot sum at most \(4T_*+3n+4\) everywhere. Since there are three free roots, the number of cells is at most
\[
       (40a^3)^l e^{\eta(4T_*+3n+4)}
                    [2(\eta B_0)^{-3/2}]^{l-3}.
\]
Indeed the one-link integral is bounded by \(2 t^{-3/2}\) at every \(t>0\) by integrating \((2/\pi)e^{-t y}\sqrt{y(2-y)}\) on \([0,2]\). We have \(40a^3\le 2^{46}B_0^{3/2}\) and \(\eta(4T_*+3n+4)\le71n\). The number of nodes per cell is at most
\(\binom{3n+d}{3n}\le [150(1+j/n)]^{3n}\)
with \(d=128n+4j+10\). Together these bounds give at most
\(2^{180n}B_0^{9/2}(1+j/n)^{5n}\)
nodes. The scalar maximum of \((1+x)^5 2^{-x}\) for \(x\ge0\) occurs at \(5/\log 2-1\) and is below \(2^{10}\). This proves the claim.

**Summing the errors.** Let \(\lambda_i\) be the decreasing eigenvalues of T, and fix \(M=C\) or \(\bar C\) at parameter v. The operator-norm estimates of (5) and §4 imply
\[
       |\lambda_i-s_i(M)|\le 8\cdot 4^{-v}\|T\|_{\rm op},\qquad
       \lambda_{R_j+1}\le 2\cdot 4^{-j}\|T\|_{\rm op}
                                      \quad(j\ge4).                 \tag{6}
\]
The first estimate is (2) with \(h=\infty\). For the second use only the spatial approximation \(T_Q\) at j, of rank at most \(R_j\). No nesting of spatial rules is required. Use the first bound up to \(R_v\) and sum the second over \(R_j<i\le R_{j+1}\), for all \(j\ge v\), where \(s_i(M)=0\). This gives
\[
 \boxed{\displaystyle
     \sum_i |\lambda_i-s_i(M)|
       \le \left(8R_v4^{-v}+\sum_{j\ge v}2 R_j 4^{-j}\right)
                            \|T\|_{\rm op}
       =12 A 2^{-v}\|T\|_{\rm op}.}                                \tag{7}
\]
Only M at v needs to be constructed. Take \(12 A2^{-v}\le\epsilon\). The stated order of v suffices, using an integer power of two above \(B_0\) if convenient. Substitution in (1) gives the stated bit bound. For every real \(h\ge1\) and every k, the reverse triangle inequality on the tails and \(\ell^h\le\ell^1\) now give an additive error at most \(\epsilon\|T\|_{\rm op}\). This uses the singular values of M, so a negative eigenvalue of M is taken in absolute value.

**Thermal comparison.**

Let \(\zeta\) be the relative error bound of (2) on its range, or \(\epsilon\) from (7) at all \(h\ge1\). For a nonzero operator L put \(w_h(L)=E_h(1,L)/\|L\|_{S_h}\). Then
\[
          |w_h(T)-w_h(M)|\le2\zeta ,
\]
by the applicable tail estimate at k one and zero and \(w_h(M)\le1\). At \(h=\infty\) this compares the true subleading ratio with the ratio of the two largest singular values of M. For finite real \(h\ge1\) use \(Z_h=\sum_i\lambda_i^h\) and put
\(K(h)=2\log Z_h-\log Z_{2h}\) at this fixed spatial size. The normalized h-th eigenvalue powers of T form a probability vector with largest entry \(1-w_h(T)^h\). Its squared sum is between the square of that largest entry and the entry itself. Therefore
\[
    -\log(1-w_h(T)^h)\le K(h)\le-2\log(1-w_h(T)^h).                  \tag{8}
\]
For example a sufficient condition for \(K(h)\le k_0\) is
\[
                 w_h(M)+2\zeta\le(1-e^{-k_0/2})^{1/h}.
\]
Take \(h=m\) for the native scalar test. The constant in (2) is uniform in h, but a fixed additive error in \(w_h\) can still be too large in this test. For even m take \(v=O(\log m)\) with sufficiently large coefficient to make the error smaller than any prescribed fixed power of \(1/m\). For odd m one can use (7) at the higher precision just specified or SEED71qvze directly. For general h, replacing \(Z_h,Z_{2h}\) by the sums of the corresponding powers of \(s_i(M)\) costs at most \(2h\log((1+\zeta)/(1-\zeta))\) in \(K(h)\), since the two norms are each within relative error \(\zeta\). Indeed for \(a_t=\|M\|_{S_t}/\|T\|_{S_t}\) the change in the contrast is exactly \(2h\log(a_h/a_{2h})\). This last absolute error can grow with h.

**Size bound given the face estimate.** At \(v=4\), (5) controls the fourth-power mass beyond \(R_4\) by \((2\cdot4^{-4})^4 Z_4\). For \(h\ge4\) the fraction beyond that rank of the total h-th power mass only decreases, since reweighting by \(\lambda_i^{h-4}\) favors the first \(R_4\) entries. Cauchy on those entries of the normalized probability vector gives
\[
        K(h)\le \log R_4-2\log(1-(2\cdot4^{-4})^4)
               \le C_2 m^3+\tfrac92\log(1+\beta).
\]
This explicit bound is far too large for the \(61/1000\) test.

### 6. Alternative positive semidefinite implementation

Keep the spatial nodes and both magnetic half-weights in (3). Replace each of the \(3N\) crossing factors \(e^{-\beta(1-u\cdot w)}\) in L by
\[
            e^{-2\beta}\sum_{l=0}^D
                        \frac{\beta^l(1+u\cdot w)^l}{l!}.
\]
This is a positive semidefinite dot kernel by the tensor powers of \((1,u)\). The product and gauge average remain positive semidefinite by the same invariant feature projection as in §1. Each factor has relative error at most \(\exp[-D+2(\mathrm e-1)\beta]\) by the exponential tail estimate. Take D of order \(1+\beta+v+\log N\) large enough to make this at most \(\tau/(3N)\). Here the relative error is **one-sided**. At every integration point \(x=\beta(1+u\cdot w)\ge0\), so the factor ratio \(e^{-x}\sum_{l=0}^D x^l/l!\) is at most one. With \(\delta=\tau/(3N)\), the ratio of the truncated product to L lies in
\[
           [(1-\delta)^{3N},1]\ \subseteq\ [1-\tau,1]
\]
by Bernoulli's inequality. The same bounds hold after integrating against the positive temporal measure and multiplying by the unchanged spatial weights. Thus the resulting Gram matrix \(\widetilde B\) satisfies \(0\le B_{ij}-\widetilde B_{ij}\le\tau B_{ij}\) entrywise, giving \(\|\widetilde B-B\|_{S_h}\le\tau\|B\|_{S_h}\) by the same closed-product bound at every even \(h\ge4\) and by passage to operator norm. For a different approximation with two-sided errors one would need to control the upper product as well.

In exact arithmetic the Haar averages here need only strength \(6D\) at each temporal site because six spatial bonds meet the site. In coordinates
\((\sqrt x\cos\theta,\sqrt x\sin\theta,\sqrt{1-x}\cos\psi,\sqrt{1-x}\sin\psi)\)
the three coordinates are independent uniforms on \([0,1]\) and the two circles, by the surface element. Use more than \(6D\) equispaced points per angle. Surviving monomials have even degree in each coordinate pair and become polynomials in x of degree at most \(3D\). A positive Gauss rule for x gives \(O((1+D)^3)\) nodes per site. The remaining finite spin contraction on a three-dimensional periodic spatial grid has cost \((C_1(1+D))^{O(m^2)}\) exact scalar operations per pair of spatial nodes with exponential prefactors supplied or kept symbolic, by grouping planes and fixing the first before closing the period. This stays within a surface exponential for \(\log(1+\beta)=O(m)\), with the cost of v absorbed by \(O(m^3+v)\) in the logarithm. This option concerns an exact positive semidefinite representation. The rational construction in §4 gives the all-coupling bit bound separately.

## Not done / not checked

**GAP:** No bound small enough for the physical excited tail test and no proof of a uniformly positive physical spectral gap. In particular (1) by itself permits far too many modes. The construction is on paper. No numerical diagonalization, transfer measurement or formal replay was performed.

## Resume here

Control the rank-one residual of the finite matrix in §5 at a matched physical length, with its full multiplicities and the explicit error of (2). A bound on one matrix coefficient alone does not control this residual.
