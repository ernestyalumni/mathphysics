# YM-R291 | Exact pinned determinants and a two-law fourth moment

## Result

Use the notation and both endpoint laws of YM-R286 (1)–(5), with \(m=2r,\ n=4r,\ V=n^3\), unit spatial link metrics, positive \(t\), probability Haar and the ordinary fundamental \(SU(2)\) action. For \(s\ge s_0\), \(q\in\{2,4,6\}\), \(\alpha_s=Ve^{-12s}/t^2\), \(Q=De^{-3s}\) in the range of YM-R281 (3), let \(Z_q(s)\) be the trace of the \(q\)-th power of \(e^{-sH/2}T_t^r e^{-sH/2}\) and \(J_s\) the separate-end normalizer in YM-R286 (3). For all sufficiently large \(t\) put \(b=\lfloor t^{1/9}\rfloor\) and suppose \(r\ge b^2\). The proposed estimate is
\[
  \left|\log Z_q(s)-q\log J_s-27q\alpha_s\right|
       \le C[\alpha_s(t^{-1/18}+e^{-3s})+V Q^n].
\]
It combines a scalar determinant identity with a fourth-moment argument in both endpoint laws. This estimates the separate normalized traces, including \(q=6\). In particular one can cancel their common term in the purity and moment ratios at a common geometry and time.

## Labels

**conjectured**. Paper argument. The numerical equation references without letters below refer to YM-R286. The two-law comparison, relative curl and harmonic estimates, and differentiated connected-support bound of YM-R281 and YM-R286 remain inputs. The argument changes the scale, the estimates on the pin and the treatment of the mixed fourth moment. All Fourier measures are normalized. No numerical experiment or formal verification.

## Evidence

### 1. Haar measure and the two endpoint laws

For each fixed set of temporal links \(u_j\) on an open arm use site rotations \(g_0=1,\ g_{j+1}=g_j u_j\). Replace each spatial field by \(g_j\cdot x_j\). This preserves every spatial Haar factor, fixes the initial field even under a prescribed start, and converts the electric energy to squared chords divided by two. Each \(F_s\) is invariant, and \(B_s\) is invariant separately at each end by changes of its spin variables. One can perform this change independently on every arm. The integral over the original temporal links then has mass one. The slab and integration-by-parts arguments instead use the original link integral.

With \(p=1-\operatorname{Re}U\), the density of \(p\) for one Haar quaternion is \(2\sqrt{p(2-p)}/\pi\) on \([0,2]\). Thus
\[
 j_0(t)=\sqrt{2/\pi}\ t^{-3/2}\left(1-\frac{3}{8t}+O(t^{-2})\right),
 \qquad \sqrt{2/\pi}=\frac{(2\pi)^{3/2}}{2\pi^2}=c_0 .
\]
Expand \((1-p/2)^{1/2}\) through degree one on \([0,1]\) and integrate the exponentially small remainder on \([1,2]\). This also gives the uniform ratio estimate for \(\tau\in[t/2,t]\).

In the long trial there are \(L=3V(r+1)\) Haar links and \(3L\) real variables. With the stated Cayley coordinates, multiplication of the constant Haar factors by the Gaussian normalization gives \((c_0t^{-3/2})^L\). Dividing by \(j_0(t)^{3Vr}\) leaves \(3V\log(c_0t^{-3/2})+O(Vr/t)\) in the logarithm. The free slice matters if \((\log t)/r\) is large. For a prescribed start and \(k\) steps on a cube of side \(b\), \(L_{\rm pin}=3(b-1)b^2k\) is both the number of electric increments and the number of integrated spatial links. In the normalized integral written in the spatial fields there is one factor \(j_0(\tau)^{-L_{\rm pin}}\) and the electric action is still present in the exponent. There is no Haar factor at the prescribed slice. After extracting the flat Gaussian integral the remaining constant is
\[
 \left(\frac{c_0\tau^{-3/2}}{j_0(\tau)}\right)^{L_{\rm pin}}
 =\exp O(L_{\rm pin}/\tau).
\]
This explains where a second copy of the electric normalization, or an extra endpoint volume, would give an incorrect comparison.

The true open magnetic weights are \(1/2,1,\ldots,1,1/2\). In the tilted moment involving \(S_{0:k}\) with \(k<r\), the coefficient at time \(k\) is \((1-\gamma)t/2+t/2\). Consequently the numerator after removal of endpoint factors is exactly \(\langle 1,T_{(1-\gamma)t}^{k}T_t^{r-k}1\rangle\) on the changed arm. On a joined seam the two physical endpoint fields are distinct and each has only one ordinary magnetic half. The heat seam adds a bounded single-link logarithmic derivative at \(s\ge s_0\), with no ordinary magnetic term.

For \(q\) independent open arms the \(2q\) factors \(F_s\) in the numerator and denominator of a moment cost at most \(2^{12qV}\) together. For the actual joined law there are \(q\) factors \(B_s\), costing at most \(2^{6qV}\) together. The factors \(B_s(\mathbf1,\mathbf1)\) used in \(J_s\) cancel from probabilities. After removal the other arms integrate out identically. The positive spectral measure of the constant unit vector has mass one, so \(U_{r-k}\le U_r^{1-k/r}\). These observations give YM-R286 (10) in both laws without a conditional estimate at the neighboring endpoint. In the trace identity the product of \(e^{c_s}\) restores one factor \(B_s(\mathbf1,\mathbf1)\) for each seam and cancels precisely the two incident \(F_s\)'s. Jensen under the two normalized probabilities gives the stated two directions of (4).

### 2. Exact scalar determinants

For \(a\ge0\) let
\[
 \omega(a)=2\operatorname{arsinh}(\sqrt a/2),\qquad
 \cosh\omega=1+a/2,\qquad w(\theta)=2-2\cos\theta.
\]
The identity \(w+a=e^\omega|1-e^{-\omega+i\theta}|^2\) gives
\[
 \int \log(w+a)\,\frac{d\theta}{2\pi}=\omega(a),\quad
 \prod_{j=0}^{d-1}(w(2\pi j/d)+a)
     =e^{d\omega}(1-e^{-d\omega})^2 .
\]
Use the log series for positive \(a\), then integrable domination by a constant plus \(|\log w|\) for the integral at zero. The product follows from the roots of unity. In particular the periodic log product is at most \(d\omega(a)\) for positive \(a\).

Let \(A_b\) be the spatial curl square on the internal links of the cube, including all colors. For a spatial eigenvalue \(a\), the pinned time matrix on \(1,\ldots,k\) has off-diagonals \(-1\) and diagonal \(2+a\) up to its final entry \(1+a/2\). This last entry uses the terminal magnetic half. The prescribed zero start has zero initial magnetic price. Expanding determinants back from the terminal end gives \(d_0=1,\ d_1=1+a/2,\ d_j=(2+a)d_{j-1}-d_{j-2}\). Hence
\[
 d_k=\cosh(k\omega(a)),\qquad
 \omega(a)-(\log2)/k\le f_k(a):=k^{-1}\log d_k\le\omega(a).
\]
This includes \(a=0\) and \(k=1\). It also fixes the Gaussian normalization directly. At \(a=0\) the determinant is one for any depth.

Pad \(A_b\) by zero on its missing wrap links. This changes no summed \(f_k\), since \(f_k(0)=0\). The periodic spatial curl square differs by rank \(O(b^2)\) because only spatial faces meeting a cut were added. Both spatial spectra lie in an absolute bounded interval, and \(f_k\) is increasing and uniformly bounded there. Eigenvalue interlacing changes the sum by \(O(b^2)\) uniformly in \(k\). The periodic eigenvalues are 0 once and \(\eta(\xi)=\sum_i|e^{i\xi_i}-1|^2\) twice per color. The spatial function \(\omega(\eta(\xi))\) is uniformly Lipschitz, since \(\sqrt\eta\) is the norm of the vector of phase differences and the outer function has derivative at most one. Therefore
\[
 \mathcal D=3\int\omega(\eta(\xi))\,d\xi,\qquad
 \frac{\log\det K^{\rm pin}_{b,k}}{2kb^3}
     =\mathcal D+O(b^{-1}+k^{-1}).
\]
For fixed \(k\) the \(b\to\infty\) limit is \(3\int f_k(\eta)\). This proves the matching pinned determinant in YM-R285 without temporal modifications or a logarithmic rank loss.

For the long trial, adding the missing periodic time difference and restoring the two half magnetic weights to one are positive changes. Thus the periodic determinant is an upper bound in the direction needed by Jensen. At length \(r+1\) use the periodic product above for each spatial eigenvalue shifted by \(\mu^2\). The shift increases \(\omega\) by at most \(\mu\), by the same Lipschitz estimate. For \(0<\mu\le1\) this proves
\[
 \frac1{2Vr}\log\det K_\mu
       \le \mathcal D+O(\mu+1/n+1/r).
\]
The factor 3 in \(\mathcal D\) counts two transverse modes times three colors divided by two. The longitudinal log integral vanishes.

The chord and first-order estimates of YM-R285 Section 2 hold globally in the Cayley coordinates by telescoping at most four unit factors. The Gaussian expectation of the absolute price discrepancy per face is at most \(C\mu^{-3}/\sqrt t\), using component variances bounded by \(\mu^{-2}\). The extra Haar log costs at most \(C\mu^{-2}/t\) per link. The trial mass has a positive sign in the log ratio. Together with Section 1 these give
\[
 \frac{1}{Vr}\log\frac{U_r(t)}{j_0(t)^{3Vr}}
 \ge -\mathcal D-C\left(\mu+\frac{1}{n}
       +\frac{1+\log t}{r}+\frac{\mu^{-3}}{\sqrt t}+\frac{\mu^{-2}}t\right).
\]
This suffices at fixed \(\mu\) followed by \(\mu\downarrow0\) in YM-R285, and with \(\mu=b^{-1}\) below.

### 3. Uniformity of the pinned comparison

On each spatial cube write \(E,M\) for the total internal electric and magnetic prices through \(k\) steps, including both endpoint halves in \(M\). After the electric normalization the walks on disjoint internal links are independent. Dropping magnetic faces crossing the cut or touching leftover sites increases the integral. The unused walks integrate to one. For \(A>0\) the part of one normalized factor with \(\tau(E+M)>A b^3 k\) is at most
\[
 \exp(-A b^3 k/2)\left(j_0(\tau/2)/j_0(\tau)\right)^{L_{\rm pin}}
       \le \exp[-(A/2-C)b^3 k].
\]
Indeed the walk expectation is of \(e^{-\tau M}\), which on that event is at most \(e^{-A b^3 k/2} e^{\tau E/2}\). The spectral upper bound on \(K^{\rm pin}\) and its dimension imply \((\det K^{\rm pin})^{-1/2}\ge e^{-C'b^3 k}\). Choose \(A\) before the large-size limit, independently of the pinned field.

On the complement all links lie in a small Cayley chart after a rotation fixed by the pinned slice, as quantified next. If \(D a+b_0\) denotes the affine curl array, including time differences, on all real unpinned arrays, then \(D\) is injective by summing from the start. The Gaussian integral at that pin differs from the zero-pin integral by
\(\exp(-\inf_a\|Da+b_0\|_w^2/2)\le1\).
The nonzero initial magnetic half is retained in the constant rows of this affine problem. The extra Haar Jacobian is at most one. For fixed \(b,k\), a fixed starting-slice tree and the initial half cost give bounded scaled links on the good event, with a bound depending on \(A,b,k\). The linearization error there tends to zero uniformly. Take the large-\(t\) limit, then \(A\to\infty\), to get the zero-pin upper bound of YM-R285, including the supremum over initial links. For the growing cube the detailed estimate below gives a relative upper bound \(\exp(O(b^3))\) at \(k=b\), already absorbing the tail.

All comparisons here are on logarithms per spatial site and step. The number of disjoint cubes is \(\lfloor n/b\rfloor^3\), so the normalized estimate costs the factor \((b\lfloor n/b\rfloor/n)^3=1+O(b/n)\). No union bound on the probability of a bad cube across \(V\) has been taken. Exponentially large \(n\) causes no loss. For the fixed-depth estimate in YM-R285 take the cylinder limit at fixed \(k,b\), then \(b\to\infty\), then \(k\to\infty\), then send the moment parameter \(\gamma\downarrow0\). The limits in the long trial can be taken separately because its lower bound is scalar. Neither exact spatial tilings nor a nested sequence of spatial tori is needed.

### 4. Candidate stronger estimate for the pinned cube

Take \(k=b=\lfloor t^{1/9}\rfloor\), \(r\ge b^2\), \(\tau\in[t/2,t]\). The following estimate uses the same finite pressure comparison at a larger cube side.

For a spatial slice \(x\) on one cube let \(P_{\rm int}(x)\) be its internal magnetic price. For the Euclidean quaternion distance,
\[
  \min_g\sum_{e\ {\rm internal}} |(g\cdot x)_e-1|^2
                         \le 4 b^2 P_{\rm int}(x).                 \tag{A}
\]
To see this, average ordered-coordinate trees over all \(b^3\) possible roots \(z\). Move from the root to each vertex along coordinates 1, 2, 3 in order, with either sign. For a positive link in direction \(i\) based at \(x\), slide its appended step back through the \(j>i\) parts of this path until it merges with the \(i\) part, possibly by cancellation. At most \(2b\) swaps are used. The squared link distance in tree gauge is bounded by \(2b\) times the sum of squared face distances encountered. During the stage crossing direction \(j\), a face base has its coordinates below \(j\) equal to those of \(x\), its \(j\) coordinate on the corresponding interval, and its higher coordinates equal to the root's. For a prescribed \((i,j)\) face and fixed root there are at most \(b^{4-j}\) possible starting links, and none unless the last \(3-j\) root coordinates agree with that face. Averaging roots gives multiplicity at most \(b\). Each squared face distance is twice its price. This proves (A).

Fix a prescribed start \(y\). If the good event \(\tau(E+M)\le A b^4\) is empty the tail suffices. Otherwise one witness on it has a slice with \(\tau P_{\rm int}\le A b^3\), because the time weights sum to \(b\). Apply (A) there. Moving that rotation back to the start costs at most \(2b\tau E\) for the square of the distance between the two arrays by Cauchy–Schwarz in time. Consequently a minimizing rotation at the prescribed start satisfies
\(\sum_e\tau|(g\cdot y)_e-1|^2\le C_A b^5\).
Fix one such minimizing rotation for this start before integrating. The witness was used only to bound the minimum. There is no path-dependent change of variables. The same time comparison from the fixed start gives for every good path in these coordinates
\[
  \max_{0\le j\le b}\ \sum_e\tau|x_{j,e}-1|^2\le C_A b^5 .
\]
All links lie near identity since \(b^5/\tau=O(b^{-4})\). In the Cayley coordinates scaled by \(\sqrt\tau\) one obtains
\[
 \max_{j,e}|a_{j,e}|^2\le C_A b^5,\qquad
 \sum_{j,e}|a_{j,e}|^2\le C_A b^6,\qquad
 \sum_{j,e}|a_{j,e}|^4\le C_A b^{11}.
\]
The square sum of first-order quaternion errors over all faces is bounded by \(C\tau^{-1}\sum|a_{j,e}|^4\) by bounded incidence. The exact array \(\sqrt\tau(U_f-1)\) has weighted norm at most \(\sqrt{2A}b^2\). Comparing its square with the linear one gives
\[
 \tau(E+M)\ge\tfrac12\|\mathrm{curl}\ a\|_w^2
            -C_A b^4\left(b^{7/2}/\sqrt\tau+b^7/\tau\right).
\]
The loss is \(O_A(b^3)\) at this choice of \(b\). Section 3 now gives, uniformly in all pins,
\[
 \frac1{Vb}\log\frac{\|T_\tau^b1\|_\infty}{j_0(\tau)^{3Vb}}
          \le-\mathcal D+C/b .
\]
The long lower estimate also has error \(O(1/b)\) since \(r\ge b^2\) and \(b^9\le t<(b+1)^9\). In YM-R286 (10) the two determinants cancel to this precision. The one-link contribution is \(3\log(j_0((1-\gamma)t)/j_0(t))=(9/2)\log(1/(1-\gamma))+O(1/t)\). Jensen at \(\gamma=b^{-1/2}\) gives in both laws
\[
                 \mathbb E[tS_{0:b}]/(Vb)\le 9/2+C b^{-1/2}.       \tag{B}
\]
These estimates also cover the original smaller \(b=\lfloor t^{1/12}\rfloor\) with \(r\ge b^2\).

### 5. Actual slab weights and improved local estimates

The spatial repetition step needs the spin variables kept until the spatial slabs have been assembled. For each joined seam use the exact identity
\[
 k_s(x,w_i y w_j^{-1})=k_s(w_i,xw_jy^{-1}).
\]
Right translation by \(w_j y^{-1}\), then symmetry, proves it. Each plane carries the transverse Wilson links, including ordinary time links, and one spin per site and seam in the joined law. In the separate law it carries a distinct spin for every boundary factor. With crossing links fixed to identity, the spin crossings are positive heat kernels. Restoring them acts on the far spin by \(w\mapsto g w h^{-1}\) for a joined seam or \(w\mapsto gw\) for a separate end. The transverse Wilson link variables receive their ordinary endpoint rotations. The crossing group has precisely one Haar variable per spatial crossing link at each ordinary time and arm. That variable acts simultaneously on all its incident transverse variables and spins. Averaging once gives the site projection commuting with the identity-crossing tensor kernel. Treating its occurrences as independent Haar factors would be incorrect.

An internal magnetic face in the slicing plane gets the same slab-assigned fraction as its opposite face. A temporal face based at a transverse edge gets the same fractions from the two incident cubes in this slab at either end. Every cube incident to a crossing term is in that slab. The first and last half magnetic portions of \(S_{0:k}\) are softened with these same assignments, leaving any further incident step unchanged. Thus the two internal multipliers are identical for each slab, even when neighboring slab patterns differ. The transverse spin interactions admit identical half weights. This verifies the positive slab composition used in YM-R285 (14) and YM-R286 (11).

A useful extension of (11) is immediate. For any subset \(D\) of spatial cubes, soften each member by the fraction \(1/2\) on the chosen arm's first \(k\) steps and leave other cubes unchanged. Let \(M_c\) be the assigned price sum of YM-R286, excluding \(t\). Repeating the three cube coordinates successively by Schatten Hölder gives
\[
 \mathbb E\exp\!\left(\frac t2\sum_{c\in D} M_c\right)
     \le\left(\mathbb E e^{tS_{0:k}/2}\right)^{|D|/V}
     \le e^{Ck|D|},\qquad k=1,b .                                   \tag{C}
\]
Each final constant pattern occurs with the fraction of cubes of that type. The last bound follows by (10), dropping magnetic prices in the numerator and using the long lower estimate. All constants here are uniform for \(q=2,4,6\) and \(s\ge s_0\).

In the two patches use YM-R286's original Haar coordinates and choose ordered paths with time **last**. A spatial footprint \(F\) is one spatial face through all layers, or one spatial edge with all its mixed faces. Put \(T_F=\sum_{f\in F}t p_f\). A single incident cube covers the entire footprint with coefficient at least \(1/4\) in \(M_c\). By (C) and integration of the exponential tail,
\[
       \|T_F\|_{L^a}\le C_a b,\qquad
       \|t p_{f,0}\|_{L^a}\le C_a
\]
for fixed finite \(a\ge1\). The second bound uses \(k=1\). The spatial links in the common frame at the bottom differ from identity by a sum of at most \(2b\) initial face distances. All hatted time links are exactly identity. The successive hatted values of a spatial link therefore differ by distances equal to those of its mixed faces. For each spatial edge \(e\),
\[
 L_e=\max_{0\le j\le b}\sqrt t\,|\widehat U_{e,j}-1|,
 \qquad
 L_e\le \sqrt t\,|\widehat U_{e,0}-1|+\sqrt{2b T_{F(e)}},
 \qquad \|L_e\|_{L^a}\le C_a b .                                    \tag{D}
\]
This controls the maximum in time before taking moments.

For the remainder of this calculation keep YM-R286's weighted relative curl, direct-sum patches, right inverse and notation \(X,G,\Pi,P,\xi\). The test links have all incident faces in the patch with their actual coefficients. Top magnetic faces at depth \(b\) have zero tested curl, so assigning them a half in the patch norm is consistent with the actual full magnetic coefficient there. The number of independent color coordinates after the zero-time-component reduction is \(9b(b-1)(b-2)^2\). Summing the mixed curl from the vanishing top spatial field gives \(\|z\|_2\le C b\) for a unit range test \(h=dz\). The estimates (13)–(15) hold with
\[
                    e_b=C b^4/\sqrt t=O(b^{-1/2}) .                 \tag{E}
\]
Here are the counts that change.

* The face expansion uses (D) on at most four links per face. The \(L^2\) size of \(\xi_f\) is \(O(b^2/\sqrt t)\), yielding \(O(b^4/\sqrt t)\) for the norm of the full error.
* In \(t^{-1/2}\partial X-d\) there are \(O(b^4)\) direct incidences of size \(O_a(b/\sqrt t)\). The \(O(b^5)\) possible path incidences cost \(O_a(\sqrt b/\sqrt t)\) each, since their commutator contains the face deviation. Thus the Frobenius norm costs \(O_a(b^3/\sqrt t)\). Testing by \(z\) costs a further \(Cb\). The second deterministic test in this derivative estimate can be **any** weighted face vector of bounded norm. Only the differentiating direction needs the right inverse.
* The direct action derivative error per incidence in the scaled score is bounded by \(C\sqrt{t p_f}\,B_F/\sqrt t\), where \(B_F\) is the sum of the \(L_e\)'s for the bounded number of spatial edges of this footprint. Conjugating the face by its frame contributes zero to its price derivative. By bounded degree the square of the error's link-vector norm is at most \(C t^{-1}\sum_F B_F^2 T_F\). Its \(L^{a/2}\) norm for \(a\ge2\) is at most \(C_a b^6/t\), since there are \(O(b^3)\) footprints, \(\|B_F\|_{2a}\le C_a b\) and \(\|T_F\|_a\le C_a b\). The seam derivative adds at most \(Cb^{3/2}/\sqrt t\) to the vector norm. Pairing with \(z\) proves the claimed score error.

No frame is chosen as a function of another arm. The frame path to the tail excludes the varied link. These are divergence-free columns in the original Haar variables even though some hatted links are identically one.

By the quadratic moment recursion of YM-R286, all fixed moments of tested \(G\)'s remain bounded. Combining its second-moment identity with (B), the rank count and (E) gives
\[
 \mathbb E\|PX\|_w^2+\mathbb E\|u\|_w^2\le C b^4 b^{-1/2},
          \qquad u=P d_B a,\qquad PX=u+P\xi .
\]
The reflected harmonic bound of YM-R286, (18), is deterministic with the same margins for every magnetic face in a central subcube of the bottom layer. The boundary half weight gives \(\|\Pi(\delta_i/w_i)\|_w^2=1+O(b^{-4})\) there by its projection comparison (20). In particular for the residual \(R_i=X_i-G_i\) on these scalar coordinates,
\[
 \mathbb E\max_i |R_i|^2\le
 C b^{-4}\mathbb E\|u\|_w^2+C\mathbb E\|\xi\|_w^2\le C b^{-1/2}.       \tag{F}
\]
The same single pair of patches is used throughout the maximum. There is no sum of \(b^3\) separate pointwise error estimates.

### 6. Candidate improvement in the matched fourth moment

For central scalar coordinates \(i,j\) on different arms use \(h_i=\Pi(\delta_i/w_i)\), \(G_i=\langle X,h_i\rangle_w\). Write the second patch with primes. Integration by parts using (E) gives
\[
 \begin{aligned}
 \mathbb E\,G_i X_i (X'_j)^2
          &=\|h_i\|_w^2\,\mathbb E (X'_j)^2+O(e_b),\\
 \mathbb E\,G_i^2 (X'_j)^2
          &=\|h_i\|_w^2\,\mathbb E (X'_j)^2+O(e_b).
 \end{aligned}
\]
Indeed the differentiated first-patch factors in the two tests have leading derivatives \(\langle h_i,\delta_i/w_i\rangle_w=\|h_i\|_w^2\) and \(\|h_i\|_w^2\), respectively. The derivative on \(X'_j\) vanishes identically. The joined seam is already included in the scaled score error. All moments needed by Hölder are bounded by the first-layer and projected estimates. Use \(X_i^2=2G_i X_i-G_i^2+R_i^2\) to conclude
\[
 \mathbb E X_i^2 (X'_j)^2
       =\|h_i\|_w^2\,\mathbb E (X'_j)^2
              +\mathbb E R_i^2 (X'_j)^2+O(e_b).
\]
The same two identities on the second patch with the weight one, together with (F), give \(\mathbb E(X'_j)^2=1+O(b^{-1/2})\). This step avoids paying an error linear in \(\|R_i\|_2\).

Choose \(N\asymp b^3\) central magnetic faces of one orientation at matching positions across the seam. Sum over all color pairs and average over these positions. The original products \(|X_f|^2|X'_f|^2\) have the same expectation by simultaneous spatial translation of the two-arm law and invariance of the norms under changes of frame. No such invariance is needed for \(G\) or \(R\) in a patch. The averaged residual is at most
\[
 \mathbb E[D_* A_*],\qquad
 D_*=\max_{f}|R_f|^2,\qquad
 A_*=N^{-1}\sum_{f}|X'_f|^2 .
\]
Here the norms include three colors. By (F), \(\mathbb E D_*\le C b^{-1/2}\), and \(\|D_*\|_2\le C\sqrt N\) by summing the bounded fourth moments. Choose the adjacent cube on the positive side of each second-patch face. These are distinct for a fixed orientation. Since \(|X'_f|^2\le2t p_f'\), (C) at \(k=1\) yields
\[
                 \mathbb E e^{N A_*/16}\le e^{C N}.
\]
For a sufficiently large absolute \(B\), integrating the resulting tail gives \(\mathbb E[A_*^2\mathbf1_{A_*>B}]\le C'e^{-cN}\). Split at \(B\) and apply Cauchy–Schwarz on the upper event. Thus \(\mathbb E[D_*A_*]=O(b^{-1/2})\) with no independence premise.

It follows that \(\mathbb E |X_f|^2|X'_f|^2=9+O(b^{-1/2})\) for any matched face. The first-layer moment bounds and \(|X_f|^2=2t p_f-t p_f^2\) give in either law
\[
                \mathbb E[t p_f\,t p_f']=9/4+O(b^{-1/2}).
\]
Using the seam expansion input of YM-R286 Section 8 and the two-law comparison now gives the candidate estimate
\[
 \left|\log Z_q(s)-q\log J_s-27q\alpha_s\right|
    \le C\left[\alpha_s(t^{-1/18}+e^{-3s})+V Q^n\right],
 \qquad q=2,4,6,\quad s\ge s_0,\quad
 r\ge \lfloor t^{1/9}\rfloor^2
\]
for sufficiently large \(t\). The larger depth requires the displayed larger lower bound on \(r\) for this formulation. Keeping the original depth instead gives \(t^{-1/24}\) under the original size condition by the same reasoning.

On \(t\asymp\log M,\ m=LM\) at any one fixed multiplier, all the size conditions hold eventually. The upper estimate tends to zero uniformly when \(0\le\alpha_s\le a(t)=o(t^{1/18})\), because \(e^{-3s}=(\alpha_s t^2/V)^{1/4}\) and \(VQ^n\le n^3 2^{-n}\). The same \(r,t,n,s\) must be used in the three traces so their common linear term cancels. This condition supplies an interval of late heat times only. It allows no conclusion at zero heat time, no uncontrolled transfer of bounds between different meshes and no physical mass-gap inference.

## Not done / not checked

GAP: no absolute estimate of the correction for fixed stochastic smoothing of the spatial joins as the volume grows, and no control of the unsmoothed ring. These join times concern the free spatial link heat. The full interacting field dynamics is a separate problem.

## Resume here

Check whether a common term survives for all intermediate join laws. For a fixed-time comparison it is necessary to cancel the higher connected terms as well, with a rate measured against spatial volume.
