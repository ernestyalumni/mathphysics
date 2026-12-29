# YM-SEED71qvzxoh. Wilson weighted counts at every fixed polynomial width

## Result

Use the four-dimensional isotropic periodic Wilson law, probability Haar on each SU(2) link, price \(1-\operatorname{Re}U_f\) per face and coupling t. Let \(g(N)\) be log partition on four integer periods N of volume W, and \(p_\infty(t)\) the limiting pressure. For three spatial periods B with volume \(V_B\), write \(T_B\) for the positive site-gauge-projected transfer and put
\[
 U_B=T_B/\|T_B\|,\qquad z_B(h)=\log\operatorname{Tr}U_B^h,\qquad
 K(h;B)=2z_B(h)-z_B(2h).
\]
All traces include multiplicities. The two times use identical t and B.

**Conjectured**, conditional on the paper **Source-claims** below. Fix any real \(\alpha\ge .60\) and set
\[
 L=\log t,\qquad b=\lfloor t^\alpha\rfloor,\qquad s_b=2\lceil3b/4\rceil .
\]
For sufficiently large t, simultaneously,
\[
 \boxed{\begin{aligned}
 0\le z_B(h)\le K(h;B)&\le C_\alpha L V_B/b^3
                                     &&(h,B_i\ge s_b),\\
 0\le g(N)/W-p_\infty(t)&\le C_\alpha L/b^4
                                     &&(N_i\ge s_b).
 \end{aligned}}                                                     \tag{1}
\]
There is no upper bound on the periods. Constants and onset may depend on the fixed exponent. At \(B_i=2m,\ \log m\asymp t\) the sufficient log rank at exponentially small absolute tail, and the corresponding finite algorithm's log work apart from input factors, are \(O_A(V_B/(\log m)^A)\) for **every fixed** \(A>0\). Section 6 specifies the accuracy.

**Evidence and scope.** Use capital suffixes for the SEED71qvzx notes. The main input is OG (1), including OF and all the cited assumptions on the chart, formal expansion, and error estimates. For ordinary probability we use SEED71qvzxd §1, R351 §§1–7, NB, NE, MA appendix (A5)–(A6) and ND. The information inputs are NF §§4–6, NK §§3–5 and R388 and R398, with the scales checked here. We use the finite algorithm SEED71qvzx for the last assertion only. The dependencies are paper hypotheses. In particular the iteration below is conditional on the signed cancellations and true marginal estimates in OF and OG.

~~~sh
git ls-tree -r --name-only fda1eccf6 docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-(R(351|388|398)-|SEED71qvzx(-|d-|ma-|n[bdefk]-|o[fg]-))'
~~~

### 1. Widths and fixed-angle comparisons

Start at exponents \(.10,.30,.45,.60\), then increase in steps of at most .20 to the chosen exponent. This is a finite list with fixed positive increments. Use b for the current width and \(\alpha\) for its exponent also at the three preliminary steps. We prove (1) at every step, together with coverage below. The proof uses (1) only at the preceding width.

On \(b\le N_i\le2b\) put \(\lambda=t^{-1/2},\ d=1/b,\ \theta=d/\lambda\), and let \(D_{\rm lat}\) denote the positive scalar Laplacian. A subscript L on an estimate permits fixed powers of L. We use the product chart
\[
 U_{x,j}=g_x e^{v_{x,j}} e^{a_j}g_{x+j}^{-1}
\]
after any one of the sixteen wrapping sign changes. Pin \(g_0=1\). The imaginary v is co-closed and mean zero. Use the angle domain of R351 (1) with collinear cone \(\mathcal C\).

For \(\alpha<.5\), take \(\|v\|_\infty<\epsilon d\) only. At fixed a the scaled Hessian in \(v/\lambda\) of \(tS_a-\log J_a\) is comparable to \(D_{\rm lat}\) on this convex domain by R351 (2), since \(\lambda^2=o(d^2)\). The mean vanishes by translation. For \(\alpha\ge.60\) use OG with \(D_*=2\alpha,\ \Delta=1/12,\ \tau=1/20\), the fixed bands there and the sharp maximum chord frequency. In unscaled variables take
\[
 \|v_{[q,s)}\|_\infty<\lambda s L^{12}
 \quad\text{at every band},\qquad
 \|v_{<r}\|_\infty<\epsilon d,\qquad r=\theta\lambda^\tau .
\]
All bands include their lower endpoint only. We use OG (4) with at least two field slots. A single projected field vanishes by translation and field-independent constants drop out. The inverse estimate in OF §7 is \(R^{-2}\) at zero angle and zero field. All its uses are coefficient estimates at the origin. For the sharp switch with \(4R\ge8\) start from zero covariance at 8, since \(1_{\rho_\infty\ge R}\) then has support only at radii comparable with R or is empty. In this case
\[
 b\|v_{<r}\|_\infty+\sum_{q,s}q^{-1}\|v_{[q,s)}\|_\infty
                     \le\epsilon+O_\alpha(\lambda^{1-\Delta}L^{12}).
\]
This is the small parameter of NK §3 for injectivity and the bounded inverse. In the high pairing at threshold q both site frequencies below \(q/3\) give zero. Sum the estimates of that proof over the fixed number of bands. Thus at either type of width one sign image has mass at most one under the unselected change of variables. Use NK (4), including the pinned conjugation shear and the angular columns, at both types of width.

For each band let F denote the negative log integral over strictly higher bands in the product domain. Use scaled variables \(v/\lambda\). With hi the current band and lo the remaining lower ones we have
\[
 F''\succeq c_0D_{\rm lat}-\epsilon_0 q^2 I,\qquad
 \|D_{\rm lat}^{-1/2}P_{\rm hi} F''P_{\rm lo}\|\le Cq                  \tag{2}
\]
by OG, with arbitrarily small fixed \(\epsilon_0\) at sufficiently large t. The last scaled marginal has Hessian comparable to \(D_{\rm lat}\), just as at the preliminary widths. All these comparisons are before representative selection.

### 2. The reference potential and angles

At width b we will have coverage of the original law, simultaneously for every aspect in \([b,2b]^4\) in the sense of uniform probability bounds. Except on a set of probability \(O_P(t^{-P})\), for any fixed P, some sign image meets the following inner constraints,
\[
 \max_i N_i|a_i|\le .54\pi,\qquad b\,{\rm dist}(a,\mathcal C)\le t^{-\delta},
 \qquad\text{all transverse cutoffs satisfied at half size}.           \tag{3}
\]
Here \(\delta>0\) may shrink at successive steps and can be chosen independently of P. In particular \(b^2\chi\lesssim t^{-\delta}\) for \(\chi=\max_{ij}|A_iA_j-A_jA_i|,\ A_i=e^{a_i}\), by comparison to a collinear tuple. We explain how to improve the angular price on the reference cube \((2b)^4\), assuming (3).

In the unselected fixed-angle law take
\[
                 Y=d_1 D_{\rm lat}^{-1}v,\qquad v=d_1^*Y ,
\]
where \(d_1\) is the exterior difference on links. The second equality uses both slice constraints. Each conditional centered entry of Y from a given band has a sub-Gaussian variance proxy bounded by
\[
          C\lambda^2 W^{-1}\sum_{p\ne0}\rho(p)^{-4}
                          \le C'\lambda^2 L ,
\]
where \(\rho^2\) is the scalar Laplace symbol. This follows by the convex-domain Hessian bound in the Laplace metric, including under a linear tilt. Entries of v have proxy \(C\lambda^2\) by the inverse-square sum. Both arguments apply to the last soft marginal.

At a band \([q,s)\), OG (1) bounds the conditional mean of the unscaled field divided by q by \(O_L(\lambda^{2-3\Delta})\). The order-minus-one operator on that band has maximum-norm cost \(O_L(1/q)\), by smooth dyadic kernels followed by the sharp projections as in ND §5. Thus the mean contribution to Y is \(o(\lambda)\). The final mean vanishes by translation. Also the v proxy through frequency s is \(C\lambda^2s^2\), by the restricted inverse-square sum. This gives superpolynomial half-cutoff tails, using \(r/\theta=\lambda^\tau\) for the soft law, or \(b\lambda\ll1\) when there are no bands.

A union bound and integration against the angular masses in each of sixteen sign images now give
\[
      \|Y\|_\infty+\|v\|_\infty\le C_P\lambda L                      \tag{4}
\]
for the witnesses in (3), with arbitrary polynomial confidence. Indeed the event that *some* unselected image violates (4) is already bounded this way. We have used the fixed-angle laws before imposing (3).

On \((2b)^4\) the reflected comparison NE now improves the commutator to \(\chi\lesssim_L\lambda/b^2\) with arbitrary polynomial confidence. We give the small-width amendment explicitly. Write D for b as in NB and NE, \(\chi_*\) for the preliminary bound on both local witnesses, and X for the current interior maximum of the gradient of their ordered relative gauge. Keep
\[
  \|E_0\|_\infty\lesssim_L\lambda/D+(\lambda+D\chi_*)X
\]
in NB (6). The mixed cost \(\lambda D\chi_*\) is at most \(C\lambda/D\), and removing the factor on the gradient costs the displayed coefficient. The product-rule costs are unchanged. Freezing the gauge and applying the finite-frequency test gives NB (8)–(9) with coefficient \(\lambda+D^2\chi_*\), which absorbs the extra term.

Start even at \(X\le2\) and use n nested buffers with \(n\min(1/2,\delta)>\alpha+1/2\) and one extra buffer for NB (10). This yields the needed interior accuracy \(\lambda/D^2\) up to logarithms. In the dyadic descent to the plane at scale H, the angular error before freezing is \(O(D\chi_*)\). With the same number of buffers the gradient is \(O_L(\lambda/H+D\chi_*)\), and direct use of the link equation suffices for bounded H. Thus the summed variation is \(O_L(\lambda+D^2\chi_*)=o(1)\). This proves NE (5)–(7) at the smaller widths too.

In particular, condition on tangential links on the two separating site planes. The readings in the two reflected halves use the same local rule and are conditionally iid. On the event of a global witness, large readings compared in the common boundary frame cannot lie in the same one of the six signed largest-coordinate cells by NE (8)–(9). Indeed their unit directions are each within .35 of opposite vectors, so their sum has norm at most .70. Agreement in a signed largest coordinate forces a sum of norm at least \(2/\sqrt3\). Cauchy therefore bounds the large-reading probability by \(\sqrt{6\Pr(\text{no witness})}\). For a large global commutator its reading is large. Start with twice the required failure exponent, increasing constants for the finite union. This uses the actual conditional Wilson law.

### 3. Starting and transferring coverage

For \(\alpha=.10\), the one-face exponential estimate of SEED71qvzxd §1 and a union bound give maximum face chord \(\eta\le C_P\lambda\sqrt L\) at arbitrary polynomial confidence. In the deterministic grids of R351 §1, tile the lifted rectangles by elementary faces, paying the sum of their chords by conjugation and telescoping. Thus
\[
          \gamma\le Cb\eta,\qquad E_Q\le C R_k\eta,\qquad
                       \Gamma\le C b\eta .
\]
Here \(\gamma\) is the scaled handle commutator and \(R_k=2b/2^k\). In particular \(b\Gamma\ll1\). Choose the wrapping signs there.

The interpolation and continuation of R351 §§2,4 give normalized fifth norm \([v]_5\le C b\eta\), and angular displacement \(O(b\eta)\) from the signed handles up to common conjugation. Therefore
\[
 b\|v\|_\infty\le C b^{2+4/5}\eta,\qquad
 b\,{\rm dist}(a,\mathcal C)\le C b\sqrt\eta+C b^2\eta .
\]
Both decrease by powers. The starting angles times their periods are at most \(.53\pi\) before the change. This proves (3) at the first width.

For a subsequent step put \(D=\lfloor t^{\alpha_0}\rfloor\) at the preceding exponent and \(n=\lceil128b/D\rceil\). We use the already established (1) at D and §2 there. Test on a lifted closed D-cube the existence of the representation ND (1) with \(X=\lambda/D^2\), potential size at most \(C_P\lambda L\) and residual \(O_L(\lambda/D)\). Use closed bounds and compact projection. The reference \((2D)^4\) supplies this with any prescribed polynomial confidence. The sign change restricts to a site change on the cube. A reversed edge conjugates the reversed cochain by the inverse constant, costing \(O_L(\lambda/D)\), so the same test applies to reflected placements.

The pressure estimate at D bounds the loss of MA appendix (A5)–(A6) by \(C_pL\) per box for all periods in \([2D,4D]\), increasing \(C_p\) to include the dimensional constants. In particular a reference failure u transfers with bound \(e^{C_pL} u^{1/16}\). Use \(u\le t^{-16P'}\) with \(P'>P+C_p+4(\alpha-\alpha_0)+2\). Union over \(n^4\) placements. The new placement has no dependence on the pressure estimate at b.

For ND the parameters are now
\[
 \delta_{\rm ND}=2\lambda/D,\quad \eta_{\rm ND}=2\lambda,\quad
 \omega=2n\lambda/D,\qquad n^2\eta_{\rm ND}+b\omega
                  =O(t^{2(\alpha-\alpha_0)-1/2})=O(t^{-.10}).
\]
The direct alignment ND §§2–4 gives the angle cap in (3) and a power saving for the distance to the cone. Indeed the squared scaled distance at the coarse frame costs \(O_L(n^2\eta_{\rm ND})\) by the handle estimate, and the subsequent scaled angular displacements cost \(O_L(n^2\eta_{\rm ND}+b\omega)\). ND (2),(12) give
\[
       \|v\|_\infty\le C\lambda L+O_L(\omega),\qquad
       \|P_{<s}v\|_\infty\le C\lambda L^5 s+O_L(\omega)
                       \quad(d\ll s\ll1).
\]
At the preliminary widths \(b\lambda\ll1\), so the full maximum suffices. At all later steps each upper band endpoint s is at least \(\theta\), hence \(\lambda s\ge d\). The difference of the two projections, using the full maximum at the top, costs less than \(\lambda s L^{12}/2\). At the last soft cutoff \(b\lambda r=\lambda^\tau\ll1\). This proves (3) on the same original field at every step once §§4–5 have renewed the previous pressure.

The quantifiers allow this induction. For a given width, anchor its pressure constant by proving (3) with one sufficiently large fixed exponent in §4. Subsequent requests for stronger coverage at that width rerun the bounds from the preceding width with that earlier pressure constant fixed. They change neither the chart domain nor the already established pressure bound. For a fixed final exponent this is a finite induction.

### 4. Information on the full ring

Let J be a finite label with positive priors \(\pi_j\) and smooth positive gauge-invariant likelihoods \(f_j\) of mean one under the ordinary Wilson law \(\mu\), with \(\sum_j\pi_j f_j=1\). Define \(\bar E=\sum_j\pi_j\int|d_U\sqrt{f_j}|^2d\mu\) in the round link metrics. We claim
\[
             I(J:U)\le C[L+(b/s)^4]+C_E(s^2/t)\bar E ,
                                     \qquad 1\le s\le b.              \tag{5}
\]
Here s denotes the terminal observation radius.

Use NF §§4–6. Starting at b, decrease u by halves down to s, shortening the last step. At each new radius read the orthonormal coordinates of unscaled v strictly below \(1/u\), with fresh independent Gaussian noise of variance \(u^2/t\). The total dimension is \(O((b/s)^4)\). At b the spectral minimum suffices without any reading.

For \(1/u\) in \([q,s')\) at a band \([q,s')\), integrate all bands above it, obtaining F in (2). At an exact upper boundary use the band beginning there. No reading uses an integrated band. The current precision and (2) give Hessian at least \(ct/u^2\) in unscaled variables, since modes not covered by the precision are at least \(1/u\). At \(1/u<r\) or with no bands use the final soft law and the same argument.

Restore the integrated bands in order from low to high. At each restoration with lower endpoint q the conditional Hessian dominates \(ctD_{\rm lat}\) on that band. The mixed estimate in (2) gives a centered log moment generating function with variance proxy \(Ct q^2\) for the potential derivative along each unit lower direction. This follows by the conditional logarithmic Sobolev inequality in the Laplace metric. In differentiating \((E_{\rm hi}g^2)^{1/2}\), entropy duality bounds the covariance term
by \(C(E_{\rm hi}|\nabla_{\rm hi}g|^2)^{1/2}\), uniformly over those directions. Since \(1/q\le u\) at every restoration, the entropy chain rule gives the full logarithmic Sobolev constant \(Cu^2/t\) through a fixed number of restorations.

Now use the successive sine and cosine selection amplitudes in NF §5, with transitions between (3) and the full domain. Take \(P>6\alpha+4\). Fallback has probability \(O(t^{-P})\). The transverse cutoff derivatives, insensitive to simultaneous conjugation, cost at most \(C b^2\) by NK (4) because the unscaled transition widths are at least a constant times \(1/b\). Each is supported on the tail beyond half a cutoff. The angular derivatives cost \(O(b/\sqrt W)=O(1/b)\). Integrating in the unselected images gives total derivative energy \(O(b^{-2}+b^4t^{-P})=O(b^{-2})\).

Record the sign and the twelve angles binned at side \(t^{-B_0}\), \(B_0>5\alpha+2\), or the fallback symbol. Record entropy is \(O(L)\). Every relevant angle bin is inside the angular domain with \(Wt^{-2B_0}=o(1/t)\) and potential oscillation bounded by \(CW(t+b)t^{-B_0}=o(1)\) by NK (4). Thus the product comparison with potential frozen at the bin center gives NF (15) including the angular gradient, uniformly in all histories.

For clarity the comparison law within a retained record e is the unselected image restricted to its bin and normalized. The actual conditional law has relative density at most \(1/p_e\) there, where \(p_e\) is the probability of e. The full list of readings thus costs at most \(-\log p_e\) in relative entropy by data processing. By NF §6 the squared prediction errors after noise normalization have a comparison exponential moment bounded by the exponential of a constant times total dimension, using successive conditioning and the factor-two step ratio.
 The entropy inequality charges that dimension and record entropy once for the history. For the last conditional comparison NF §6 gives the energy cost \(C(s^2/t)(\bar E+b^{-2})\), since the derivative is taken at fixed site frames. Fallback costs \(O(t^{-1}(\bar E+b^{-2})+W(t+L)t^{-P})\). This proves (5), including the contribution of the failed placements.

### 5. Renewal and extension

Take \(B_i\in[b,2b]\). Fix
\[
 \rho=3/4,\quad J_*>1+4\alpha,\quad J_0=\lceil J_* L/|\log\rho|\rceil,
                 \qquad \ell>\max(4,2J_*/\alpha).
\]
Starting at \(h_0=s_b\), for \(0\le j<J_0\) take
\[
 k_j=\lfloor (1-\rho^{1/\ell}) b\rho^{j/\ell}/8\rfloor,\qquad
                     h_{j+1}=h_j-2k_j .
\]
Then all times are even in \([b,2b]\), since \(\sum 2k_j\le b/4\). The smallest step is at least \(ct^{\alpha/2}\). Use R388 (2) and R398 §1 at the actual ring of length \(h_j\) with \(s=k_j/\sqrt{1440\sinh(2) C_E}\), increasing \(C_E\) to at least one. By data processing (5) bounds its slice information and gives
\[
              z_B(h_j)\le \rho z_B(h_{j+1})+C[L+(b/k_j)^4].
\]
The weighted fourth powers sum to a constant by \(\sum_j\rho^{(1-4/\ell)j}<\infty\). The weighted terminal bound by face prices is \(O(t^{1+4\alpha-J_*})=o(1)\). Hence \(z_B(s_b)\le C_\alpha L\).

Apply R398 §2, with \(p_0=s_b^{-3}\log\|T_{(s_b,s_b,s_b)}\|\). The difference \(g-p_0 W\) is separately convex and nonincreasing above the corner. The ring bound and symmetry give bounds \(-C_\alpha L,C_\alpha L\) on \([s_b,2b]^4\). Extend the lower one by secants, multiplying the possible deficit from the upper one by at most \((N_i-s_b)/(2b-s_b)\) in each extended direction. This costs \(O_\alpha(LV_B/b^3)\) at both \(s_b,2s_b\) for arbitrary \(B_i\ge s_b\). The extensive part cancels in K. Monotonicity of K in h follows from convexity of z and \(z_B\le K\) from the decrease of z. The same secants and decreasing pressure per site give \(0\le p_0-p_\infty\le C_\alpha L/b^4\) and the pressure assertion in (1). Only the intermediate times in the renewal require evenness.

Together §§1–5 first prove (3), (5), (1) at .10. Equations (3), (1) at any completed width give (3) at the next. This closes the induction without using a width above the one under consideration.

### 6. Count and work

For the claimed thermal application take \(B_i=2m,\ \log m\asymp t\). Put \(h=s_b,\ F=z_B(h)\), and list all energies \(E_i=-m\log\lambda_i(U_B)\) in increasing order starting at \(E_1=0\), padding by infinities if necessary. Directly,
\[
 \log\#\{i:E_i\le a\}\le F+ah/m,\qquad
 \sum_{i>D_1}e^{-E_i}
       \le e^F\left(e^F/(D_1+1)\right)^{m/h-1}.                     \tag{6}
\]
The first bound holds for \(a\ge0\). For the second, each omitted \(e^{-h E_i/m}\) is bounded by the indicated average by sorting.

Let \(v_0=\lceil100tV_B\rceil\). Take \(D_1\) to be the rounded-up exponential of \((mF+hv_0\log2)/(m-h)\). The omitted absolute weight is at most \(2^{-v_0}\), and the sufficient log rank is \(O_\alpha(V_B L t^{-3\alpha})\). In particular the sorted first \(D_1\) give K with error at most \(2^{1-v_0}\) since the missing contributions to the two logs lie in \([0,2^{-v_0}]\).

For rational t choose a fixed integer \(G>1+4\alpha\) and \(b_{\rm alg}=\lceil t^G\rceil\) in SEED71qvzx (1)–(2), at precision \(2^{-v_0}\). Apart from polynomial factors the bit cost and the matrix side have log bounded by the sum of
\[
       O(t^{G+1}m^2),\quad O_\alpha(V_B L t^{-3\alpha}),\quad
                       O_\alpha(V_B t^{1+\alpha-G}).
\]
The algorithm uses no prior value of F. Given A, choose \(\alpha>\max(.60,A/3)\) before taking t large. This gives cost
\[
        {\rm poly}(m,\operatorname{bits}(t))
                          \exp\!\left[O_A(V_B/(\log m)^A)\right].
\]

**GAP.** For \(S_m=\sum_{i>1}e^{-E_i}\) the analytic assertion is
\[
 0\le\frac{\log(1+S_m)}{V_B}\le\frac{K(m;B)}{V_B}
                           =O_A((\log m)^{-A})\qquad(A>0\ \text{fixed}).
\]
The absolute retained sum remains uncontrolled at the small constant needed for a thermal seed. In particular one cannot choose a growing A in this proof to infer \(K(m;B)<.061\). There is no physical threshold or continuum gap conclusion.
