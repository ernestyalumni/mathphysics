# YM-R157d. Four Gaussian cuts for the full thermal contrast

## Result

On the same even short period, spatial section and coupling as
[YM-R157c](YM-R157c-swap-score.md), the full thermal contrast is an
exact integral of squared differences of predictions in four
Gaussian crossing readings. The ordinary joined Wilson ring supplies
the evaluation law. Removing tree-angle coordinates is exact after
gauge fixing. Omitting radii has a finite affinity cost \(C|E|/\beta\)
for any deterministic set \(E\); binning them reduces that price.
The remaining angular comparison includes the full physical-scale
dependence.

**Evidence.** Paper deductions from the positive Gaussian transfer
factor, ordinary distinct-face softening and Gaussian differentiation.
The full contrast adaptation and radius bounds were derived in the
gauntlet. No simulation or formal replay.

## 1. Two pairings and the ordinary joined ring

Use [YM-R552v §2](YM-R552v-seam-response.md), which writes the Wilson
transfer as \(T=\mathcal F^*\mathcal F\), and let
\(\mathcal S=\mathcal F\mathcal F^*\) on the Gaussian crossing space.
They have the same nonzero spectrum. At a crossing with transport
\(U\), sample a fresh Haar site frame \(g\), put \(g'=gU\) in the
convention of that note, and use the signal \(J=gX+g'Y\).
The output at precision \(\beta\) is \(\sqrt\beta J+G\), where each
link-quaternion block has fresh standard Gaussian noise.
The latent field remains an ordinary Wilson field.

Let \(r=m/2\) and \(A=\mathcal S^r\). Call \(P\) the four readings of
two independent short rings with pairs \((1,2),(3,4)\), \(Q\) the
other pairing \((1,4),(3,2)\), and \(R\) the ordinary joined ring
with four equally spaced cuts in order \(1,2,3,4\).
With product Gaussian reference the densities are
\[
 p=(A_{12}A_{34})^2/Z_m^2,\quad q=(A_{14}A_{32})^2/Z_m^2,\quad
 r_{\rm dens}=A_{12}A_{23}A_{34}A_{41}/Z_{2m}.
\]
The arc across \(r\) steps is
\(\mathcal F T^{r-1}\mathcal F^*=\mathcal S^r\).
Hence \(r_{\rm dens}=e^{K_m}\sqrt{pq}\).
The joined law is invariant under exchanging the pairings, giving
\[
                  D(R\Vert P)=D(R\Vert Q)=K_m .                 \tag{1}
\]
This adapts the R552v Gaussian length-difference identity to the
full collision. The endpoint affinity itself has precedent in YM-R13.

For any coordinatewise nondecreasing, piecewise smooth reveal of individual precisions \(u_i\) from zero
to \(\beta\), use the same latent signals at the issued coupling.
Let \(m_{D,i}=\mathbb E_D[J_i\mid Y_{\mathbf u}]\) be the predictions
under \(D=P,Q,R\) at a common reading. In (2) and its derivative
calculation the partial output densities are relative to Lebesgue measure.
Then
\[
 K_m=\tfrac12\sum_i\int
       \mathbb E_{R_{\mathbf u}}|m_{R,i}-m_{P,i}|^2\,du_i,\qquad
 1-e^{-K_m}=\tfrac18\sum_i\int
       \int\sqrt{p_{\mathbf u}q_{\mathbf u}}\,
             |m_{P,i}(y)-m_{Q,i}(y)|^2\,dy\,du_i .                \tag{2}
\]
For a varying block of amplitude \(c=\sqrt{u_i}\), each density
has derivative \(-\operatorname{div}_i(p\,m_{P,i})\), or its
corresponding expression under \(Q,R\), and spatial log gradient
\(c m_{P,i}-y_i\). Integration by parts gives the relative entropy
derivative \(c\,\mathbb E_R|m_{R,i}-m_{P,i}|^2\) and the affinity
derivative \(-c/4\) times the second inner integral in (2).
Bounded signals and Gaussian tails justify the steps. The partial
reading is also a common Gaussian degradation of the full reading.
Conditional Cauchy–Schwarz gives
\(\sqrt{p_{\mathbf u}q_{\mathbf u}}\ge e^{-K_m}r_{{\rm dens},\mathbf u}\).
No geometric-mean identity is assumed at intermediate precisions.

For one block in a short pair, the \(P\)-prediction depends only on
that pair. Projecting the \(R\)-prediction onto those observations
splits the first squared error orthogonally under the joined law.
The two terms integrate to the terms in
\[
 K_m=I_R((1,2);(3,4))+2D(R_{12}\Vert P_{12}),\qquad
 D(R_{12}\Vert P_{12})\le\log(Z_m Z_{3m}/Z_{2m}^2).               \tag{3}
\]
The equality also follows by the conditional KL chain rule.
For the inequality the \(R_{12}\) arc lengths are \(r,3r\), and
R552v §3 bounds their one-sided KL by its second length difference.
All three traces use the same spatial section and coupling.
Under simultaneous reveal, averaging the first integral in (2)
over the \(12(2m)^3\) link blocks gives a reciprocal-volume target
for a constant thermal bound.

## 2. What a common coarsening costs

Adjoin any common Markov readout \(z\) of the full experiment, write
bars for its marginals and let
\(L_{\rm miss}(z)=-\log\operatorname{Aff}(P(\cdot\mid z),Q(\cdot\mid z))\)
for the actual completions. Disintegrating \(e^{-K_m}R=\sqrt{PQ}\)
gives
\[
 e^{-K_m}\bar r=e^{-L_{\rm miss}}\sqrt{\bar p\bar q},\qquad
 K_m=-\log\operatorname{Aff}(\bar P,\bar Q)+
                         \log\mathbb E_{\bar R}e^{L_{\rm miss}} . \tag{4}
\]
The KL from \(\bar R\) to the normalized geometric mean of
\(\bar P,\bar Q\) is exactly
\(\log\mathbb E_{\bar R}e^{L_{\rm miss}}-\mathbb E_{\bar R}L_{\rm miss}\).
A small ordinary conditional mean does not upper bound the
exponential term.

At each cut the fresh Haar frames and isotropic noise make all
three laws invariant under independent output site gauges.
In polar coordinates each link has a probability Haar angle under
the reference. Tree fixing the angles while keeping every radius
and the transformed chord angles leaves the same product Haar
fiber in all three laws. The KL and affinity comparisons are
unchanged. This leaves \(2(2m)^3+1\) angular quaternions per cut.
Simply zeroing a tree of Gaussian noises does not implement the
same operation.

## 3. A finite price for radii

For \(\beta\ge1\), retain every direction and omit only the radii
at a deterministic set of blocks \(E\). Then
\[
           0\le\operatorname{Aff}(\bar P,\bar Q)-e^{-K_m}
                         \le C|E|/\beta .                       \tag{5}
\]
To prove it, condition on the latent signal \(J\) and the noisy
direction \(\xi\). The conditional radius on \(s>0\) has density
proportional to \(s^3\exp(-s^2/2+a s)\), \(a=\sqrt\beta J\cdot\xi\).
Use the common reference of this family at \(a_*=2\sqrt\beta\).
The variance of the family on any interval is at most one.
Indeed if \(V(s)=s^2/2-as-3\log s\), then \(V''\ge1\), so
\(\operatorname{Cov}(s,V'(s))\ge\operatorname{Var}(s)\) by taking
two independent copies. Integration by parts gives the covariance
at most one, since the boundary term with \(s-\mathbb E s\)
has nonnegative sign before subtraction. Finite interval endpoints,
zero and infinity all have this sign or zero limit. The KL to the
reference is therefore at most \((a-a_*)^2/2\) by integrating the
second derivative of the log normalizer.

For the true signal at a crossing, \(|J|^2=4-2c_f\), with \(c_f\)
its ordinary Wilson face price. Distinct-face softening
(YM-R552ch and SEED41e (3), in the conventions of YM-R552v) gives
\(\mathbb E\exp(\beta c_f/2)\le 2^{3/2}\) and hence fixed moments \(\|\beta c_f\|_p\le C_p\). Thus
\(\|\sqrt\beta(|J|-2)\|_p\le C_p/\sqrt\beta\).
On \(|J|\ge1,\ |G|\le \sqrt\beta |J|/2\), normalization gives
\[
 \sqrt\beta |J|(1-\widehat J\cdot\xi)
                        \le C|G|^2/(\sqrt\beta |J|).
\]
The complements have exponentially small probability from the
face estimate and the Gaussian tail, and \(|a-a_*|\le4\sqrt\beta\).
This proves \(\|a-a_*\|_p\le C_p/\sqrt\beta\) at fixed \(p\),
in both actual short-ring pairings.

Given the latent signals and the retained observations, the
omitted radii have independent one-link densities of this form.
Conditional KL convexity to the product of their common
references, followed by conditional Jensen and the fourth-moment
bound, gives
\[
 \big\|D(P(\cdot\mid z)\Vert\nu_*^{\otimes E})\big\|_{L^2(\bar P)}
                           \le C|E|/\beta
\]
and the corresponding \(\bar Q\) estimate. Here the conditional
law is only that of the omitted radii. The affinity loss in (5)
is the integral against \(\sqrt{\bar p\bar q}\) of conditional
squared Hellinger distance in the convention \(1-\operatorname{Aff}\).
Its integrand is bounded by the two KLs to the common reference
by the Hellinger triangle inequality. Apply Cauchy–Schwarz under
\(\bar P\) and \(\bar Q\) separately, using that the other marginal
integrates to one. This uses no estimate of a conditional law at
histories drawn only from its opposite law.

If the radii in \(E\) are retained as bins of width at most \(w\)
in a window of radius \(L_0\) about \(2\sqrt\beta\), with two
additional tail bins, the same argument gives the sharper cost
\[
                 C|E|\big[w^2+\exp(-cL_0^2)\big]/\beta .         \tag{6}
\]
Use the reference restricted to the observed bins. On an ordinary
bin the radius variance is at most \(\min(1,w^2/4)\) for each
parameter in the entropy integral. On tail bins use the bound one.
The inequality
\(\big||\sqrt\beta J+G|-2\sqrt\beta\big|
 \le |G|+\sqrt\beta(2-|J|)\),
together with \((2-|J|)^2\le2c_f\), gives the Gaussian-form tail
\(C\exp(-cL_0^2)\). Hölder with the eighth-moment bound on
\(a-a_*\) controls its contribution to the \(L^2\) KL budget.

## Resume here

At logarithmically growing coupling, (5) is small if only \(o(\beta)\)
radii are omitted. It does not justify omitting all radii on a full
wall. With bins, (6) gives a controlled finite radial reading on
all four cuts using a sufficiently fine mesh and large window.
For a fixed error allowance and \(\beta=O(\log(2m))\), widths of order
\(\sqrt{\beta/(2m)^3}\) and a window of order \(\sqrt{\log(2m)}\), with
the appropriate absolute constants, suffice by (6).
If \(\delta_{\rm rad}\) is the bound in (6), then a lower bound
on the binned affinity of at least \(e^{-0.061}+\delta_{\rm rad}\)
suffices for the finite \(K_m\) threshold. The angular variables
and their collective prediction in (2) remain unpaid on the
matched Wilson family.
