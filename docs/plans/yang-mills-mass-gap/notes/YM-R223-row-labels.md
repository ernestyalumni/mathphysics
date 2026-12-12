# YM-R223 | Two binary labels for actual transfer rows

## Result

At fixed spatial size, the logarithm of a stationary Wilson transfer trace equals the order-\(1/2\) Rényi divergence in a reference experiment. The decrease of that logarithm is **half** this type of divergence in a separate branch experiment. The traces include all multiplicities. One experiment uses opposite slices of an ordinary periodic Wilson ring, and the other adds a stationary branch to that ring. Their label scores are bounded by one. An estimate on any chosen observation of the branch gives a sufficient lower bound on the decrease. Coarsening the reference experiment requires a separate reconstruction charge.

A second sufficient test uses only indicators of superlevel sets of the actual transfer rows. It allows finite threshold lists, missing thresholds, exceptional starting slices and a clipped tail, with explicit costs. The test contracts the logarithm of the entire trace up to an absolute error. At a stride of order one physical length, a bounded cost at a smaller reference width then suffices for six-percent hits. Neither the indicator test nor the reference bound is established on the physical Wilson sequence.

## Labels

**conjectured**. Paper calculation for independent review. The identities use stationarity, reversibility and positive semidefiniteness of the projected transfer. The ordinary square-root affinity, its behavior under observation, the layer representation of a positive function and the scalar Hölder bounds are elementary. This note uses no external theorem about long-distance mixing and makes no priority claim. No measurements or formal replay.

## Evidence

### 1. The two experiments

Use fundamental \(SU(2)\) on one fixed finite spatial torus at \(t>0\). Write \(P\) for the Markov ground transform of the positive gauge-projected transfer, \(\pi\) for its invariant probability and \(p_j(x,y)\) for the density of \(P^j(x,dy)\) against \(\pi(dy)\). It is continuous, real, symmetric and positive. \(P\) is positive semidefinite on \(L^2(\pi)\) and a contraction. Set \(S_j=\operatorname{Tr} P^j\), including the ground mode, so \(S_j\ge1\) and \(S_j\) is nonincreasing. All transitions and slices in a comparison are at the same spatial size and coupling. These conventions are R215 §§1, 4.

For \(r,h\ge1\) integers, set \(f_x(y)=p_r(x,y)\), \(M_x=\int f_x^2\,d\pi\), \(z=\log S_{2r}\), and \(z'=\log S_{2r+h}\). Then \(\int f_x\,d\pi=1\), \(\int M_x\,d\pi(x)=S_{2r}\). For probabilities \(V,W\) use the affinity \(\mathcal A(V,W)=\int\sqrt{dV\,dW}\) and the convention \(D_{1/2}=-2\log\mathcal A\).

- **Reference experiment.** With equal prior probability draw \((x,y)\) either from \(B=\pi\otimes\pi\) or from \(C_r\) with density \(f_x(y)^2/S_{2r}\) against \(B\). The law \(C_r\) is the joint law of opposite slices in a periodic Wilson ring of length \(2r\), since its two arcs supply \(p_r(x,y)\) and \(p_r(y,x)\). The endpoint ground factors in the change of measure cancel around the ring. Since \(f_x\ge0\) and \(\int f_x\,dB=1\),
  \[
       \mathcal A(C_r,B)=S_{2r}^{-1/2},\qquad D_{1/2}(C_r\|B)=z.
       \tag{1}
  \]
  Here \(B\) uses two independent **stationary** slices. Independent Haar slices have a different law.

- **Branch experiment.** Start from \(\lambda(dx,dy,dv)=\pi(dx)\pi(dy)P^h(y,dv)\). Take \(L\) and \(R\) to have densities \(f_x(y)^2/S_{2r}\) and \(f_x(v)^2/S_{2r}\) against \(\lambda\). Both are probabilities. The left draw is the ring pair followed by an ordinary stationary transition of \(h\) steps from \(y\). Reversibility gives the right draw by interchanging \(y,v\). Self-adjointness and composition give
  \[
       \mathcal A(L,R)=\frac{\int\langle f_x,P^h f_x\rangle_\pi\,\pi(dx)}
                             {S_{2r}}
                      =\frac{S_{2r+h}}{S_{2r}},
       \qquad z-z'=-\log\mathcal A(L,R).
       \tag{2}
  \]
  A computation using an ordinary finite-time open transition in place of the stationary \(P\) would need an additional comparison.

The branch uses the actual ground function \(\psi_0\). With slice Haar reference and physical transfer \(T\) of largest eigenvalue \(\lambda_0\), one has
\[
 \pi(dx)=\psi_0(x)^2 dx,\qquad
 f_x(y)=\frac{T^r(x,y)}{\lambda_0^r\psi_0(x)\psi_0(y)},\qquad
 P^h(y,dv)=\frac{T^h(y,v)\psi_0(v)}{\lambda_0^h\psi_0(y)}\,dv .
\]
The cancellation in \(C_r\) does not apply to the independent stationary draws in \(B\) or the branch law in (2). In particular a raw path of length \(h\) with free far end is not this branch. These formulas are statements in probability, with no claim of an efficient way to draw exact samples.

For any fair experiment let \(m=(V+W)/2\) and \(w=(dV-dW)/(dV+dW)\). Then \(|w|\le1\), and \(\mathcal A=E_m\sqrt{1-w^2}\). After an observation \(U\) drawn with the same channel under both labels, the score is \(E_m[w\mid U]\). Concavity gives \(\mathcal A_{\rm full}\le\mathcal A_U\). In (2) this yields \(z-z'\ge E_m[(E_m[w\mid U])^2]/2\). In particular any bounded antisymmetric \(\phi(x,y,v)=-\phi(x,v,y)\) of nonzero second moment gives
\[
                  z-z'\ge\frac{(E_L\phi)^2}{2E_L\phi^2}.
 \tag{3}
\]
Indeed \(E_m(w\phi)=E_L\phi\) and \(E_m\phi^2=E_L\phi^2\). A prescribed statistic can be used without evaluating a row likelihood ratio. The bound (3) is suitable for small decrements. The unlinearized affinity in (2) retains decrements larger than one.

Coarsening (1) gives a lower estimate of \(z\). When an upper estimate is needed, let \(V_U,W_U\) be the coarse laws from \(V=C_r,W=B\), set \(A_U=\mathcal A(V_U,W_U)\), and use the probability \(d\sigma=\sqrt{dV_U\,dW_U}/A_U\). For coarse cells including their common randomness, disintegration gives
\[
 \mathcal A(V,W)=A_U\int \mathcal A(V(\cdot\mid U=u),W(\cdot\mid U=u))\,d\sigma(u).
 \tag{4}
\]
For a stochastic observation apply this to the joint laws of the input and its observation. Their full affinity equals the original one because the conditional observation kernel is common. If the mean fiber loss \(1-\mathcal A\) is at most \(\tau<1\) under \(\sigma\), then
\[
 z\le z_{\rm up}:=D_{1/2}(V_U\|W_U)-2\log(1-\tau).
\]
The overlap weight \(\sigma\) matters. For any \(0<d<1\), the sufficient inequality
\[
       -\log\mathcal A(L_{\rm obs},R_{\rm obs})
                        \ge (1-d)(z_{\rm up}-\varepsilon)
\]
therefore gives \(z'\le d z+(1-d)\varepsilon\). The observation on the branch side can differ from the one used in (4). The uncoarsened identities themselves restate the trace ratio. Only a bound for a specified observation, a reconstruction estimate or an independent estimate for the threshold sets below adds a physical input.

### 2. A test on actual row level sets

Fix \(1<p<2\). For each required \(r\), \(\pi\)-almost every anchor \(x\), and the thresholds \(u\ge0\) in the chosen test, put \(A_x(u)=\{y:f_x(y)>u\}\), \(a_x(u)=\pi(A_x(u))\). Test the joint probability of the same set at two stationary slices at separation \(h\),
\[
 \langle\mathbf1_{A_x(u)},P^h\mathbf1_{A_x(u)}\rangle_\pi
                 \le e^\eta a_x(u)^{2/p},\qquad \eta\ge0 .
 \tag{5}
\]
The shape of a level set can depend on \(r,x\), and its ordering in the second variable depends on the division by \(\psi_0(y)\). The masses, thresholds and tail charges below all use the normalized rows. Replacing them by raw transfer kernels would need a new argument. The assertion needs two-time transition estimates and can be difficult for nonlocal gauge-invariant sets. It avoids an optimization over path tilts, arbitrary spatial test functions or arbitrary sets.

Define \(\|g\|_{h}=\langle g,P^h g\rangle_\pi^{1/2}\). This seminorm satisfies the triangle inequality by spectral positivity and is bounded by \(\|g\|_2\). For positive functions it is monotone under pointwise domination because \(P^h\) has a nonnegative kernel. These two positivity properties have separate uses. With all thresholds good, the layer representation of \(f_x\) and (5) give
\[
 \|f_x\|_h \le e^{\eta/2}\int_0^\infty a_x(u)^{1/p}\,du
 \le e^{\eta/2} C_p M_x^{(p-1)/p},\qquad
 C_p=(2-p)^{-1/p}2^{-(p-1)/p}.
 \tag{6}
\]
For the constant, \(\int a_x=1\) and \(\int u a_x=M_x/2\). Weighted Hölder gives for \(\lambda>0\)
\[
 \int a_x^{1/p}\le(1+\lambda M_x/2)^{1/p}
        \left(\frac{p-1}{(2-p)\lambda}\right)^{(p-1)/p}.
\]
Use \(\lambda=2(p-1)/[(2-p)M_x]\) to obtain (6). Importantly \(C_p\to1\) as \(p\downarrow1\).

Write \(\theta=2(p-1)/p\), so \(0<\theta<1\). Squaring (6), integrating in \(x\), using the trace identity in (2) and concavity of \(s^\theta\) yields
\[
                  z'\le\theta z+\eta+2\log C_p.                    \tag{7}
\]
The hypotheses of an \(L^p\to L^{p'}\) transfer estimate imply (5) by taking both tests equal to the indicator. R215 (1) would in particular imply it for \(\eta=0\) at a stride satisfying \(\ell/h\le p-1\). R217 (3) would suffice for \(h\ge b(2-p)/[2(p-1)]\) under its longer-block assumptions. The derivation of (7) needs (5) only for actual rows and admits the exceptions in §3. No converse from (5) to unrestricted hypercontractivity is asserted.

### 3. Clipping and exceptional charges

One may clip the row at \(R_x\ge0\). Let \(E_x\subset[0,R_x]\) be the thresholds where (5) has not been established. Write \(B_x(u)=\|\mathbf1_{A_x(u)}\|_h\), and set
\[
 e_x=\|(f_x-R_x)_+\|_h+
           \int_{E_x}[B_x(u)-e^{\eta/2}a_x(u)^{1/p}]_+\,du .
 \tag{8}
\]
This makes sense for any measurable cutoffs and exceptions. Since \(B_x(u)\le\sqrt{a_x(u)}\), the latter integrand has a bound using just the size of the set. The layer argument gives \(\|f_x\|_h\le e^{\eta/2}C_p M_x^{\theta/2}+e_x\). Minkowski on the anchors and concavity therefore give
\[
 z'\le\theta z+2\log(e^{\eta/2}C_p+\zeta)
 \quad\text{if}\quad
 \|e_x\|_{L^2(\pi(dx))}\le\zeta S_{2r}^{\theta/2}.
 \tag{9}
\]
The absolute bound \(\|e_x\|_2\le\zeta\) also suffices. The tail can always be charged by \(\|(f_x-R_x)_+\|_2\), which uses no root of a Markov kernel in a sampling prescription. An entire exceptional anchor may be charged by taking \(R_x=0\). For anchor set \(E\), the elementary square cost in that case is \(\int_E M_x\,d\pi=S_{2r}\,C_r\{x\in E\}\). Thus its size under \(\pi\) alone gives no bound of the required type.

There is a finite threshold version. Choose \(u_0>0\), step \(1+s>1\), levels \(u_j=u_0(1+s)^j\) for \(0\le j\le J\), \(R=u_J\), and widths \(\Delta_j=u_{j+1}-u_j\). Test (5) for \(1\le j<J\) and define \(e_x\) by replacing the integral in (8) by the sum of the excesses times \(\Delta_j\) at the unverified levels among \(1\le j<J\), and taking this \(R\). For \(J\ge1\), the positive function \(u_0+\sum_{j<J}\Delta_j\mathbf1_{f_x>u_j}+(f_x-R)_+\) dominates \(f_x\). The first interval can always be charged by \(\Delta_0\), since \(B_x(u_0)\le1\). For \(j\ge1\), monotonicity of the tail gives
\[
 \Delta_j a_x(u_j)^{1/p}
 \le(1+s)\int_{u_{j-1}}^{u_j}a_x(u)^{1/p}\,du .
\]
Consequently
\[
 z'\le\theta z+2\log D_*,\qquad
 D_*=(1+s)e^{\eta/2}C_p+(1+s)u_0+\zeta                         \tag{10}
\]
under the exceptional charge in (9). No bound on \(\sup f_x\) is required. If the selected finite cutoff misses a large part of the squared row after propagation, (8) makes that failure visible.

For definite constants choose \(p=65/64\) and \(0\le\eta,\zeta\le1/1024\), \(0<s,u_0\le1/1024\). Then \(\theta=2/65\). Since \(-\log(1-1/64)\le1/63\) and \(\log2\ge2/3\), \(\log C_p\le (64/65)(1/63-1/96)\le11/2016\). In (6) the scalar bound on \(\int a_x^{1/p}\) applied to the constant density one gives \(C_p\ge1\). Thus the first term in \(D_*\) is at least one. Using \(\log(1+x)\le x\) gives
\[
 \frac{2\log D_*}{1-\theta}
 \le \frac{130}{63}\left(\frac{11}{2016}
                   +\frac{7}{2048}+\frac1{1024^2}\right)<\frac1{50}.
 \tag{11}
\]
In this example the relative probability power in (5) is \(2/p=128/65\). The small absolute error floor requires a strong estimate for actual rare sets. A binary test function being bounded places no lower bound on the probability of its set.

### 4. Fixed physical width and failure modes

At common \(t\sim a_0\log M\), take \(m=LM\) even, spatial sides \(2m\), a smaller reference width \(u=b_0 M\), and \(2r_0=2\lceil u/2\rceil\). As in R215 (10), an absolute reference cost \(K_u\le B\) at sides \(2u\) yields \(\log S_{2r_0}\le (2L/b_0-1)^3 B\). For an even stride \(h\le H_*M\), \(H_*\) fixed, assume (10) with (11) at the required rows \(2r_j=2r_0+jh\) for \(0\le j<k=\lfloor(m-2r_0)/h\rfloor\). Then monotonicity and \(K_m=2\log S_m-\log S_{2m}\le2\log S_m\) yield
\[
            K_m\le 2\theta^k(2L/b_0-1)^3 B+2(1-\theta^k)/50 .
 \tag{12}
\]
For \(L\) sufficiently large, the geometric term is smaller than \(1/100\) on arbitrarily fine qualifying meshes at that fixed multiplier, since \(k\) grows at least linearly in \(L\) in the successive limits. This implies \(K_m<1/20<\log(53/50)\). The premise is simultaneous availability of the absolute reference bound and the specified tests at the same coupling and mesh for cofinally many meshes at each of arbitrarily large fixed multipliers. A single successful multiplier suffices for the conclusion. More generally, errors \(\delta_j\) added in (7), (9) or (10) contribute \(\sum_{j<k}\theta^{k-1-j}\delta_j\) to \(\log S_m\). This is the weighting for irregularly accurate strides.

The following explicit obstacle explains the exceptional measure in (8). On a two-state space take \(\pi(1)=v\downarrow0\), \(P=\lambda\,{\rm Id}+(1-\lambda)\Pi\), where \(\Pi f=\int f\,d\pi\), \(0<\lambda<1\). This reversible, strictly positive kernel has eigenvalues \(1,\lambda\) and \(f_1(1)=1+\lambda^r(v^{-1}-1)\). Directly
\[
 S_{2r}=1+\lambda^{2r},\qquad
       \int_{\{1\}}M_x\,d\pi(x)=v+\lambda^{2r}(1-v).
\]
For example take \(\lambda=e^{-1/M^2}\), \(r,h=O(M)\). The ordinary mass of the exceptional anchor vanishes, yet it contributes nearly one full unit to \(S_{2r}\), and both trace logarithms tend to \(\log2\). At the common anchor the only nontrivial superlevel set is the common singleton of mass \(1-v\). Its two-time probability is at most \(1-v\), so for every fixed \(\eta>0\) it satisfies (5) for sufficiently small \(v\). Thus testing all thresholds outside a set of vanishing **ordinary** anchor probability, even with a bounded absolute reference, can miss the whole failure of contraction. This is a Markov counterexample to a proposed inference. It makes no statement about an actual Wilson configuration.

## Not done / not checked

R181 and the formal conditional certificate R185 use a bounded posterior for a fair label in a different periodic cut experiment. Their variance and gradient condition implies a strip hit if the physical tests hold. R209 controls its exceptional posterior set by information on a screening pair. The charges here are the propagated row tail and a weighted sum of binary return excesses. R197 §6, (14), uses a small-support gradient form on whole stationary blocks to bound an auxiliary spectrum. R216 concerns separated relative entropies on one periodic ring. R218 §§2–4 gives a pressure test for a stationary family of Gaussian perturbations and hence an unrestricted transfer norm. The slice sets and two-time probabilities in (5) are different observables. These comparisons supply useful sufficient hypotheses and context. GAP: the physical return estimate for the specified row sets, the clipping charge, and the absolute reference cost at the required couplings remain open. The paper checks here establish no continuum mass gap.

## Resume here

Check whether a fixed family of computable gauge-invariant observations distinguishes the branch ordering, or bounds the two-slice return on the selected quantile sets. If projecting the reference labels, retain the overlap-weighted reconstruction error in (4). For a finite threshold list, record the cutoff and the exact tail or exceptional allowance together with the two-time binary probabilities.
