Referee report by Kimi K3.1 Pro (hosted model), December 24, 2026 (UTC). Prompt: referee-prompt.txt, the text as committed in 5fde9145. Unedited.

The core argument is sound for the Wilson action. The main repairs concern arbitrary finite-range actions and the iteration in Corollary 2.

1. **Formula (1): correct, with one necessary convention.**  
   Gauge invariance is preserved by every \(K_l\): if \(G\) is a gauge transformation, changing the integration variable on \(l\) by \(u=g_xvg_y^{-1}\) and using equivariance of the conditional law gives
   \[
   (K_lh)(GU)=(K_lh)(U).
   \]
   Thus every \(Q^sh\) is gauge invariant as a function of **all** links, held and free. Consequently a pure-gauge tangent vector has zero derivative on every future \(Q^sh\), so gauge directions may be subtracted at any time.

   After such a subtraction, \(d\) can indeed be nonzero on held links. Those components must be retained in later transport calculations and in the sum defining \(A_H\), even though the held link values are not refreshed. If \(A_H\) summed only over free \(l'\), Step 1 would miss terms involving \(\operatorname{grad}_{l'}f\) on held links.

2. **Step 1: correct.**  
   The tangent space of \(S^3\) is three-dimensional, and for fixed \(w\),
   \[
   \mathbb E_v|\langle w,v\rangle|
   =|w|\,\mathbb E|\cos\Theta|=\frac{|w|}{2}.
   \]
   Taking absolute values and expectations in (1), then summing over initial links, gives
   \[
   \sum_{l\in F}\mathbb E_m|\operatorname{grad}_lQ^tf|
   \le 2\sum_{l'}\sup|\operatorname{grad}_{l'}f|\,a_{l'}(t).
   \]
   If \(N\) is the total number of links and \(N_F=|F|\), then directly from the definitions
   \[
   A_H=\frac1{N_F}\sum_{l'}a_{l'},\qquad
   \frac1N\sum_{l'}a_{l'}=\frac{N_F}{N}A_H\le A_H .
   \]
   On the even torus, translations by two units give \(2^4\cdot4=64\) equal link classes. Since \(m,H\) and the schedule are invariant, \(a_{l'}\) is constant on each class; nonnegativity therefore yields \(a_{l'}\le64A_H\). The resulting constant is exactly
   \[
   2\cdot64=128.
   \]
   Conditional redraws also preserve \(m\), so thermal starts remain \(m\)-distributed.

3. **Step 2: correct for the Wilson action; repair needed for a general action.**  
   The algebraic telescoping is
   \[
   Qh-h=\sum_jK_{l_1}\cdots K_{l_{j-1}}(K_{l_j}-1)h .
   \]
   Each \(K_l\) is a conditional expectation, hence an \(L^1(m)\)-contraction. Conditioned on the other links,
   \[
   \mathbb E_\pi|h-\pi h|\le c_\pi\,\mathbb E_\pi|\operatorname{grad}_lh|,
   \]
   which is precisely the required one-site estimate.

   For \(\pi_K(du)\propto e^{\langle u,K\rangle}\,du\), put \(B=|K|\le6\beta\). Its density \(p_K\) relative to Haar measure satisfies
   \[
   e^{-2B}\le p_K\le e^{2B},
   \]
   so comparison with the Haar \(L^1\)-Poincaré inequality gives a uniform constant, for example of the form \(c(\beta)\le 2c_{\rm Haar}e^{4B}\). There is no logarithmic-Sobolev or log-concavity assumption hidden here.

   For a general smooth finite-range action, the same argument works using the uniform oscillation bounds for its one-site conditional densities, but the constant is \(c(S)\), not automatically \(c(\beta)\).

4. **Step 3: correct, with the finite-range locality clarification.**  
   Each \(K_l\) is the orthogonal projection onto functions independent of \(l\). Hence the intersection of the ranges over \(l\in F\) consists of functions depending only on \(H\); strict positivity rules out dependence on null directions. Von Neumann–Halperin therefore identifies the \(L^2\)-limit as \(\mathbb E[f\mid H]\). The Step-2 estimates make \(Q^tf\) Cauchy in \(L^1\), so the limits agree, and
   \[
   \mathbb E_m|\mathbb E[f\mid H]-Q^tf|
   \le \frac{128\,c\,C}{1-e^{-k}}\,N(f)e^{-kt}.
   \]
   Thus the tail-sum constant is present and depends only on \(C,k\), and the one-site constant.

   For Wilson theory, a nontrivial \(K_l\) adds only staple/plaquette neighbours. For a general action, “sharing a plaquette” must be replaced by “belonging to the conditional interaction neighbourhood.” Taking \(r\) to be the support-propagation radius of one complete sweep gives \(\operatorname{supp}Q^tf\subset B(A,rt)\).

5. **Step 4: correct. No gauge invariance of \(g\) is needed.**  
   For \(l\in F\), \(H\) is contained in the conditioning \(\sigma\)-algebra of \(K_l\). Therefore \(K_l\) remains self-adjoint in \(L^2(m(\,\cdot\mid H))\). If \(l\notin A'\), then \(K_lg=g\).

   While peeling off the factors of \(Q^t\), a factor with \(l\in A'\) cannot act nontrivially: before it acts, the current support is still contained in \(B(A,rt)\), which is disjoint from \(A'\). All nontrivial factors can therefore be moved past \(g\), giving
   \[
   \mathbb E[(Q^tf)g\mid H]=\mathbb E[fg\mid H].
   \]
   The displayed covariance identity and then (b) follow immediately. Boundedness and measurability of \(g\) suffice.

6. **Corollary 1: correct for the observables covered by the theorem.**  
   With \(H=\varnothing\), (b) is an ordinary covariance estimate. For large \(d=d(A,A')\), choose the greatest integer \(t_d\) with \(rt_d<d\). Then \(t_d=d/r+O(1)\), so
   \[
   |\operatorname{Cov}_m(f,g)|
   \le C''N(f)\sup|g|\,e^{-(k/r)d},
   \]
   with \(C''\) independent of the volume. This covers smooth local gauge-invariant \(f\) and bounded local \(g\), hence the usual smooth local gauge-invariant pairs. “All” nonsmooth observables would require an additional approximation statement.

   A uniform bound over starts implies the thermal-start mean hypothesis, but the argument does not assert the converse. The present proof genuinely uses the estimate at all times when summing Step 2; a single-time thermal mean bound is not shown to be iterable.

7. **Corollary 2: correct identity and one-step reduction; the iteration needs stated repairs.**  
   With \(g_j=\mathbb E[g\mid H_j]\), the tower property gives \(f_{j+1}=\mathbb E[f_j\mid H_{j+1}]\), and similarly for \(g_j\). Iterating total covariance therefore proves exactly
   \[
   \operatorname{Cov}(f,g)
   =\sum_{j<n}\mathbb E\operatorname{Cov}(f_j,g_j\mid H_{j+1})
   +\operatorname{Cov}(f_n,g_n).
   \]
   The hypothesis for \(H_1\) controls only the \(j=0\) term. In particular, for \(n=1\),
   \[
   \operatorname{Cov}(f,g)
   =\operatorname{Cov}(f_1,g_1)+O(e^{-(k/r)d}),
   \]
   which is the stated reduction to the held-link law.

   For a chain, one must assume the corresponding volume-uniform hypotheses at **every** later step and control the localization/constants of \(f_j,g_j\). Part (a) does give bounded \(rt\)-local approximants \(Q^tf\) to \(f_1\), with \(L^1\)-error \(O(e^{-kt})\), and similarly for \(g_1\) when \(g\) satisfies the same smoothness hypothesis. These are local functions on the full configuration space. If “clustering of the coarse law” is available only for strictly local functions **of the held links alone**, the existence of such held-measurable local approximants does not follow and must be added or proved. Thus the last sentence is a valid strategy, not a consequence of the \(H_1\) hypothesis alone.

8. **Hypotheses and generality.**  
   The assertion that \(C'\) depends only on \(C,k,\beta\) is **wrong as stated for an arbitrary smooth finite-range action**: the proof also uses its one-site conditional-density bounds, so one must write \(C'(C,k,S)\), or impose a uniform bound on those densities in terms of \(\beta\). The Wilson calculation supplies precisely such a bound.

   Smoothness of \(f\) is stronger than necessary; a Lipschitz assumption with finite \(N(f)\) suffices. Translation-by-two invariance is used only for the volume-independent class count. The result is a transport/disagreement-propagation version of the general principle that relaxation of a block Glauber sampler implies spatial mixing; I would not attach a more specific name without the cited YM-GLUE statements.
