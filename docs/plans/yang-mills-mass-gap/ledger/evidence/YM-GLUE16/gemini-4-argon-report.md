Referee report by Gemini 4 Argon (hosted model), December 24, 2026 (UTC). Prompt: the setting of the note and section 3 as committed in 5fde9145, with eight questions. Unedited.

Here is the referee report on the note, addressing each of the eight points in order.

---

### 1. Formula (1), gauge subtraction, and held links
**Verdict: Correct (with a minor clarification on the order of operators).**

**Derivation:** 
Let $f_s = Q^{t-s} h$ be the function remaining to be evaluated after $s$ sweeps (or single-link steps). For a single link update $K_l$, let $U_{\neq l}$ be the configuration of all links except $l$. For a tangent vector $d$ on the configuration space, the chain rule and the defining property of the transport velocity $b_l(u; U_{\neq l}, d_{\neq l})$ give:
$$D_d(K_l f)(U) = \int_{S^3} \Big( \sum_{l' \neq l} \langle \nabla_{l'} f(u, U_{\neq l}), d_{l'} \rangle + \langle \nabla_l f(u, U_{\neq l}), b_l(u; U_{\neq l}, d_{\neq l}) \rangle \Big) \mu_l(du | U_{\neq l}).$$
Defining the updated tangent field $d'$ by $d'_l = b_l(u; U_{\neq l}, d_{\neq l})$ and $d'_{l'} = d_{l'}$ for $l' \neq l$, this says $D_d(K_l f)(U) = \mathbb{E}[D_{d'} f(U') | U_0 = U]$. Iterating this over all steps in $Q^t$ yields (1) by the tower property of conditional expectations.
*(Note: If $Q = K_{l_1} \cdots K_{l_N}$ is applied to $h$, $K_{l_N}$ acts first on $h$, while $K_{l_1}$ acts last—i.e., at the first step of the Markov chain forward in time. This standard reversal between functional composition and chronological update order should be kept in mind, though it does not affect the validity of the identity).*

**Gauge subtraction and held links:** 
Because the action is gauge-invariant and the Haar measure on $S^3$ is bi-invariant, $K_l$ preserves gauge invariance with respect to simultaneous gauge transformations of **all** links (both in $F$ and in $H$). By induction, if $h$ is gauge-invariant on $F \cup H$, then $f_s$ is also gauge-invariant on $F \cup H$ at any intermediate step $s$. 
Therefore, for any gauge direction $g(U_s)$ on the full lattice $F \cup H$, we have $D_{g(U_s)} f_s(U_s) = 0$ identically. Adding or subtracting $g(U_s)$ from $d(s)$ at step $s$ replaces $d(s)$ by $\tilde{d}(s) = d(s) - g(U_s)$, which leaves the directional derivative $D_{d(s)} f_s(U_s)$ unchanged. Even though this subtraction makes $\tilde{d}_{l'}(s) \neq 0$ on held links $l' \in H$, the forward evolution of $d$ remains well-defined: held links are simply never selected for redrawing (so $\tilde{d}_{l'}$ stays frozen unless altered by another gauge subtraction), and when a free link $l$ is updated, $b_l$ depends smoothly and linearly on the tangent vectors of all neighboring links in its staples, whether those neighbors are in $F$ or $H$. At time $t$, the sum in (1) runs over all $l' \in F \cup H$, and the identity remains exact.

---

### 2. Step 1: the factor 2, exchange of sums, 64 classes, invariance of $m$
**Verdict: Wrong (the class bound is off by a factor of $|F|/|L|$ and misses a link-direction symmetry assumption).**

**Derivation:**
1. **Factor of 2:** On the unit sphere $S^2 \subset \mathbb{R}^3$, using polar coordinates aligned with $w$, 
   $$\mathbb{E}_v |\langle w, v \rangle| = |w| \frac{1}{4\pi} \int_0^{2\pi} d\phi \int_0^\pi |\cos\theta| \sin\theta \, d\theta = \frac{|w|}{2}.$$
   Since $|\langle \nabla_l Q^t f(U), v \rangle| \le \mathbb{E}[\sum_{l'} |\nabla_{l'} f(U_t)| |d_{l'}(t)| \mid U_0=U]$, averaging over $v \in S^2$ and $U_0 \sim m$ gives
   $$\frac{1}{2} \mathbb{E}_m |\nabla_l Q^t f| \le \sum_{l'} (\sup |\nabla_{l'} f|) \mathbb{E}_{m, \text{noise}, v}[|d_{l'}(t)| \text{ started at } l].$$
   Multiplying by 2 and summing over $l \in F$ legitimately exchanges the finite sums to give $2 \sum_{l'} \sup |\nabla_{l'} f| a_{l'}(t)$.

2. **The relation between $\sum_{l'} a_{l'}(t)$ and $A_H(t)$:**
   By definition, $A_H(t)$ is the mean over a **uniform free link** $l \in F$:
   $$A_H(t) = \frac{1}{|F|} \sum_{l \in F} \sum_{l' \in L} \mathbb{E}[|d_{l'}(t)| \text{ started at } l] = \frac{1}{|F|} \sum_{l' \in L} a_{l'}(t),$$
   where $L = F \cup H$ is the set of all links. Thus, the mean of $a_{l'}(t)$ over all links $l' \in L$ is $\frac{|F|}{|L|} A_H(t) \le A_H(t)$, which is correct. However, if $l'$ varies over $M$ equivalence classes of equal size $|L|/M$, then a single class has size $|L|/M$, so:
   $$a_{l'}(t) \le \frac{M}{|L|} \sum_{l'' \in L} a_{l''}(t) = M \frac{|F|}{|L|} A_H(t) \le M A_H(t).$$
   So the bound by $M A_H(t)$ holds, **provided** the number of classes $M$ is at most 64.

3. **The count of 64 classes:**
   In 4 dimensions, a fundamental $2 \times 2 \times 2 \times 2$ hypercube contains $2^4 = 16$ sites, and at each site there are 4 link directions $\mu \in \{1,2,3,4\}$. Thus, under translations by two units alone, there are **$16 \times 4 = 64$ orbits of links**. 
   However, for $a_{l'}(t)$ to be equal for two links in the same orbit, they must be mapped to one another by a symmetry of $(m, H, \text{schedule}, \text{gauge subtraction})$. Translations by 2 units preserve $m$, $H$, and the half-step schedule, so $a_{l'}(t)$ is invariant on each of the 64 translation orbits! 
   *Wait:* Why did the text say "at most 64 classes"? Because $2^4 \times 4 = 64$ is the exact number of orbits under translations by 2 units! 
   **Catch:** If there are 64 orbits of equal size $|L|/64$, then $\sum_{l' \in \text{orbit}} a_{l'}(t) = \frac{|L|}{64} a_{l'}(t) \le \sum_{l'' \in L} a_{l''}(t) = |F| A_H(t) \le |L| A_H(t)$, which indeed gives $a_{l'}(t) \le 64 A_H(t)$ **provided the gauge subtraction policy is also invariant under translations by 2 units**. This requires stating that the rule for subtracting gauge directions is chosen to be invariant under translations by 2 units.

---

### 3. Step 2: telescoping sum, $L^1$ contraction, uniform $L^1$ Poincaré inequality
**Verdict: Correct (provided the action is standard Wilson, or $c(\beta)$ is redefined for general actions).**

**Derivation:**
1. **Telescoping:** For $Q = K_{l_1} \cdots K_{l_N}$, we have the algebraic identity
   $$Q - 1 = \sum_{j=1}^N K_{l_1} \cdots K_{l_{j-1}} (K_{l_j} - 1).$$
   Applying this to $h = Q^t f$: since each $K_l$ is a conditional expectation with respect to $m$, by Jensen's inequality $\mathbb{E}_m |K_l \phi| \le \mathbb{E}_m |\phi|$, so $K_l$ is a contraction on $L^1(m)$. Thus:
   $$\mathbb{E}_m |Q^{t+1} f - Q^t f| \le \sum_{j=1}^N \mathbb{E}_m |(K_{l_j} - 1) K_{l_{j+1}} \cdots K_{l_N} Q^t f|.$$
   **Error in Step 2:** Notice that inside $(K_{l_j} - 1)$, the function being acted upon is **not** $h = Q^t f$, but rather the partially updated function $K_{l_{j+1}} \cdots K_{l_N} Q^t f$! 
   Because the intermediate steps $K_{l_{j+1}} \cdots K_{l_N}$ have already been applied, the $L^1$ Poincaré inequality bounds $\mathbb{E}_m |(K_{l_j} - 1) K_{l_{j+1}} \cdots K_{l_N} Q^t f|$ by $c(\beta) \mathbb{E}_m |\nabla_{l_j} (K_{l_{j+1}} \cdots K_{l_N} Q^t f)|$, **not** $c(\beta) \mathbb{E}_m |\nabla_{l_j} Q^t f|$.
   **Repair:** Either:
   - Define $A_H(t)$ and Step 1 at the granularity of single-link updates (or half-steps, since links in the same half-step do not interact and commute), or
   - Bound the effect of the partial sweep $K_{l_{j+1}} \cdots K_{l_N}$ on the gradient: one single-link update $K_{l'}$ changes gradients by at most a bounded factor $C(\beta)$, and since each sweep has bounded degree (at most 8 half-steps), $\sum_{j=1}^N \mathbb{E}_m |\nabla_{l_j} K_{l_{j+1}} \cdots K_{l_N} h| \le C_1(\beta) \sum_{l \in F} \mathbb{E}_m |\nabla_l h|$.

2. **Uniform $L^1$ Poincaré inequality:** On $S^3$ with normalized Haar measure $\mu_0$, the standard $L^1$ Poincaré inequality holds: $\int |h - \int h d\mu_0| d\mu_0 \le c_0 \int |\nabla h| d\mu_0$. For the tilted measure $d\mu_K(u) = Z_K^{-1} e^{\langle u, K \rangle} d\mu_0(u)$ with $|K| \le 6\beta$, the Radon-Nikodym derivative with respect to $\mu_0$ is bounded above and below by $e^{\pm 6\beta}$ (or one can use the Bakry-Émery criterion / Cheeger inequality on compact manifolds with bounded potential perturbation). Hence a Poincaré constant $c(\beta) \le c_0 e^{12\beta}$ (or better via convex/perturbation arguments) exists uniformly for all $|K| \le 6\beta$. (Note: $|K| \le 6\beta$ holds for the Wilson plaquette action; for a general smooth finite-range action, $6\beta$ must be replaced by the supremum norm of the single-link staple derivative of the action).

---

### 4. Step 3: the limit, conditional expectation given $H$, and locality
**Verdict: Correct with a repair (the locality statement holds for the Wilson action with $r=8$, not a general finite-range action, and requires careful counting of half-steps).**

**Derivation:**
1. **Convergence and identification of the limit:** Each $K_l$ is the orthogonal projection in $L^2(m)$ onto the subspace $V_l$ of functions independent of link $l$. By the von Neumann–Halperin alternating projections theorem, for any finite product $Q = K_{l_1} \cdots K_{l_N}$, $Q^s f$ converges in $L^2(m)$ (and hence in $L^1(m)$) as $s \to \infty$ to the orthogonal projection onto $\bigcap_{l \in F} V_l$. Because $m$ has a strictly positive smooth density with respect to the product Haar measure on $\prod_{l \in L} S^3$, a function in $L^2(m)$ is invariant under coordinatewise expectations over every $l \in F$ if and only if it is almost everywhere a function of the variables in $H = L \setminus F$ alone. The orthogonal projection in $L^2(m)$ onto functions of $H$ is precisely $\mathbb{E}_m[\cdot \mid H]$. Summing the geometric series from Step 2 over $s \ge t$ gives $\sum_{s=t}^\infty e^{-ks} = \frac{1}{1 - e^{-k}} e^{-kt}$ (requiring $k > 0$), which absorbs into $C'$.

2. **Locality statement:** The text claims in Step 3: *"otherwise $K_l h$ depends on the links of $h$ and on links that share a plaquette with $l$"*.
   - First, this is only true for a **plaquette action** (like the Wilson action); in the *Setting*, the author assumed a general "smooth, gauge-invariant action of finite range". For a general finite-range action, $K_l h$ depends on all links within the interaction range $r_0$ of $l$.
   - Second, one sweep $Q$ consists of 8 consecutive half-steps. In each half-step, links that are updated do not share a plaquette, and each update expands the support of $h$ by the links sharing a plaquette with $l$ (say, distance 1 in the plaquette-sharing graph, or $\ell^1$/$\ell^\infty$ lattice distance). Over 8 sequential half-steps, the dependency cone can grow by up to 8 steps per sweep! This is consistent with the statement in the Setting that "$Q h$ depends only on links within distance $r$ of those of $h$", provided $r$ is defined as 8 times the single-step interaction range.

---

### 5. Step 4: moving operators onto $g$, conditionally on $H$
**Verdict: Wrong (the factors of $Q^t$ that do not act on $f$ are not adjacent to $f$, and $g$ is not invariant under $K_l$ for $l \in A'$).**

**Derivation / Counterexample:**
Let us trace $Q^t f$ carefully. In $Q^t = K_{i_1} K_{i_2} \cdots K_{i_M}$ (where $M = N t$), the operators closest to $f$ (on the right) act first, and the operators on the far left act last.
As $Q^t$ acts on $f$, the support of the function grows at each step, always staying within the light-cone $B(A, rt)$ of radius $rt$ around $A$. Since $rt < d(A, A')$, we have $B(A, rt) \cap A' = \emptyset$.

However, $Q^t$ contains $K_l$ for **all** $l \in F$, including $l \in A' \cap F$, interspersed throughout the product $K_{i_1} \cdots K_{i_M}$!
In the text's argument: *"The factors of $Q^t$ that act on $f$ in a nontrivial way are $K_l$ with $l$ free and outside $A'$. Each is a conditional expectation, self-adjoint also given $H$, and $K_l g = g$. So $\mathbb{E}[(Q^t f) g | H] = \mathbb{E}[f g | H]$..."*

If you try to move the leftmost operator $K_{i_1}$ in $\mathbb{E}[(K_{i_1} \cdots K_{i_M} f) g \mid H]$ onto $g$, what if $i_1 \in A'$? Then $K_{i_1} g \neq g$!
**How to repair it:** You must eliminate the factors $K_l$ with $l \notin B(A, rt)$ **before** moving the remaining operators onto $g$!
Specifically, work from right to left (from $f$ outward): at step $m$ (from the right), the function $h_{m-1} = K_{i_{m+1}} \cdots K_{i_M} f$ is supported entirely inside $B(A, rt)$. 
- If $i_m \notin B(A, rt)$ (in particular, if $i_m \in A'$), then $h_{m-1}$ does not depend on $i_m$, so **$K_{i_m} h_{m-1} = h_{m-1}$**, meaning we can simply **drop** $K_{i_m}$ from the product!
- Doing this inductively from right to left replaces $Q^t f$ by $\widetilde{Q}^t f$, where $\widetilde{Q}^t$ is the product of only those $K_l$ with $l \in F \cap B(A, rt)$.
- Now, every single operator $K_l$ appearing in $\widetilde{Q}^t$ has $l \in F \cap B(A, rt)$. Since $B(A, rt) \cap A' = \emptyset$, none of these $l$'s are in $A'$. Because $g$ is supported in $A'$, $g$ does not depend on any $l \in B(A, rt)$, so $K_l g = g$ for every factor in $\widetilde{Q}^t$.
- Furthermore, since $l \in F$ (so $l \notin H$), the sigma-algebra $\Sigma_{\neq l}$ contains $\Sigma_H$. By the tower property, for any bounded $\phi, \psi$,
  $$\mathbb{E}[(K_l \phi) \psi \mid H] = \mathbb{E}[\mathbb{E}[\phi \mid \Sigma_{\neq l}] \psi \mid H] = \mathbb{E}[\mathbb{E}[\phi \, \mathbb{E}[\psi \mid \Sigma_{\neq l}] \mid \Sigma_{\neq l}] \mid H] = \mathbb{E}[\phi (K_l \psi) \mid H].$$
  Thus $K_l$ is indeed self-adjoint with respect to $\mathbb{E}[\cdot \mid H]$. Moving the factors of $\widetilde{Q}^t$ one by one onto $g$ gives $\mathbb{E}[(Q^t f) g \mid H] = \mathbb{E}[(\widetilde{Q}^t f) g \mid H] = \mathbb{E}[f g \mid H]$.
- Note that **$g$ does not need to be gauge-invariant** for this step, because gauge invariance is only used in Step 1 on $f$.

Also, a minor detail in (b): to get $\text{Cov}(f, g \mid H)$ from $\mathbb{E}[(Q^t f - \mathbb{E}[f|H])g \mid H]$, one writes:
$$\text{Cov}(f, g \mid H) = \mathbb{E}[f g \mid H] - \mathbb{E}[f \mid H]\mathbb{E}[g \mid H] = \mathbb{E}[(Q^t f - \mathbb{E}[f \mid H]) g \mid H],$$
which is bounded in absolute value by $\sup |g| \, \mathbb{E}[|Q^t f - \mathbb{E}[f \mid H]| \mid H]$. Taking $\mathbb{E}_m$ and using the tower property $\mathbb{E}_m[\mathbb{E}[|Q^t f - \mathbb{E}[f \mid H]| \mid H]] = \mathbb{E}_m |Q^t f - \mathbb{E}[f \mid H]|$ gives (b) from (a).

---

### 6. Corollary 1 (no held links)
**Verdict: Correct with a minor repair (requires smoothness of one observable, or density, and $t = \lfloor (d(A,A')-1)/r \rfloor$).**

**Derivation:**
When $H = \emptyset$, $\mathbb{E}[f \mid H] = \mathbb{E}_m[f]$ and $\text{Cov}(f, g \mid H) = \text{Cov}_m(f, g)$ are deterministic constants. Theorem (b) gives:
$$|\text{Cov}_m(f, g)| \le C' N(f) (\sup |g|) e^{-kt} \quad \text{for all } t \text{ with } rt < d(A, A').$$
Choosing $t = \lceil d(A, A')/r \rceil - 1 \ge \frac{d(A, A')}{r} - 1$, we obtain
$$|\text{Cov}_m(f, g)| \le (C' e^k) N(f) (\sup |g|) e^{-\frac{k}{r} d(A, A')}.$$
Thus correlations decay at rate $k/r$ for all **smooth** local gauge-invariant observables $f$ and bounded local observables $g$ (and by density, all local observables have exponential clustering at rate $k/r$).

**Regarding the supremum over starts:**
In Dobrushin-type or path-coupling criteria (presumably "YM-GLUE4"), if one has a uniform contraction $\sup_{U_0, l, v} \mathbb{E}[\sum_{l'} |d_{l'}(T)|] \le \gamma < 1$ over **all** initial configurations $U_0$ at a single finite time $T$, the Markov property allows one to iterate the bound to get $\gamma^{\lfloor t/T \rfloor}$ for all $t$. When the supremum over $U_0$ is replaced by an average over $U_0 \sim m$ ("thermal starts"), submultiplicativity is lost because the tangent vector distribution at time $T$ is no longer uniform over $l, v$ and independent of $U_T$. Hence the hypothesis must be assumed for all $t \ge 0$, which is no longer a finite-time checkable condition. This explanation in the text is completely accurate.

---

### 7. Corollary 2 (a chain of steps)
**Verdict: Wrong (fatal obstacles in iterating the theorem: $f_1$ is neither strictly local nor known to have a controlled gradient $N(f_1)$).**

**Derivation / Counterexample:**
The identity $\text{Cov}(f, g) = \sum_{j < n} \mathbb{E}\text{Cov}(f_j, g_j \mid H_{j+1}) + \text{Cov}(f_n, g_n)$ is a valid application of the law of total covariance, provided $H_0 \supset H_1 \supset \cdots \supset H_n$ (so $\Sigma_{H_j}$ is a decreasing filtration of $\sigma$-algebras, and $\mathbb{E}[f_j \mid H_{j+1}] = \mathbb{E}[\mathbb{E}[f \mid H_j] \mid H_{j+1}] = f_{j+1}$).
However, there are **three major mathematical gaps** in claiming that "finitely many steps of this kind" yield a proof of a mass gap:

1. **Lack of strict locality of $f_1$ and $g_1$:**
   Theorem (b) requires $f$ and $g$ to be strictly supported in $A$ and $A'$ with $rt < d(A, A')$. At the second step ($j=1$), the functions are $f_1 = \mathbb{E}[f \mid H_1]$ and $g_1 = \mathbb{E}[g \mid H_1]$. In general, $f_1$ and $g_1$ depend on **all** links in $H_1$ across the entire torus!
   To apply Theorem (b) at step $j=1$, one has to replace $f_1$ and $g_1$ by their local approximations $\tilde{f}_1 = Q_1^{t_1} f$ and $\tilde{g}_1 = Q_1^{t_1} g$ from Theorem (a), which are supported in $B(A, r_1 t_1)$ and $B(A', r_1 t_1)$.
   - First, note that to approximate **both** $f_1$ and $g_1$ in $L^1(m)$, **both $f$ and $g$ must be smooth and gauge-invariant** (Theorem (a) requires this for $f$, so applying it to $g$ requires $g$ to be smooth and gauge-invariant as well).
   - Second, $\tilde{f}_1 = Q_1^{t_1} f$ depends on **both held links ($H_1$) and free links ($F_1$)** within $B(A, r_1 t_1)$, whereas $f_1$ is a function of $H_1$ only! Even if you project $\tilde{f}_1$ or bound the covariance error:
     $$|\mathbb{E}\text{Cov}(f_1, g_1 \mid H_2) - \mathbb{E}\text{Cov}(\tilde{f}_1, \tilde{g}_1 \mid H_2)| \le 2 (\sup |g|) \mathbb{E}_m |f_1 - \tilde{f}_1| + 2 (\sup |f|) \mathbb{E}_m |g_1 - \tilde{g}_1|,$$
     which is indeed exponentially small in $t_1$, the local proxy $\tilde{f}_1 = Q_1^{t_1} f$ is a function on $H_1 \cup F_1$, not on $H_1$!

2. **Mismatch between the effective measure on $H_1$ and the full lattice dynamics:**
   In the text, the author speaks of *"the law of the held links, for the functions $f_1$ and $g_1$"*. If at step $j=1$ you work with the marginal law $m_{H_1}$ of $m$ on $H_1$, that marginal law **does not have a finite-range action**! Integrating out $F_1$ induces long-range (all-to-all, albeit decaying) interactions among the links of $H_1$. Therefore, the Glauber dynamics for $m_{H_1}$ does **not** have a finite propagation speed $r$, nor does $Q_{H_1}^t$ preserve strict locality!
   Conversely, if at step $j=1$ you do **not** integrate out $F_1$, and instead run the full-lattice Glauber dynamics holding only $H_2$ fixed (so free links are $L \setminus H_2 = F_1 \cup (H_1 \setminus H_2)$), then you must apply the Theorem with $H = H_2$ to the local proxies $\tilde{f}_1 = Q_1^{t_1} f$ and $\tilde{g}_1 = Q_1^{t_1} g$.

3. **Uncontrolled gradient norm $N(\tilde{f}_1)$ in $L^\infty$:**
   Suppose you take the second route (running the dynamics on the full lattice with $H_2$ held fixed, applied to $\tilde{f}_1 = Q_1^{t_1} f$). To apply Theorem (b) with $H = H_2$ to $\tilde{f}_1$, you need a bound on
   $$N(\tilde{f}_1) = \sum_{l} \sup_{U} |\nabla_l (Q_1^{t_1} f)(U)|.$$
   **Step 1 only bounded the $L^1(m)$ mean gradient $\sum_l \mathbb{E}_m |\nabla_l Q_1^{t_1} f|$, NOT the supremum norm $N(Q_1^{t_1} f)$!** In fact, under $t_1$ sweeps, worst-case gradients $\sup_U |\nabla_l Q_1^{t_1} f(U)|$ can grow exponentially in $t_1$ as $e^{c(\beta) t_1}$, which completely destroys the $e^{-k_2 t_2}$ decay unless Step 1 is modified to avoid taking $\sup |\nabla_{l'} f|$ out of the expectation!
   *(Repair for Step 1 & Corollary 2: In Step 1, if you only know $L^1$ bounds on gradients, you cannot pull $\sup |\nabla_{l'} f|$ out of $\mathbb{E}[\langle \nabla_{l'} f(U_t), d_{l'}(t) \rangle]$! That is why a chain of steps cannot be closed in $L^1$ without an $L^\infty$ gradient bound or Hölder inequality with $L^p$ bounds).*

---

### 8. Missing or overly strong hypotheses, and relation to known results

1. **Missing / Imprecise Hypotheses:**
   - **Action range vs. Wilson action:** The *Setting* assumes a general "smooth, gauge-invariant action of finite range", while *Step 2* assumes $|K| \le 6\beta$ and *Step 3* assumes $K_l h$ only depends on links sharing a plaquette with $l$. Both of these are specific to the standard Wilson plaquette action. For a general finite-range action, $6\beta$ must be replaced by $\sup_l \|\nabla_l S\|_\infty$ and "sharing a plaquette" by "within the interaction range of $l$".
   - **Symmetry of the gauge-fixing rule:** Step 1 requires that the rule for subtracting gauge directions from $d(s)$ be invariant under translations by 2 lattice units (so that $a_{l'}(t)$ has at most 64 equivalence classes).
   - **Strict positivity of $k$:** Summing the geometric series in Step 3 requires $k > 0$ (and $C'$ blows up as $k \to 0^+$ like $1/k$).
   - **Definition of Held Links:** In the *Background*, a link $(x, \mu)$ is held if $x_\nu$ is even for $\nu \in \mathcal{C} \setminus \{\mu\}$. Note that if $\mathcal{C}$ is the set of all 4 directions, the held links form a sublattice of spacing 2, which is indeed preserved by translations by 2 units.

2. **Known Results in a Similar Form:**
   - The core mechanism here—deducing exponential clustering of static correlations from exponential decay of derivatives/influences of a finite-range reversible Markov semigroup (Glauber dynamics) via finite speed of propagation ($rt < d(A,A')$) and a Poincaré/spectral inequality—is the **on-average / $L^1$ version of the Stroock–Zegarlinski theorem** (1992) and the **Martinelli–Olivieri** (1994) equivalence between dynamical mixing (or decay of average damage/gradients in Glauber dynamics) and spatial clustering (weak/strong mixing) in spin systems.
   - Specifically, tracking tangent vectors / perturbations along a Markov coupling via a transport velocity field $b$ is the continuous-state analogue of **path coupling** (Bubley–Dyer 1997) and **Bismut–Elworthy–Li / Malliavin calculus derivative formulas** (see e.g. Otto–Reznikoff 2007 or Lugiewicz–Zegarlinski 2007 for continuous spin systems on compact manifolds). The observation that replacing a uniform supremum over starts (Dobrushin uniqueness / uniform path coupling) by an $L^1(m)$ thermal average still implies static correlation decay—provided one has decay at all times $t$—is a known variation of the finite-speed-of-propagation argument for reversible Glauber dynamics (often used in "weak mixing implies clustering" or disagreement percolation / average sensitivity bounds).
