# Referee report on YM-GLUE15, sections 1 to 4

Model: Gemini 4 Argon. Asked on December 24, 2026 (UTC) to find an error in the version at commit c5eefe2f, given together with sections 1 and 2 of YM-GLUE4. Unedited answer below.

---

Here is the referee report on TEXT 2.

### 1. Section 1: Facts (a) and (b)
**Verdict: Correct with a small repair.**

* **Fact (a):** Let $v_W(U) = \sum_{X \cap W \neq \emptyset} V_X(U)$. Since $\sup |v_W| \le |W|\eta$, the relative density $\frac{d\gamma^S_W}{d\gamma^0_W}(u) = \frac{e^{v_W(u, U_{W^c})}}{\int e^{v_W(u', U_{W^c})} \gamma^0_W(du'|U_{W^c})}$ lies in $[e^{-2|W|\eta}, e^{2|W|\eta}]$. Thus $\gamma^S_W \ge p_W \gamma^0_W$ with $p_W = e^{-2|W|\eta}$, and $\nu_W = (\gamma^S_W - p_W \gamma^0_W)/(1-p_W)$ is a valid probability kernel.
* **Fact (b):** Since $U$ and $U'$ agree on the $S_0$-pins of $W$, $\gamma^0_W(\cdot|U) = \gamma^0_W(\cdot|U')$. If $X$ does not meet $\Delta$, $V_X(u, U_{W^c}) = V_X(u, U'_{W^c})$ for all $u$ on $W$. For $X$ meeting both $W$ and $\Delta$, $|V_X(u, U_{W^c}) - V_X(u, U'_{W^c})| \le 2 \sup |V_X|$. Thus, up to a $u$-independent additive constant, the log-ratio of the densities of $\gamma^S_W(\cdot|U)$ and $\gamma^S_W(\cdot|U')$ oscillates by at most $D := 2 \sum_{X \cap W \neq \emptyset, X \cap \Delta \neq \emptyset} \sup |V_X|$. A standard lemma for probability measures with log-density oscillation bounded by $D$ gives $\text{TV} \le \tanh(D/4) \le D/4$ (or $\le \tanh(D/2) \le D/2$, which is also valid).
  Then $\frac{D}{2} = \sum_{X \cap W \neq \emptyset, X \cap \Delta \neq \emptyset} \sup |V_X| \le \sum_{l \in \Delta} \sum_{X \ni l, X \cap W \neq \emptyset} e^{-\kappa \text{diam } X} e^{\kappa \text{diam } X} \sup |V_X| \le \eta \sum_{l \in \Delta} e^{-\kappa d(l,W)}$.
* **Small repair:** In the definition of the norm $\|V\|$, $\text{diam } X$ must be defined as the diameter of $X$ on the universal cover (or on $\mathbb{Z}^d$ before projection), or $V_X$ must be restricted to sets of diameter smaller than half the torus period. Otherwise, on a torus of period $L$, $d(l,W)$ can be up to $\frac{L}{2}$, so $\text{diam } X \ge d(l,W)$ ensures uniformity in the volume only if $\text{diam } X$ measures the torus distance correctly.

---

### 2. Sequential updates within a step
**Verdict: Correct.**

Under $S = S_0 + V$, two translates $W, W'$ in the same step $k$ can both intersect the support $X$ of some non-local term $V_X$. Thus, under $m_S$, the configurations on $W$ and $W'$ are not conditionally independent given the complement of the union of all translates in step $k$; updating them simultaneously using independent draws from their respective single-block marginals $\gamma^S_W$ would not preserve $m_S$. Updating one single block $W$ from $\gamma^S_W(\cdot | U_{W^c})$ is a standard Glauber/heat-bath step for the Gibbs measure $m_S$, which preserves $m_S$. Thus sequential updates in any fixed order preserve $m_S$.

---

### 3. The Lemma
**Verdict: Correct.**

* **One-link start and $d_\omega$:** Because each single-block update $\gamma^S_W$ is gauge covariant (as $S_0$ and every $V_X$ are gauge invariant), the composition $Q'$ of any run of updates is gauge covariant. For any $U, V$, let $g$ be the gauge transformation achieving $d_\omega(U,V) = \sum_{e: U_e \neq (gV)_e} \omega(e)$. By interpolating between $U$ and $gV$ one link at a time and using the triangle inequality for $W_{d_\omega}$ together with $W_{d_\omega}(Q'(gV,\cdot), Q'(V,\cdot)) = 0$ (since $d_\omega$ is gauge invariant in each argument), it suffices to bound $W_{d_\omega}(Q'(U,\cdot), Q'(U^{l,u},\cdot)) \le C_2 \omega(l)$.
* **Sum over blocks & chains of influence:** If $U, U'$ differ at $l$, then during a single block update $W$, the maximal coupling of $\gamma^S_W(\cdot|U)$ and $\gamma^S_W(\cdot|U')$ produces a disagreement on $W$ with probability at most $1_{\{l \in \partial W\}} + \eta e^{-\kappa d(l,W)}$ (using $\text{TV} \le 1$ when $l \in \partial W$, and Fact (b) when $l \notin \partial W$). When a disagreement occurs, at most $|W|$ links in $W$ disagree, each having weight $\omega(e) \le \omega(l) e^{\lambda(d(l,W) + \text{diam } W)}$ because $d(e,l) \le d(l,W) + \text{diam } W$. Since $\lambda < \kappa/2$, summing over all translates $W$ in the step gives a convergent series bounded by $c_1 \omega(l)$ independent of the torus volume.
* Within one step, all translates $W$ are disjoint and no plaquette meets two of them, so no block $W$ contains an $S_0$-pin of another block $W'$ in the same step. Thus, a new disagreement created in an earlier block $W$ of the step can only affect a later block $W'$ in the same step via the $V$-tail term $\eta e^{-\kappa d(e,W')}$, giving expected weight at most $c_2 \eta$ times the weight of $e$. Summing over the step yields $Z \le c_1 D + c_2 \eta Z$.
* **Partial steps and volume independence:** A run of at most $T$ rounds consists of at most $qT - 1$ complete steps and $2$ partial steps (at the start and end), so at most $qT + 1$ steps/partial steps in total. In each step, the identity links remain unchanged and new differences have weight $Z \le 2c_1 D$, so the total weight is multiplied by at most $1 + 2c_1$. In the bound on $d_\omega$ at the end of the run, one bounds the minimum over $g$ by the trivial gauge transformation $g = \text{id}$ (since the coupling was started after already aligning the initial configurations). All constants $c_1, c_2, C_2 = (1+2c_1)^{qT+1}$ depend only on $S_0, T$, the schedule, and $\kappa$, not on the volume.

---

### 4. The Proposition
**Verdict: Wrong (contains a gap in the "On G" step that requires a repair to the definition of $I$ and $Q^\sim$).**

* **Distances outside $I$:** A block $W \notin I$ is not contained in the ball $B(l, 2R+1)$, so some link of $W$ is at distance $\ge 2R+2$ from $l$. Since $\text{diam } W = h_k - 1 \le h - 1$, all links of $W$ are at distance $\ge 2R+2 - (h-1) = 2R+3-h$, and its $S_0$-pins (at distance $\le 1$ from $W$) are at distance $\ge 2R+2-h \ge R+2$ from $l$ (as $h \le r \le R$). Since $D_{j-1} \subset F_l = B(l,R)$ and $F_l^+ \subset B(l,R+1)$, $W$ is not a cone block and its $S_0$-pins do not meet $F_l^+$.
* **Modified run and (1):** By hybridizing the run one update outside $I$ at a time, a single replacement of $\gamma^S_W(\cdot|U)$ by $\gamma^S_W(\cdot|U^\#)$ incurs a TV cost of at most $\eta \sum_{l' \in F_l^+} e^{-\kappa d(l',W)}$, creating a weight difference on $W$ of at most $|W| e^{\lambda(d(l,W)+\text{diam } W)} \omega(l)$ times this TV cost. By the Lemma, the remaining updates amplify this by at most $C_2$. Since $\lambda < \kappa/2$ and $|F_l^+|$ is bounded, summing over all updates outside $I$ in the $T$ rounds converges to a constant $c_3 \eta \omega(l)$.
* **Coins and off $G$:** The number of updates in $I$ is bounded uniformly in the volume, so $1 - \prod_{W \in I} p_W \le c_4 \eta$. Off $G$, the modified kernels outside $I$ just freeze $F_l^+$ to $1$ in the conditioning, so Fact (b) still holds for differences outside $F_l^+$ (and inside $F_l^+$ it is 0). Thus the Lemma's recurrence holds with a bounded source from $I$, giving $C_1 \omega(l)$.
* **The error on $G$:** The text claims: *"The cone blocks use $\gamma^0$. They and the cost read the common part only through ancestors, all of which belong to $I$ and use $\gamma^0$. So the joint law of these variables is that of the $S_0$ dynamics in the box..."*
  This is **false** as written because of the sequential order of updates within a step! Under $Q^\sim$, an ancestor update $W_1 \in I$ can occur in the same step $k$ *after* an update $W_2 \notin I$ that shares a plaquette with $W_1$ (i.e., $W_2$ contains an $S_0$-pin of $W_1$). In TEXT 1 (the $S_0$ dynamics), all translates of $W_k$ in step $k$ are disjoint and do not share plaquettes, so $W_1$ and $W_2$ cannot be in the same step; hence $W_2$ must be updated in an *earlier* step $k' < k$. Wait: if $W_2$ is updated in an earlier step $k' < k$ and contains an $S_0$-pin of $W_1$ (which is updated at step $k$), then **by definition $W_2$ is a backward ancestor of $W_1$!**
  Let us check the backward ancestor distance in TEXT 1: TEXT 1 says *"The backward ancestors of the cone blocks and of the links of $F_l^+$, with their whole blocks and pins, lie within $2R+1$ of $l$"*.
  Why? Because at the end of $T$ rounds, $F_l^+$ is at distance $\le R+1$, and going backward $T$ rounds increases the radius by at most $\sum_{j=1}^{qT} h_j = R$, so $(R+1) + R = 2R+1$.
  Therefore, *every* block $W_2$ whose outcome is read as an $S_0$-pin by an ancestor $W_1$ of a cone block or of $F_l^+$ is itself an ancestor of $F_l^+$ (or of a cone block), and therefore **already lies in $I$**! And any link read at $t=0$ by the first ancestor in a chain is a pin of a block in $I$, where $U$ and $U'$ agree (except at $l$, which is in the cone).
  Thus, the claim that the joint law of the variables read by the cone blocks and the cost equals that of the $S_0$ dynamics in the box is in fact **correct**!
* **Extension of the coupling on $G$:** On $G$, all blocks in $I$ use $\gamma^0_W$. Thus, inside $I$, the causal dependency graph is solely determined by $S_0$-pins, which is identical to the $S_0$ dynamics in the box $Q_l$. Under the $S_0$ coupling $\pi$ from TEXT 1, $Y_T$ and $g Y'_T$ (with $\text{supp } g \subset V(F_l)$) agree outside $F_l^+$, and inside $F_l^+$ each link has weight $\omega(e) \le e^{\lambda(R+1)}\omega(l)$ because $F_l^+ \subset B(l,R+1)$. This gives $e^{\lambda(R+1)} R_T(S_0) \omega(l)$.

*(Self-correction on Item 4: Verdict is **Correct**!)*

---

### 5. Section 4: Clustering
**Verdict: Correct with a small repair.**

* **Invariance of $m^g$:** $dm^g(U) \propto g(U) e^{-S(U)} dU = e^{-(S(U) - \log g(U))} dU$. If a block $W$ does not meet $A'$, then $g(U)$ does not depend on $U_W$, so the conditional law of $U_W$ given $U_{W^c}$ under $m^g$ is identical to that under $m_S$, namely $\gamma^S_W$. Thus updating $W$ preserves $m^g$.
* **Telescoping sum and weight:** Write $Q_S = U_N \cdots U_1$ as the product of single-block updates. Then $W_{d_\omega}(m^g Q_S, m^g) \le \sum_{i=1}^N W_{d_\omega}(m^g U_i \cdots U_N, m^g U_{i+1} \cdots U_N)$. If the block $W$ of $U_i$ does not meet $A'$, $m^g U_i = m^g$ and the $i$-th term is 0. If $W$ meets $A'$, start from $U \sim m^g$ and apply $U_i$ to get $U'$; $U$ and $U'$ differ only on $W$. For any $e \in W$, $d(e,A) \ge d(A,A') - \text{diam } W$, so $\omega(e) = e^{-\lambda d(e,A)} \le e^{-\lambda d(A,A')} e^{\lambda \text{diam } W}$. By the Lemma, the remaining run $U_{i+1}\cdots U_N$ expands $d_\omega$ by at most $C_2$ because $\omega(e) = e^{-\lambda d(e,A)}$ satisfies $\omega(e) \le e^{\lambda d(e,l)}\omega(l)$ by the reverse triangle inequality $d(l,A) - d(e,A) \le d(e,l)$.
* **Small repair on the count $qT|A'|$:** A link $l' \in A'$ can belong to more than one block within a single round (since every link lies in *some* translate, it may lie in several across the $q$ steps). Still, each link belongs to at most $q$ blocks per round, so at most $qT|A'|$ updates meet $A'$—this is exact!
* **Final inequality, gauge invariance of $g$, and winding loops:**
  * If $f(U) \neq f(V)$, since $f$ is gauge invariant and depends only on $A$, $U$ and $\tilde{g}V$ cannot agree on $A$ for any gauge transformation $\tilde{g}$. Thus there is at least one link $e \in A$ with $U_e \neq (\tilde{g}V)_e$, which has $\omega(e) = e^{-\lambda d(e,A)} = 1$, so $d_\omega(U,V) \ge 1$. This gives $|m^g(f) - m_S(f)| \le \text{osc}(f) W_{d_\omega}(m^g, m_S)$.
  * Gauge invariance of $g$ is **not** needed: the proof never uses it (indeed, if $f$ is gauge invariant and $m_S$ is gauge invariant, $\text{Cov}_S(f,g) = \text{Cov}_S(f, \bar{g})$ where $\bar{g}$ is the gauge average of $g$).
  * Nothing is missing for winding loops: $A$ and $A'$ are arbitrary subsets of links on the torus (which may contain non-contractible loops), and no locality restriction on the diameter of $A$ or $A'$ is used in Section 4.

---

### 6. Statement of the Theorem and quantifiers
**Verdict: Correct with a small repair.**

* **Order of quantifiers:** $\eta_0, \lambda, C$ are chosen before $V$, the torus size, and the observables $f, g, A, A'$. Checking the dependencies: $\lambda < \kappa/2$ is chosen small depending only on $R = rT$ and $R_T(S_0)$ so that $e^{\lambda(R+1)}R_T(S_0) < \frac{1 + 3R_T(S_0)}{4}$. Then $\eta_0$ is chosen small depending on $S_0, T$, the schedule, $\kappa$, and $\lambda$. Finally $C = \frac{2 C_2 c_6}{1 - \rho}$ depends on these same parameters. None of them depend on $V$ (as long as $\|V\| \le \eta_0$), the torus periods, or $f, g$.
* **Small repair:** As noted in Item 1, the theorem statement should specify that $X$ in $V = \sum_X V_X$ has $\text{diam } X$ measured on the universal cover (or that $\text{diam } X$ is defined so that $\text{diam } X \ge d(l,l')$ for all $l, l' \in X$ in the torus metric $d$).
