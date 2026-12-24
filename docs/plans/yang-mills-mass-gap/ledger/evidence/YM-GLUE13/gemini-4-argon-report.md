### 1. Inequality (1) of TEXT 2

**Verdict: Correct.**

*Rederivation:* Fix step $j$ (which is step $k$ of its round) and a link $f$. Let $\mathcal{F}_{j-1}$ be the history of the coupled process up to step $j-1$. 
- **Not updated:** If $f$ is not in any block of step $k$, its values in $Y$ and $Y''$ do not change. The gauge transformations $h$ applied at step $j$ (in cone blocks) and the resets of $g$ (in common blocks) act only on sites all of whose incident links belong to a block of step $k$. Since $f$ is outside all such blocks, $g$ is unchanged at the endpoints of $f$. Thus $Y'_f = (gY'')_f$ is unchanged, so $p_j(f) = p_{j-1}(f) = (M_k p_{j-1})(f)$, and $A_k(f,e) = 0$.
- **Common block:** If $f \in W$ and $W$ is a common block, the coupling draws equal outcomes for $Y$ and $Y''$ and resets $g$ to the identity on interior sites of $W$. For any endpoint $x$ of $f$ not in the interior of $W$, $g(x)$ was already the identity (if $g(x) \neq 1$, all links at $x$ are in $D_{j-1}$; since some link at $x$ is outside $W$, a chain of plaquette-sharing links at $x$ connects $W$ to its complement, yielding a pin of $W$ in $D_{j-1}$, contradicting that $W$ is a common block). Hence $Y_f = Y'_f$ after the step, giving $p_j(f) = 0 \le (M_k p_{j-1})(f)$.
- **Cone block:** Let $f \in W$ for a cone block $W$. Let $G_W$ be the event that the pins of $W$ at step $j-1$ are good in both $Y$ and $Y'$ (since good sets are gauge-invariant and $Y' = gY''$, the pins of $Y'$ are good iff the pins of $Y''$ are good). Let $\Delta_W = \{l \in \partial W : Y_l \neq Y'_l \text{ after step } j-1\}$. If $\Delta_W = \emptyset$, the pins of $Y$ and $Y'$ agree, so the coupling gives $Y_f = Y'_f$. Otherwise, by ($\text{G}^*$),
  $$P(Y_f \neq Y'_f \text{ at } j \mid \mathcal{F}_{j-1}) \le \mathbf{1}_{G_W} \sum_{l \in \Delta_W} c_W(f,l) + \mathbf{1}_{G_W^c} \mathbf{1}_{\{\Delta_W \neq \emptyset\}}.$$
  Taking expectations gives $\sum_{l \in \partial W} c_W(f,l) p_{j-1}(l) = (M_k p_{j-1})(f)$ for the first term.
- **Bad pins and conditioning:** If $\Delta_W \neq \emptyset$ at time $j-1$, deterministic finite-speed propagation (at most $\max_i(1+\operatorname{diam} W_i)$ per step) implies that at time $j-1-S$, $Y$ and $Y'$ must differ at some link $e$ within distance $v = S \max_i(1+\operatorname{diam} W_i) + 1$ of $W$ (as $\partial W$ is within distance $1$ of $W$). Thus $\{\Delta_W \neq \emptyset\} \subseteq \bigcup_{e : A_k(f,e)=1} \{Y_e \neq Y'_e \text{ at } j-1-S\}$. Conditioning on the joint history $\mathcal{F}_{j-1-S}$, the event $\{Y_e \neq Y'_e \text{ at } j-1-S\}$ is $\mathcal{F}_{j-1-S}$-measurable. By the proof of Theorem 2 in TEXT 1, marginally given $\mathcal{F}_{j-1-S}$, both $Y$ and $Y''$ follow the true Markov dynamics. By (E), $P(\text{pins of } W \text{ bad in } Y \text{ at } j-1 \mid \mathcal{F}_{j-1-S}) \le \tau$, and the same holds for $Y''$ (hence $Y'$). By the union bound, $P(G_W^c \mid \mathcal{F}_{j-1-S}) \le 2\tau$. Multiplying by $\mathbf{1}_{\{Y_e \neq Y'_e \text{ at } j-1-S\}}$, taking expectations, and summing over $e$ yields $2\tau (A_k p_{j-1-S})(f)$. Every step is right.

---

### 2. Iteration over one round, $\Gamma$, $\varepsilon$, and the induction

**Verdict: Correct.**

*Rederivation:* Let $j = nq + k$ with $1 \le k \le q$ and $n \ge s$. Iterating (1) $k$ times from $nq$ gives
$$p_{nq+k} \le (M_k \cdots M_1) p_{nq} + 2\tau \sum_{i=1}^k (M_k \cdots M_{i+1}) A_i p_{(n-s)q+i-1}.$$
Summing over $f$ (the $\ell^1$ vector norm $|\cdot|_1$, for which $|Mx|_1 \le \|M\| |x|_1$):
$$N_{nq+k} \le \|M_k \cdots M_1\| N_{nq} + 2\tau \sum_{i=1}^k \|M_k \cdots M_{i+1}\| \|A_i\| N_{(n-s)q+i-1}.$$
By definition of $w$, $\sum_f A_i(f,e)$ is the sum of $|W|$ over blocks $W$ of step $i$ within distance $v$ of $e$, which is at most $w$, so $\|A_i\| \le w$. Also $\|M_k \cdots M_{i+1}\| \le \Gamma$ for $0 \le i \le k \le q$ (with $\Gamma \ge 1$ since the empty product for $i=k$ has norm $1$). Using $N_{nq} = a_n$:
$$N_{nq+k} \le \|M_k \cdots M_1\| a_n + 2\tau \Gamma w \sum_{i=1}^k N_{(n-s)q+i-1}.$$
Since $(n-s)q + i - 1 = (n-s)q + i'$ with $0 \le i' = i-1 < k \le q$, each $N_{(n-s)q+i-1} \le B_{n-s}$, and there are $k \le q$ terms in the sum. Thus the second term is at most $2\tau q w \Gamma B_{n-s} = \varepsilon B_{n-s}$.
- For $k=q$, $\|M_q \cdots M_1\| = \theta^*$, so $a_{n+1} = N_{(n+1)q} \le \theta^* a_n + \varepsilon B_{n-s}$.
- For $0 \le k < q$, $\|M_k \cdots M_1\| \le \Gamma$ (including $k=0$, where $N_{nq} = a_n \le \Gamma a_n$), so taking the maximum over $0 \le k < q$ yields $B_n \le \Gamma a_n + \varepsilon B_{n-s}$.

*Induction and existence of $y$:* With $b = \Gamma/(1-\varepsilon y^{-s})$, we have $\Gamma + \varepsilon y^{-s} b = b$. For the base cases $0 \le n < s$, only finitely many links lie in the cone up to step $(s+1)q$, so $a_n$ and $B_n$ are finite; since $y, b > 0$, we can choose $K$ large enough that $a_n \le K y^n$ ($0 \le n \le s$) and $B_n \le K b y^n$ ($0 \le n < s$). For $n \ge s$, assuming the bounds up to $n-1$ and $a_n \le K y^n$:
$$B_n \le \Gamma K y^n + \varepsilon K b y^{n-s} = K y^n (\Gamma + \varepsilon y^{-s} b) = K b y^n,$$
$$a_{n+1} \le \theta^* K y^n + \varepsilon K b y^{n-s} = K y^n (\theta^* + \varepsilon y^{-s} b) \le K y^{n+1}$$
by the condition $\theta^* + \Gamma \varepsilon y^{-s}/(1-\varepsilon y^{-s}) \le y$. 
For the existence of $y$: let $\phi(y) = \theta^* + \frac{\Gamma \varepsilon y^{-s}}{1 - \varepsilon y^{-s}} - y$ on $(\varepsilon^{1/s}, 1]$. Since $\varepsilon < 1$, this interval is non-empty, $\phi$ is continuous and strictly decreasing on it, and $\phi(1) = \theta^* + \frac{\Gamma \varepsilon}{1-\varepsilon} - 1 < 0$ by assumption. Thus $\phi(y) \le 0$ for $y < 1$ close enough to $1$.

---

### 3. Remark (ii): $\|M^m\| \le \theta^m / (1 - \theta)$

**Verdict: Correct.**

*Check:* By definition of $M_k$, expanding the matrix product $M^m = (M_q \cdots M_1)^m$ expresses $M^m(f,l)$ as the sum over all trajectories $(h_0, h_1, \dots, h_{mq})$ with $h_0 = l$ and $h_{mq} = f$ of $\prod_{j=1}^{mq} M_{k(j)}(h_j, h_{j-1})$. Since $M_k(h,h) = 1$ when $h$ is not updated at step $k$ and $0$ when $h$ is updated (as no link of a block is a pin of that block), a trajectory has non-zero weight only if whenever $h_{j-1}$ is not updated at step $j$, $h_j = h_{j-1}$ (weight $1$), and whenever $h_{j-1}$ is a pin of a block $W$ at step $j$ containing $h_j$, it transitions to $h_j \in W$ with weight $c_W(h_j, h_{j-1})$. Grouping consecutive steps where the link stays unchanged reduces the trajectory to a chain $l = f_0, f_1, \dots, f_g = f$ created at steps $1 \le j_1 < j_2 < \dots < j_g \le mq$, where $f_{i-1}$ is never updated at any step strictly between $j_{i-1}$ and $j_i$ (with $j_0 = 0$) and is never updated after $j_g$. 

Since every link is updated at least once in every round of $q$ steps, no link can survive $q$ consecutive steps without being updated. Thus $j_i - j_{i-1} \le q$ for all $1 \le i \le g$, and $mq - j_g < q$. Summing these inequalities gives $mq = (mq - j_g) + \sum_{i=1}^g (j_i - j_{i-1}) < q + gq$, so $g > m - 1$, i.e., $g \ge m$. Furthermore, given $f_{i-1}$ created at $j_{i-1}$, the possible steps $j_i$ at which it can be used as a pin before its next update $j^*$ ($j^* - j_{i-1} \le q$) belong to at most one round. Summing $c_W(f_i, f_{i-1})$ over all such steps $j_i \in (j_{i-1}, j^*]$ and all $f_i \in W$ gives at most $\sum_{W \text{ in one round}: f_{i-1} \in \partial W} \sum_{f_i \in W} c_W(f_i, f_{i-1}) = \sum_{W: f_{i-1} \in \partial W} c_W(f_{i-1}) \le \theta$. Inductively summing over $f_g, \dots, f_1$ bounds the column sum $\sum_f M^m(f,l)$ by $\sum_{g \ge m} \theta^g = \theta^m/(1-\theta)$.

---

### 4. Lemma B

**Verdict: Correct.**

*Check:*
1. **Geometry of the cubes:** Let $l$ have initial site $x$. Since $n$ is a multiple of $4$, for each coordinate $\nu \in \{1,2,3,4\}$, the intervals $[n/4, 3n/4)$ and $[3n/4, n) \cup [0, n/4)$ partition $\{0, \dots, n-1\}$ and are translates of each other by $n/2 \pmod n$. Thus there is a unique $\sigma_\nu \in \{0, n/2\}$ such that $(x_\nu - \sigma_\nu) \bmod n \in [n/4, 3n/4)$. Write $x_\nu - \sigma_\nu = m_\nu n + r_\nu$ with $r_\nu \in \{n/4, \dots, 3n/4 - 1\}$. If a link $e$ has initial site $y$ with $d(e,l) = \|y-x\|_\infty < D = n/4 - 1$, then since $y_\nu, x_\nu, D$ are integers, $|y_\nu - x_\nu| \le n/4 - 2$. Both endpoints of $e$ are $y$ and $y + \hat{\mu}$ for some direction $\mu$, so their $\nu$-coordinates differ from $x_\nu$ by at most $n/4 - 1$. Subtracting $\sigma_\nu + m_\nu n$, the $\nu$-coordinates of both endpoints of $e$ lie in
   $$[n/4 - (n/4 - 1),\, (3n/4 - 1) + (n/4 - 1)] = [1, n - 2] \subseteq \{1, \dots, n-1\}.$$
   Hence both endpoints of $e$ lie in the cube $\{1, \dots, n-1\}^4 + \sigma + m n$, so $e$ is updated at step $\sigma$.
2. **Link of a block is never a pin at the same step:** By definition (TEXT 1, Section 1), a pin of a block $W$ is a link *outside* $W$ that shares a plaquette with $W$. If $e$ is in a block $W$ of step $k$, it is not outside $W$, so it is not in $\partial W$. Could $e \in W$ be in $\partial W'$ for another block $W'$ of step $k$? If so, $e \in W$ shares a plaquette with a link of $W'$, so that plaquette meets both $W$ and $W'$. This is impossible because the schedule assumes no plaquette meets two translates of $W_k$ at the same step. (In Lemma B specifically, two cubes of step $\sigma$ have site coordinates in $\{1,\dots,n-1\} \pmod n$, so any two distinct cubes have $\ell^\infty$ site distance at least $2$, whereas a plaquette has diameter $1$.)
3. **Chain argument:** In the expansion of $M(f,l) = (M_{16} \cdots M_1)(f,l)$, each term corresponds to a chain $l = f_0, f_1, \dots, f_g = f$ updated at steps $1 \le k_1 < \dots < k_g \le 16$, where $f_i$ is present from step $k_i$ until $k_{i+1}$ (with $k_0 = 0, k_{g+1} = 16$) and is never updated at any intermediate step $k \in (k_i, k_{i+1})$, and at step $k_{i+1}$ it is a pin of a block. At the chosen step $\sigma \in \{1, \dots, 16\}$, whichever link $f_i$ of the chain is currently present (the one with $k_i < \sigma \le k_{i+1}$) is either unchanged at step $\sigma$ (if $\sigma < k_{i+1}$) or is a pin of step $\sigma$ (if $\sigma = k_{i+1}$). In neither case is $f_i$ updated in a block of step $\sigma$. By item 1, $d(f_i, l) \ge D$. By the triangle inequality, $\sum_{j=1}^g d(f_j, f_{j-1}) \ge \sum_{j=1}^i d(f_j, f_{j-1}) \ge d(f_i, l) \ge D$.
4. **Count of chains:** For a fixed subset of steps $\{k_1 < \dots < k_g\} \subseteq \{1, \dots, 16\}$ ($g \ge 0$; note $g \ge 1$ for $M$ since $D > 0$ for $n > 4$, and for $n=4$, $D=0$ makes the bound trivial), the weight of a chain is at most $\prod_{j=1}^g C e^{-d(f_j, f_{j-1})/\xi}$. Using $\sum_{j=1}^g d(f_j, f_{j-1}) \ge D$:
   $$\prod_{j=1}^g C e^{-d(f_j, f_{j-1})/\xi} \le e^{-D/(2\xi)} \prod_{j=1}^g C e^{-d(f_j, f_{j-1})/(2\xi)}.$$
   Summing over $f_g, f_{g-1}, \dots, f_1$ in order, each sum over $f_j$ (given $f_{j-1}$) is bounded by $C \sum_{f_j} e^{-d(f_j, f_{j-1})/(2\xi)} = CK$. Thus a fixed subset of size $g$ contributes at most $(CK)^g e^{-D/(2\xi)}$. Summing over all $2^{16}$ subsets of $\{1, \dots, 16\}$ gives $\sum_{g=0}^{16} \binom{16}{g} (CK)^g e^{-D/(2\xi)} = (1+CK)^{16} e^{-(n/4-1)/(2\xi)}$. For $\Gamma = \max_{0 \le i \le k \le 16} \|M_k \cdots M_{i+1}\|$, a sub-product over $k-i \le 16$ steps may not include step $\sigma$, so one drops $e^{-D/(2\xi)}$ and sums over subsets of $\{i+1, \dots, k\}$, giving $\le (1+CK)^{k-i} \le (1+CK)^{16}$.

---

### 5. Numbers in the last paragraph of Section 3

**Verdict: Correct.**

*Check:* By Lemma B, $\theta^* < 1$ if $(1+CK)^{16} e^{-(n/4 - 1)/(2\xi)} < 1$. Taking logarithms gives
$$16 \log(1+CK) < \frac{n/4 - 1}{2\xi} = \frac{n - 4}{8\xi} \iff n > 128\,\xi \log(1+CK) + 4.$$
Thus "$n$ larger than about $128\,\xi \log(1+CK)$" is exact up to the $+4$ offset.
For the condition on $\varepsilon$ in Theorem A, we need $\varepsilon < 1$ and $\theta^* + \frac{\Gamma \varepsilon}{1 - \varepsilon} < 1$. Since $\theta^* < 1$, the second inequality is equivalent to
$$\Gamma \varepsilon < (1 - \theta^*)(1 - \varepsilon) \iff \varepsilon (1 - \theta^* + \Gamma) < 1 - \theta^* \iff \varepsilon < \frac{1 - \theta^*}{1 - \theta^* + \Gamma}.$$
Since $\Gamma \ge 1$, the right-hand side is in $(0, 1)$, so $\varepsilon < 1$ is automatically satisfied.

---

### 6. Claim that $\theta^* \ge 1$ for the massless field

**Verdict: Correct.**

*Check:* For the massless Gaussian field ($m^2 = 0$), a single heat-bath step on a block $W$ replaces $\phi_x$ ($x \in W$) by the discrete harmonic extension of the boundary values $\phi_{\partial W}$ plus independent Gaussian noise. Under the common-noise coupling, the difference $u = \phi - \phi'$ is updated on $W$ by $u_x^{\text{new}} = \sum_{z \in \partial W} H_W(x,z) u_z^{\text{old}}$ and is unchanged outside $W$. Thus $M_k$ has non-negative entries, and because the constant function $u \equiv 1$ is harmonic ($\Delta 1 = 0$), $\sum_z H_W(x,z) = 1$ for every $x \in W$. Hence $M_k \mathbf{1} = \mathbf{1}$ for each step $k$, which implies $M \mathbf{1} = M_q \cdots M_1 \mathbf{1} = \mathbf{1}$ (every row of $M$ sums to $1$). 

By translation invariance of the schedule with period $l_0$, $M(x + l_0 y, z + l_0 y) = M(x, z)$. On a fundamental domain $\Lambda_0$ of the period lattice $l_0 \mathbb{Z}^d$ (or on a finite periodic torus of period $N l_0$), the average column sum is
$$\frac{1}{|\Lambda_0|} \sum_{z \in \Lambda_0} \sum_{x \in \mathbb{Z}^d} M(x,z) = \frac{1}{|\Lambda_0|} \sum_{z \in \Lambda_0} \sum_{y \in \mathbb{Z}^d} \sum_{x \in \Lambda_0} M(x + l_0 y, z) = \frac{1}{|\Lambda_0|} \sum_{x \in \Lambda_0} \sum_{y \in \mathbb{Z}^d} \sum_{z \in \Lambda_0} M(x, z - l_0 y) = \frac{1}{|\Lambda_0|} \sum_{x \in \Lambda_0} 1 = 1.$$
Since the maximum column sum $\theta^* = \max_z \sum_x M(x,z)$ is at least the average column sum, $\theta^* \ge 1$.
