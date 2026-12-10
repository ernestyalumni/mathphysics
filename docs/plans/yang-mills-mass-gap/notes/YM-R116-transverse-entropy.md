# YM-R116. The transverse doubling identity

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R116.md](../tasks/YM-R116.md). Status: an unreviewed draft. This note derives the doubling identity for the vortex free energy, states a sufficient bound on the cost difference, and shows that the trace structure does not order the two costs. It then records exact $\mathbb Z_2$ tables. The product extension is the gas of Section 5. The spectator extension has $\Delta=-\delta$ and is not a counter-model to the linear upper bound. On the three-dimensional tori that were summed, $\Delta$ is not zero and its sign is not uniform. A finite sum of positive real exponentials with a unique leading term makes $\Delta$ tend to a constant; feeding that constant into the sufficient bound does not keep the coefficient exponentially small. The note does not prove the sufficient bound for the Wilson theory, it does not prove the seed, and it is not a mass gap. The $2\times 3$ rows at sides $2$ and $4$ match a transfer trace. That match produces no counter-model, and the missing step in Section 10 is unchanged.

## Result

Let $x=(x_1,x_2,x_3,x_4)$ be a $4$-tuple of positive integers, and let $j\in\{3,4\}$. Let $Z$ and $Z^v$ be positive at $x$ and at $D_jx$. Write $\delta=\log Z-\log Z^v$ and
$$
p_j(x)=2\log Z(x)-\log Z(D_jx),\qquad p_j^v(x)=2\log Z^v(x)-\log Z^v(D_jx),
$$
and $\Delta_j(x)=p_j^v(x)-p_j(x)$. Then
$$
\delta(D_jx)=2\delta(x)+\Delta_j(x).
$$
The identity uses only these definitions and the positivity that makes the logarithms real. It does not use the seed, a trace representation, or nonnegativity of the costs.

Let $m\ge 1$ and let $a,b$ be nonnegative integers. Write $\beta=(x_1,x_2,m,m)$, and assume $Z$ and $Z^v$ are positive at every box $(x_1,x_2,2^km,m)$ for $0\le k\le a$ and at every box $(x_1,x_2,2^am,2^rm)$ for $0\le r\le b$. Doubling side $3$ completely, and then side $4$, gives
\begin{align*}
\delta(x_1,x_2,2^am,2^bm)
&=2^{a+b}\delta(\beta)
+2^b\sum_{k=0}^{a-1}2^{a-1-k}\Delta_3(x_1,x_2,2^km,m)\\
&\qquad+\sum_{r=0}^{b-1}2^{b-1-r}\Delta_4(x_1,x_2,2^am,2^rm).
\end{align*}
An empty sum is zero. Doubling side $4$ first, under the positivity hypothesis of Section 2 for that order, produces the same final value with the differences evaluated at different boxes. The two sums are not termwise equal.

Let $\theta>0$. Suppose $\delta(\beta)\le C_0\theta$ and
\begin{align*}
|\Delta_3(x_1,x_2,2^km,m)|&\le\varepsilon_k\,2^{k+1}\theta,\\
|\Delta_4(x_1,x_2,2^am,2^rm)|&\le\varepsilon'_r\,2^{a+r+1}\theta,
\end{align*}
with $\varepsilon_k\ge 0$ and $\varepsilon'_r\ge 0$. Then
$$
\delta(x_1,x_2,2^am,2^bm)\le 2^{a+b}\Big(C_0+\sum_{k=0}^{a-1}\varepsilon_k+\sum_{r=0}^{b-1}\varepsilon'_r\Big)\theta.
$$
If the two series of $\varepsilon$ converge to sums independent of $a$, $b$, and $(x_1,x_2)$, and if $\theta=\exp(-c\,x_1x_2/t^2)$ with $C_0$ and $c$ independent of the transverse sides, this is the shape $\delta\le C\,\ell_3\ell_4\exp(-c\,x_1x_2/t^2)$ on the dyadic boxes $\ell_3=2^am$, $\ell_4=2^bm$, with $C$ independent of $\ell_3$ and $\ell_4$. The inequalities on $\Delta_j$ are a sufficient condition. They are not shown to be necessary, and they are not shown to hold in the Wilson theory.

A constant ratio is not sufficient for that shape. If $\Delta=\eta\delta$ at every step of a doubling, with a fixed $\eta>0$ and with $\delta>0$, then $\delta$ is multiplied by $2+\eta$ at every step. After $k$ steps it is $(2+\eta)^k$ times the initial value, which is $(1+\eta/2)^k$ times the linear count $2^k$. For $\eta=1$ the factor is $(3/2)^k$, and $3^{10}>50\cdot 2^{10}$. For every fixed prefactor the same comparison holds at large $k$. This sequence is not claimed to be a gauge theory.

**The costs are not ordered.** Let one transverse side vary, and let $Z$ and $Z^v$ be finite sums of real exponentials in that side with positive integer weights. Suppose $A_0=(Z+Z^v)/2$ and $A_1=(Z-Z^v)/2$ are of the same kind. Neither $p^v\le p$ nor $p\le p^v$ holds for every such pair. Section 4 gives one witness for each sign. There is also no constant $C$ such that $|\Delta|\le C\,\delta\,(p+p^v)$ for every such pair with $\delta>0$ and $p+p^v>0$. On $Z=1+2\gamma^s$ and $Z^v=1$, with $0<\gamma\le 1/2$, one has $p^v=0$ and $\Delta=-p$. At side $s$ the ratio equals $1/\log(1+2\gamma^s)$, which exceeds $1/(2\gamma^s)$ and can be arbitrarily large as $\gamma\to 0$. The side is part of the value. At $\gamma=1/2$ the arguments $1+2\gamma^s$ equal $2$ at $s=1$ and $3/2$ at $s=2$, so the two logarithms are not the same number. These witnesses are not gauge theories.

**The gas.** For $0<\gamma<1$, the partition functions $Z=(1+\gamma)^{\ell_3\ell_4}$ and $Z^v=(1-\gamma)^{\ell_3\ell_4}$ have $p_3=p_3^v=p_4=p_4^v=0$. Thus $\Delta_3=\Delta_4=0$, and $\delta=\ell_3\ell_4\log((1+\gamma)/(1-\gamma))$ is exactly linear in the transverse area. Section 5 records the comparison with $2\gamma/(1-\gamma)$. This family is not the Wilson theory.

**Product extension.** On a two-dimensional torus with $P$ plaquettes and integers $A>B>0$, the reduced sums are $z=A^P+B^P$ and $z_v=A^P-B^P$. The product extension is one independent copy at each transverse site, so $Z=z^{\ell_3\ell_4}$ and $Z^v=z_v^{\ell_3\ell_4}$. Then $\gamma=(B/A)^P$ lies in $(0,1)$ and $(z/z_v)=(1+\gamma)/(1-\gamma)$. The product extension is the gas of the previous paragraph. Both transverse costs vanish by the pure-exponential test $S(\ell)^2=S(2\ell)$, which the program checks as an integer identity. It is not an independent test of the gas.

**Spectator extension.** One copy of the same two-dimensional theory, together with free links in the other directions and no plaquette weight there, has $\delta=\log(z/z_v)$ independent of the transverse sides. Doubling one transverse side therefore gives $\Delta=-\delta$, so $\Delta/\delta=-1$. Each partition function is a single real exponential. The trace is $\operatorname{Tr}(T^\ell)$ for $T$ a positive multiple of the identity on a space of dimension $z$ or $z_v$. The absolute allowance $|\Delta|\le\delta$ is summable along a doubling chain, and the linear upper bound holds and is loose by the whole transverse area. This extension is an abelian gauge theory with no dynamical transverse plaquettes. It is not a counter-model to the upper bound in the Result, and it is not the Wilson theory.

**Three-dimensional rows.** For the $\mathbb Z_2$ gauge theory on the tori $2\times 2\times\{1,2,3,4,6\}$ and $2\times 3\times\{2,4\}$, with the same four pairs $(A,B)$, the reduced sums are positive, the doubling identity's floating residual is below $10^{-8}$, and the sign of $\Delta$ is the sign of an integer cross product. On every $2\times 2$ torus in that list, the plain sum and the vortex sum match the trace of the $256$-state transfer matrix. On $2\times 3$ at sides $2$ and $4$, the same two sums match $\operatorname{Tr}(T^2)$ and $\operatorname{Tr}(T^4)$ for the transfer matrix in Section 8. The convolution that evaluates those traces agrees with a direct state sum on every recomputed $2\times 2$ side $2$ and side $4$, and the surface enumeration in the same program agrees with a direct sum over links on $2\times 2\times 1$ and $2\times 2\times 2$. On $2\times 2$, powering that matrix through side $8$ reproduces the digits of the steps $2\to 4$ and $3\to 6$. The new step $4\to 8$ has negative $\Delta$ for $(2,1)$, $(3,1)$, and $(5,1)$, and positive $\Delta$ for $(5,4)$. At $(5,1)$ the quotient $\delta(s)/s$ at sides $6$ and $8$ agrees through $3.26005\times 10^{-3}$. The sign is positive for every coupling on $2\times 2$ at side $1$, negative for $(A,B)\in\{(2,1),(3,1),(5,1)\}$ at every longer side that was computed, and positive for $(5,4)$ at every side that was computed. No row has $\Delta=0$. On the shortest $2\times 2$ side, $|\Delta|/\delta$ is larger than $1$ for $(2,1)$ and for $(5,4)$. On $2\times 2$ at $(5,1)$ it falls from $5.429\times 10^{-2}$ at side $1$ to $1.254\times 10^{-3}$ at side $3$. Among the sixteen doubling rows, three have $|\Delta|/(\delta(p+p^v))>1$, the largest being $1.189$ at $2\times 2$, side $3$, $(5,1)$. The side-$8$ rows do not print $p$ or $p^v$, so they are not in that count. None of these rows is a counter-model to the linear upper bound. The planes are $2\times 2$ and $2\times 3$ only, so the rows do not test exponential smallness in the area of a large plane.

**Finite exponential sums.** Suppose that, as functions of one side $s\ge 1$,
$$
Z(s)=\sum_{i=1}^{N} m_i\lambda_i^s,\qquad Z^v(s)=\sum_{j=1}^{M} n_j\mu_j^s,
$$
with positive integer weights, $\lambda_1>\lambda_2\ge\cdots>0$, and $\mu_1>\mu_2\ge\cdots>0$. If $N=1$ or $M=1$, that sum is a single term. Let $\sigma=\log(\lambda_1/\mu_1)$, $c=\log(m_1/n_1)$, $R_Z=(\sum_{i\ge 2}m_i)/m_1$ (and $R_Z=0$ if $N=1$), $R_v$ in the same way, and $q=\max\{\lambda_i/\lambda_1,\mu_j/\mu_1\}$ over the terms after the first, or $q=0$ if both sums have one term. Then $q<1$. Whenever $R_Z q^s\le 1/2$ and $R_v q^s\le 1/2$,
$$
\delta(s)=\sigma s+c+\rho(s),\qquad |\rho(s)|\le 2(R_Z+R_v)q^s,
$$
and $|\Delta(s)+c|\le 6(R_Z+R_v)q^s$. In particular $\Delta(s)\to -c$. A bound $|\Delta|\le C$ with $C$ independent of the side is therefore available for large $s$ as soon as $C\ge |c|$, and the series of $\varepsilon_k=C/(2^{k+1}\theta)$ sums to at most $C/\theta$. Substituting that series into the sufficient bound produces a factor $2^{a}$ in front of $C$, not in front of a multiple of $\theta$, unless $C$ itself is of order $\theta$. The expansion $\delta(s)=\sigma s+c+\rho(s)$ keeps the coefficient $\sigma$. The missing step for the shape in the packet is a bound on $|\sigma|$ and $|c|$ by a multiple of $\exp(-c_{\mathrm{plane}} x_1 x_2)$. The trace hypothesis does not give it. The lemma uses no step that is true for $SU(2)$ and false for $U(1)$. A Wilson slice is not a finite matrix, so the lemma does not apply to the Wilson theory. It is not applied here as a theorem about the three-dimensional rows either: those transfer matrices have positive entries, and this note does not prove that the leading eigenvalue is simple.

**Conjecture, not a theorem.** Conditional on the seed, the bound $\delta\le C\,\ell_3\ell_4\exp(-c\,x_1 x_2/t^2)$ on the dyadic boxes stands or falls with a bound of that order on the leading coefficient $\sigma$ and the constant $c$ in every transverse direction, after the identity has removed the doubling. The $\mathbb Z_2$ tables contain no counter-model. On $2\times 2$ at $(5,1)$, $|\Delta|$ is still decreasing at side $4$, and the quotients $\delta(s)/s$ at sides $6$ and $8$ agree through $3.26005\times 10^{-3}$. That pattern is compatible with $\Delta$ tending to a constant. It does not identify the constant, and it is not a proof. The tables do not prove the bound. The additive upper bound remains a conjecture.

## Labels

| Statement | Label |
|---|---|
| The doubling identity and both orders of the dyadic expansion | **conjectured**: a paper proof |
| The sufficient bound with summable $\varepsilon_k,\varepsilon'_r$ | **conjectured**: a paper proof; not shown to hold for Wilson |
| The constant-ratio sequence grows faster than every fixed multiple of $2^k$ | **conjectured**: a paper proof; $3^{10}>50\cdot 2^{10}$ is **reproduced** |
| The floating-point check of the identity | **reproduced** on the four spectra in `doubling_identity.rs` |
| Neither cost dominates, and no constant $C$ gives the bound with factor $\delta(p+p^v)$ | **conjectured**: a paper proof; the two sign comparisons are **reproduced** in `cost_sign.rs` |
| At side $s$, on $Z=1+2\gamma^s$ and $Z^v=1$, the ratio equals $1/\log(1+2\gamma^s)$ | **conjectured**: a paper proof; the arguments $2$ and $3/2$ at $\gamma=1/2$ are **reproduced** in `ratio_side.rs` |
| On the gas of lines, $\Delta_3=\Delta_4=0$ and $\delta$ is linear in $\ell_3\ell_4$ | **conjectured**: a paper proof |
| The product extension is that gas, with $\gamma=(B/A)^P$ | **conjectured**: a paper proof; the pure-exponential integer test is **reproduced** |
| The spectator extension has $\Delta=-\delta$ at every transverse side | **conjectured**: a paper proof; $\Delta/\delta=-1$ is **reproduced** on the printed rows |
| The sixteen three-dimensional signs and the positivity of the reduced sums | **reproduced** in `z2_tables.rs` |
| The $2\times 3$ sums at sides $2$ and $4$ equal the transfer traces | **reproduced** in `z2_transfer.rs`; the trace identities are **conjectured** as a rearrangement |
| The $2\times 2$ step $4\to 8$, and the digit match on steps $2\to 4$ and $3\to 6$ | **reproduced** in `z2_side8.rs` |
| The floating magnitudes on those rows | **reproduced** as output of `ln_ratio`; not an integer proof |
| $\delta=\sigma s+c+\rho$ and $|\Delta+c|\le 6(R_Z+R_v)q^s$ for a finite positive exponential sum | **conjectured**: a paper proof; the pair $5\cdot 4^s+1$ and $2\cdot 3^s$ is a hand check |
| The Wilson bound with exponential smallness in the plane area | **conjectured** as a statement of what is missing; not proved |
| The seed, a mass gap, confinement | not addressed (open) |

## 1. The identity

Expand the right-hand side:
\begin{align*}
2\delta(x)+\Delta_j(x)
&=2\log Z(x)-2\log Z^v(x)\\
&\qquad+2\log Z^v(x)-\log Z^v(D_jx)\\
&\qquad-2\log Z(x)+\log Z(D_jx)\\
&=\log Z(D_jx)-\log Z^v(D_jx)=\delta(D_jx).
\end{align*}
The terms $2\log Z(x)$ and $2\log Z^v(x)$ cancel. The sign is $\Delta_j=p_j^v-p_j$, not the opposite. Nothing in the cancellation requires $Z^v<Z$, so $\delta$ may have either sign.

`notes/YM-R107b-seed-implies-tube-area-law.md`, line 122, displays the same identity with the names $q_j^v$ and $q_j^0$ for these two costs. `notes/YM-R112r-codex-review.md`, in the section "Entropy and infinite transverse volume", displays it with $p_j^v$ and $p_j$. Both were read. The expansion above is the derivation; the citations are not used as the proof.

## 2. Iteration

Proceed by induction on $a$ at $b=0$. The case $a=0$ is $\delta(\beta)=\delta(\beta)$. If the formula holds at transverse sides $(2^am,m)$, one doubling of side $3$ multiplies that value by $2$ and adds $\Delta_3$ at that box. The powers of $2$ in the sum each gain one factor of $2$, and the new term has power $2^0$. This is the formula at $a+1$. The same induction in $b$, starting from the box with side $3$ already equal to $2^am$, gives the second sum and the factor $2^b$ on everything that was already present.

The coefficient of $\Delta_3(x_1,x_2,2^km,m)$ is $2^b\cdot 2^{a-1-k}=2^{a+b-k-1}$. The coefficient of $\Delta_4(x_1,x_2,2^am,2^rm)$ is $2^{b-1-r}$. Under the stated size of each $\Delta$, the first coefficient times $2^{k+1}$ equals $2^{a+b}$, and the second times $2^{a+r+1}$ equals $2^{a+b}$. Adding the resulting terms to $2^{a+b}C_0\theta$ gives the bound. These two arithmetic identities are the content of the integer check in the program.

The other order needs positivity at $(x_1,x_2,m,2^rm)$ for $0\le r\le b$ and at $(x_1,x_2,2^km,2^bm)$ for $0\le k\le a$. The same induction, with the two sides exchanged, gives
\begin{align*}
\delta(x_1,x_2,2^am,2^bm)
&=2^{a+b}\delta(\beta)
+\sum_{r=0}^{b-1}2^{a+b-1-r}\Delta_4(x_1,x_2,m,2^rm)\\
&\qquad+\sum_{k=0}^{a-1}2^{a-1-k}\Delta_3(x_1,x_2,2^km,2^bm).
\end{align*}
Both expressions equal $\delta$ at the final box. A difference $\Delta_4$ in the first expansion is taken at side $3$ already equal to $2^am$. The same index in the second expansion is taken at side $3$ still equal to $m$. The paper argument for the sufficient bound covers the first list of boxes only. It is not restated for the second list. The argument is labeled conjectured in the table above.

## 3. What the constant ratio does not give

YM-R107b, line 122, says that the doubling strategy needs $\delta(D_jx)\le C\,\delta(x)$, that is $\Delta_j\le C'\delta$, and that this would give an area law uniform in the width. The two constants are related by $C'=C-2$ once the identity is substituted. For the linear bound in Section 5 of YM-R112, a constant $C>2$ is not enough. After $k$ doublings of one side, $\delta\le C^k\delta_{\mathrm{start}}=(2^k)(C/2)^k\delta_{\mathrm{start}}$. The second factor is a positive power of the enlarged side. The linear factor $2^k$ is what $\ell/m$ already supplies; the extra power remains. The sequence with $\eta=1$ is the case $C=3$. It is an observation about this sufficient condition, not a counter-model in the trace class, and it does not show that the linear bound itself is false.

If $C=2$, then $\Delta_j\le 0$ along the chain, and the iteration gives $\delta\le 2^{a+b}\delta(\beta)$ with no extra power. Summable relative errors, as in the Result, are a way to allow some positive $\Delta_j$ and still keep a prefactor independent of $a$ and $b$. Whether either condition holds for the Wilson theory is open.

The argument uses no step that is true for $SU(2)$ and false for $U(1)$. The identity is algebraic. Any distinction between the groups would have to appear in a bound on $\Delta_j$, which is not proved here.

## 4. The trace structure does not order the costs

As functions of one transverse side $s$, take positive integer weights and positive eigenvalues. The sector split forces the weight of each exponential in $Z^v$ to be at most its weight in $Z$, because those weights are $A_0-A_1$ and $A_0+A_1$ with $A_0,A_1$ nonnegative. That modewise comparison does not order the purity costs.

For $0<\gamma\le 1/2$ put $Z(s)=1+2\gamma^s$ and $Z^v(s)=1$. Then $A_0=1+\gamma^s$ and $A_1=\gamma^s$, both with positive integer weights. The vortex partition function is a single exponential of weight $1$, so $p^v=0$. The identity gives $\Delta=\delta(2s)-2\delta(s)=-p$. Hence $\Delta<0$ whenever $p>0$, which is the comparison $(1+2\gamma^s)^2>1+2\gamma^{2s}$. At $s=1$ and $\gamma=1/2$ this is $8/3>1$, checked as $8>3$. Also $\delta(s)=\log(1+2\gamma^s)$. The elementary inequality $\log(1+u)<u$ for $u>0$, with $u=2\gamma^s$, gives
$$
\frac{|\Delta|}{\delta\,(p+p^v)}=\frac1{\delta(s)}>\frac1{2\gamma^s}.
$$
The right-hand side is arbitrarily large as $\gamma\to 0$. No constant $C$ works for the whole class.

For the opposite sign, take eigenvalues $1$ and $100$ and integer weights $(200,2)$ for $Z$ and $(200,0)$ for $Z^v$, at side $s=1$. Then $Z(1)=400$, $Z(2)=20200$, $Z^v(1)=Z^v(2)=200$, and
$$
A_0=200+100^s,\qquad A_1=100^s.
$$
The weight $0$ means that the second exponential is absent from $Z^v$. The comparison $p^v>p$ is $200^2\cdot 20200>400^2\cdot 200$, that is $808000000>32000000$. Thus $\Delta>0$ for this pair. The same algebraic identity was used; the integer line only fixes the sign.

Nothing here distinguishes $SU(2)$ from $U(1)$. Both witnesses are abstract traces.

## 5. The gas of lines has vanishing cost difference

Fix $0<\gamma<1$ and set $Z=(1+\gamma)^{\ell_3\ell_4}$ and $Z^v=(1-\gamma)^{\ell_3\ell_4}$, the dilute gas of Section 5 of YM-R112 at a fixed plane. In the side $\ell_3$,
$$
Z=\big((1+\gamma)^{\ell_4}\big)^{\ell_3},\qquad Z^v=\big((1-\gamma)^{\ell_4}\big)^{\ell_3}.
$$
Each is one exponential of weight $1$, so $p_3=p_3^v=0$ and $\Delta_3=0$. The same holds for side $4$. The identity therefore says that doubling either transverse side exactly doubles $\delta$. Explicitly
$$
\delta=\ell_3\ell_4\log\frac{1+\gamma}{1-\gamma},
$$
which is linear in the transverse area. If $\gamma=\alpha^{x_1x_2}$ with $0<\alpha<1$, write $f(\gamma)=\log\frac{1+\gamma}{1-\gamma}$ and $g(\gamma)=\frac{2\gamma}{1-\gamma}$. Then $f(0)=g(0)=0$ and $f'(\gamma)=\frac{2}{1-\gamma^2}<\frac{2}{(1-\gamma)^2}=g'(\gamma)$ for $\gamma\in(0,1)$. Both derivatives equal $2$ at $\gamma=0$; they do not vanish. Integrating the comparison gives $f(\gamma)\le g(\gamma)$. Hence $\delta\le \ell_3\ell_4\cdot 2\alpha^{x_1x_2}/(1-\alpha^{x_1x_2})$. That is the shape in the packet for this one family, with $\Delta_j=0$, hence with every allowance $\varepsilon_k=\varepsilon'_r=0$. It does not use the seed. It is not a statement about the Wilson theory. The product extension of Section 6 is this row. The spectator extension and the three-dimensional rows are not.

## 6. The product extension is the gas

The weight of a plaquette is $A+B\sigma$ with integers $A>B>0$, so the two Boltzmann weights $A+B$ and $A-B$ are positive. The reduced sums omit the universal factor $2^{\#\mathrm{links}}$.

Take both sides of the two-dimensional torus at least $2$. Each link then lies in exactly two plaquettes, and those two plaquettes are distinct. A set $S$ of plaquettes has vanishing boundary when every link lies in an even number of members of $S$, hence in both of its plaquettes or in neither. If a closed set contains one plaquette, it contains the plaquette across each edge, and the dual graph is connected, so the set is the full set. The only closed sets are the empty set and the full set. Expand $\prod_p(A+B\sigma_p)$ as a sum over sets $S$, with coefficient $A^{P-|S|}B^{|S|}$ times $\prod_{p\in S}\sigma_p$. Summing over link values, a link that occurs to an odd power contributes zero, and a closed set contributes $2^{\#\mathrm{links}}$. The reduced untwisted sum is therefore $A^P+B^P$. Reversing the sign of $B$ on one plaquette changes the sign of the full-set term and leaves the empty set unchanged, so the reduced twisted sum is $A^P-B^P$. Both are positive because $A>B>0$. On a side of length $1$ a plaquette can use the same link twice, so this incidence count is not the argument used there. The program compares the same two formulas with a direct sum over link configurations on $1\times 1$, $2\times 2$, and $3\times 2$, for $(A,B)\in\{(2,1),(5,4)\}$, with and without the twist. The product rows below use $2\times 2$ and $3\times 2$ only. The couplings $(3,1)$ and $(5,1)$ use the same closed form and were not summed link by link.

Let $z=A^P+B^P$ and $z_v=A^P-B^P$. The product extension places an independent copy at each site of a transverse rectangle. Then $Z=z^{\ell_3\ell_4}$ and $Z^v=z_v^{\ell_3\ell_4}$. In either transverse side this is one exponential of weight $1$, so both purity costs vanish and $\Delta=0$. The integer test is $S(\ell)^2=S(2\ell)$. Set $\gamma=(B/A)^P$. Then $0<\gamma<1$ and
$$
\frac{z}{z_v}=\frac{1+\gamma}{1-\gamma}.
$$
Hence $\delta=\ell_3\ell_4\log((1+\gamma)/(1-\gamma))$, which is the gas of Section 5. The comparison with $2\gamma/(1-\gamma)$ applies unchanged. For $P=4$ and $(A,B)=(2,1)$, the one-cell value is $\log(17/15)$. The first product row of the transcript prints $\delta=1.251631429540\times 10^{-1}$, and $\log(17/15)$ begins with the same digits. That numerical agreement is a check of the logarithm, not a second derivation.

The trace representation is legitimate and degenerate: the transfer operator in a transverse direction is multiplication by $z$ or $z_v$, raised to the other transverse side, on a one-dimensional space. Nothing in the construction uses a non-abelian structure.

## 7. The spectator extension

Keep one copy of the two-dimensional theory and let every link in the other directions be free, with no plaquette weight on those directions. The free-link factor is a power of $2$ linear in each transverse side, and it is the same for $Z$ and for $Z^v$. It cancels in $\delta$, in $p$, and in $p^v$. The reduced sums may therefore be taken equal to $z$ and $z_v$ at every transverse length. Then $\delta=\log(z/z_v)$ does not depend on the side $s$, and
$$
\Delta(s)=\delta(2s)-2\delta(s)=-\delta(s).
$$
So $\Delta/\delta=-1$ at every $s$, with $p=\log z$ and $p^v=\log z_v$. The program prints this ratio as $-1$ up to the last digits of the logarithm. The check $\log z_v-\log z+\delta$ is a test that the two calls of the logarithm agree. The identity $\Delta=-\delta$ is the algebraic line above.

Both functions are single exponentials. If the free-link eigenvalue is $\lambda$, then $Z(s)=z\lambda^s=\operatorname{Tr}(T^s)$ for $T=\lambda\,\mathrm{Id}$ on a space of dimension $z$, and likewise for $Z^v$ with dimension $z_v$. The multiplicity is the whole two-dimensional sum. There is no gas of transverse excitations, because there are no transverse plaquettes.

This is not a counter-model to the sufficient condition. Here $|\Delta|=\delta$ is independent of the step $k$. Take the base value $\theta=\delta$ and $C_0=1$, which matches $\delta(\beta)=\theta$. The allowance $|\Delta|\le\varepsilon_k 2^{k+1}\theta$ holds with $\varepsilon_k=2^{-(k+1)}$. The series sums to $1$. The resulting upper bound is a constant times $\ell_3\ell_4\,\theta$, while the true $\delta$ equals $\theta$. The bound holds, and it is loose by the transverse area. The constant-ratio obstruction of Section 3 required a positive ratio $\eta$. The spectator has $\eta=-1$, so the factor $2+\eta$ equals $1$ and $\delta$ does not grow.

The same one-cell value is exponentially small in the plane area in the sense of Section 5: $\delta=\log((1+\gamma)/(1-\gamma))$ with $\gamma=(B/A)^P$. The spectator therefore satisfies an upper bound of the packet's shape for a trivial reason. It does not test growth in the transverse sides. It is an abelian theory. It is not a Wilson theory.

## 8. Three-dimensional tori

The lattice is an $n_0\times n_1\times n_2$ torus. The vortex reverses the sign of $B$ on every plaquette of the $01$-plane at spatial position $(0,0)$, one plaquette for each site of the third side. The defect is constant along the side that is doubled, so a transfer matrix in that direction does not depend on the length. Temporal plaquettes are not twisted. This is the three-dimensional analog of one transverse doubling. It is not a four-dimensional Wilson theory, and the group is $\mathbb Z_2$.

Closed surfaces are the kernel of the plaquette boundary over $\mathrm{GF}(2)$. The program builds that kernel by elimination, enumerates it by a Gray code, and stops if the dimension exceeds $26$. On each of the seven shapes below, the dimension equals the volume plus $2$, a link coboundary meets the kernel evenly, and the Gray code visits $2^{\dim}$ surfaces. The equality with the volume plus $2$ is a check on these shapes, not a theorem for every torus. A cube boundary is a $2$-cycle. On a side of length $1$ the opposite faces of the unit cube coincide, so the program does not require the cube to be closed when a side equals $1$, and it does not use the cube as the coboundary test.

The full partition function is $2^{\#\mathrm{links}}$ times the reduced sum. The number of links is $3 n_0 n_1 n_2$, hence doubles when $n_2$ doubles. The power of $2$ cancels in $\delta$, in $p$, and in $p^v$. The reduced sums determine those three quantities. Positivity of both reduced sums was checked for every shape and every coupling before a row was printed. The sign of $\Delta$ is the sign of $Z^v(s)^2 Z(2s)-Z(s)^2 Z^v(2s)$, computed on the reduced integers. The floating residual of $\delta(2s)-2\delta(s)-\Delta$ tests the logarithm only. Every printed residual has absolute value below $10^{-8}$, which is the acceptance test in the program. No row failed.

The trace representation was checked before the magnitudes were used, on the shapes where a second method fits. A direct sum over the $3\times\mathrm{volume}$ links matches the surface sum on $2\times 2\times 1$ and $2\times 2\times 2$, for $(2,1)$ and $(5,4)$, with and without the vortex. A transfer matrix with $256$ states, all entries positive because $A>B>0$, matches the unreduced surface sum on $2\times 2\times\{1,2,3,4,6\}$ for all four couplings, with and without the vortex. The side-$3$ trace is $\sum_{ij} T_{ij}(T^2)_{ji}$. The side-$6$ trace is $\operatorname{Tr}((T^2)^3)$, and $T^2$ is the same integer matrix already used for sides $2$ and $4$. The sixteen printed rows were not changed by those two extra traces. The $2\times 3$ rows are checked separately below.

The sixteen doubling rows, copied from the transcript, are as follows. The column $n\to N$ is the side being doubled. The column "triple" is $|\Delta|/(\delta(p+p^v))$.

| Plane | $A$ | $B$ | $n\to N$ | $\delta$ | $\Delta$ | $\Delta/\delta$ | triple | sign |
|---|---|---|---|---|---|---|---|---|
| $2\times 2$ | $2$ | $1$ | $1\to 2$ | $1.251631429540\times 10^{-1}$ | $+2.357917588982\times 10^{-1}$ | $+1.883875343278$ | $4.887767881079\times 10^{-1}$ | positive |
| $2\times 2$ | $3$ | $1$ | $1\to 2$ | $2.469261259037\times 10^{-2}$ | $+1.114296376247\times 10^{-2}$ | $+4.512671035390\times 10^{-1}$ | $2.218939521932\times 10^{-1}$ | positive |
| $2\times 2$ | $5$ | $1$ | $1\to 2$ | $3.200002730671\times 10^{-3}$ | $+1.737281801938\times 10^{-4}$ | $+5.429000998301\times 10^{-2}$ | $7.756000136802\times 10^{-2}$ | positive |
| $2\times 2$ | $5$ | $4$ | $1\to 2$ | $8.702609818957\times 10^{-1}$ | $+1.215649395023$ | $+1.396879120531$ | $3.275502935702\times 10^{-1}$ | positive |
| $2\times 2$ | $2$ | $1$ | $2\to 4$ | $4.861180448063\times 10^{-1}$ | $-9.339216742916\times 10^{-2}$ | $-1.921182898413\times 10^{-1}$ | $1.345258636993\times 10^{-1}$ | negative |
| $2\times 2$ | $3$ | $1$ | $2\to 4$ | $6.052818894321\times 10^{-2}$ | $-8.078656932463\times 10^{-3}$ | $-1.334693317859\times 10^{-1}$ | $5.862930040815\times 10^{-1}$ | negative |
| $2\times 2$ | $5$ | $1$ | $2\to 4$ | $6.573733641536\times 10^{-3}$ | $-1.067775233979\times 10^{-4}$ | $-1.624305595883\times 10^{-2}$ | $6.215630503888\times 10^{-1}$ | negative |
| $2\times 2$ | $5$ | $4$ | $2\to 4$ | $2.956171358814$ | $+1.157003589134$ | $+3.913858327881\times 10^{-1}$ | $9.977912349359\times 10^{-2}$ | positive |
| $2\times 2$ | $2$ | $1$ | $3\to 6$ | $7.075027981747\times 10^{-1}$ | $-1.678132885037\times 10^{-1}$ | $-2.371909891192\times 10^{-1}$ | $4.387692793754\times 10^{-1}$ | negative |
| $2\times 2$ | $3$ | $1$ | $3\to 6$ | $8.589653391349\times 10^{-2}$ | $-2.790369267026\times 10^{-3}$ | $-3.248523706249\times 10^{-2}$ | $1.181448574436$ | negative |
| $2\times 2$ | $5$ | $1$ | $3\to 6$ | $9.786288746671\times 10^{-3}$ | $-1.226793774570\times 10^{-5}$ | $-1.253584281363\times 10^{-3}$ | $1.188565101433$ | negative |
| $2\times 2$ | $5$ | $4$ | $3\to 6$ | $5.041513459479$ | $+8.789740166036\times 10^{-1}$ | $+1.743472518061\times 10^{-1}$ | $4.806520128712\times 10^{-2}$ | positive |
| $2\times 3$ | $2$ | $1$ | $2\to 4$ | $2.031114134804\times 10^{-1}$ | $-3.837909667738\times 10^{-2}$ | $-1.889558839641\times 10^{-1}$ | $1.320137791373\times 10^{-1}$ | negative |
| $2\times 3$ | $3$ | $1$ | $2\to 4$ | $7.626411108573\times 10^{-3}$ | $-1.400189370714\times 10^{-3}$ | $-1.835974157149\times 10^{-1}$ | $9.927615171408\times 10^{-1}$ | negative |
| $2\times 3$ | $5$ | $1$ | $2\to 4$ | $2.667778016737\times 10^{-4}$ | $-6.188454539202\times 10^{-6}$ | $-2.319703701124\times 10^{-2}$ | $1.152783637518$ | negative |
| $2\times 3$ | $5$ | $4$ | $2\to 4$ | $2.551299513474$ | $+1.557222627245$ | $+6.103644903395\times 10^{-1}$ | $1.410496820651\times 10^{-1}$ | positive |

The values of $p$ and $p^v$ are on the same lines of `ledger/evidence/YM-R116/z2_tables.txt`. Every one of those sixteen lines has `p_zero=no` and `pv_zero=no`.

Reading, and nothing further. The difference $\Delta$ is not zero on any computed row, so these lattices are not the gas. The sign is not a function of the coupling alone and not a function of the side alone. The ratio $\Delta/\delta$ is not constant on any of the four $2\times 2$ couplings. On $(2,1)$ and on $(5,4)$ it decreases at every computed step. On $(3,1)$ and on $(5,1)$ it decreases from side $1$ to side $2$ and then moves back toward zero. A fixed positive $\eta$ with $\Delta=\eta\delta$ at every step is not what these rows do. The obstruction of Section 3 is not realized here.

The identity gives the free energy at the doubled side without a second sum. On $2\times 2$ at $(5,1)$,
$$
\frac{\delta(1)}{1}=3.200002730671\times 10^{-3},\qquad
\frac{\delta(2)}{2}=3.286866820768\times 10^{-3},
$$
and $\delta(4)=2\delta(2)+\Delta(2)$ gives $\delta(4)/4=3.260172439919\times 10^{-3}$. From the side-$3$ row, $\delta(6)=2\delta(3)+\Delta(3)$ gives $\delta(6)/6=3.260051592599\times 10^{-3}$. The two derived quotients agree through $3.260\times 10^{-3}$ on this one plane. That agreement is not a proof that a limit exists. On $2\times 2$ at $(5,4)$ the same arithmetic gives the quotients $0.8703$, $1.4781$, $1.6805$ at side $3$, $1.7673$ at side $4$, and $1.8270$ at side $6$. They are still rising, and they are of order one. On a fixed plane, a bound $\delta\le C'\ell$ can hold with $C'$ of order one. These quotients do not say that the linear upper bound fails, and they do not exhibit exponential smallness in a large area. The largest plane in the table is $2\times 3$.

On $2\times 2$ at $(2,1)$, the printed ratio $\Delta/\delta$ at side $1$ is $+1.883875343278$, so $\delta(2)/\delta(1)=2+\Delta/\delta=3.883875343278$. At side $2$ the printed ratio is $-1.921182898413\times 10^{-1}$, so $\delta(4)/\delta(2)=1.807881710159$. The absolute differences $|\Delta|$ on the three rows are $2.358\times 10^{-1}$, $9.339\times 10^{-2}$, and $1.678\times 10^{-1}$. They drop after the first step and then rise. They are not monotone, and they are not a fixed fraction of $\delta$.

The triple ratio exceeds $1$ on three rows: $1.181$ and $1.189$ on $2\times 2$ at side $3$ for $(3,1)$ and $(5,1)$, and $1.153$ on $2\times 3$ at $(5,1)$. Section 4 already showed that no constant $C$ bounds this ratio on the whole abstract class. These three rows are finite instances above $1$. They are not the unbounded family of Section 4, whose ratio at side $s$ is $1/\log(1+2\gamma^s)$.

The slice for the third side has $n_0 n_1$ sites and $2 n_0 n_1$ spatial links. Write $s$ for a spatial configuration and
$$
T(s,s')=W(s)\,\Gamma(s\oplus s').
$$
$W(s)$ is the product of the weights of the $01$-plaquettes on that slice. $\Gamma(\mu)$ sums, over the temporal links between two slices, the product of the temporal-plaquette weights. That product depends on the two spatial configurations only through $\mu=s\oplus s'$. The vortex flips the favorable sign of the single $01$-plaquette at spatial position $(0,0)$ inside $W$, on every slice. It does not appear in $\Gamma$. Expanding the trace gives
$$
\operatorname{Tr}(T^2)=\sum_{s,\mu} W(s)\,W(s\oplus\mu)\,\Gamma(\mu)^2.
$$
For the fourth power set $K(a,c)=\sum_b W(b)\,\Gamma(a\oplus b)\,\Gamma(b\oplus c)$. Then
$$
\operatorname{Tr}(T^4)=\sum_{a,c} W(a)\,W(c)\,K(a,c)^2.
$$
These are rearrangements of finite sums. On a $2\times 2$ slice there are $256$ states. The program evaluates both right-hand sides by the direct sum and by the Walsh form of the same convolution. The integers agree for every coupling in $\{(2,1),(3,1),(5,1),(5,4)\}$, with and without the vortex. On a $2\times 3$ slice there are $4096$ states. The same Walsh evaluation agrees with $2^{3 n_0 n_1 n_2}$ times the reduced surface sum, at sides $2$ and $4$, for those four couplings, with and without the vortex. Before dividing, the program checks that the trace is divisible by that power of two. The surface routine in this program agrees with a sum over all link configurations on $2\times 2\times 1$ and $2\times 2\times 2$, for $(2,1)$ and $(5,4)$, with and without the vortex. The eight doubling rows printed from these transfer integers reproduce the digits already copied above for the step $2\to 4$, including every $2\times 3$ row. No sign changes.

The triple ratio $1.153$ on $2\times 3$ at $(5,1)$ is one of those transfer-checked rows. It remains a finite instance above $1$, not the unbounded family of Section 4.

The same $256$-state matrix was squared through side $8$. The program stores $T^2$ in $128$-bit words and the higher squares in fixed limbs, and it divides by $2^{12n}$ only after the low bits of the trace are zero. On a $2\times 2\times n$ torus the number of links is $12n$, which equals three times the volume. The $2\times 3$ program divides by $2^{3\cdot\mathrm{volume}}$, hence by $2^{18n}$ on that plane, and it makes the same low-bit test before the shift. The surface comparison on $2\times 2\times\{1,2,3,4,6\}$ does not divide: it multiplies the reduced sum by $2^{3\cdot\mathrm{volume}}$ and compares integers. The steps $2\to 4$ and $3\to 6$ reprint the digits in the table above, including $\Delta/\delta$. The new step $4\to 8$ is as follows.

| $A$ | $B$ | $\delta(4)$ | $\Delta(4)$ | $\Delta/\delta$ | sign |
|---|---|---|---|---|---|
| $2$ | $1$ | $8.788439221833\times 10^{-1}$ | $-1.109813570922\times 10^{-1}$ | $-1.262810770956\times 10^{-1}$ | negative |
| $3$ | $1$ | $1.129777209540\times 10^{-1}$ | $-6.327852327967\times 10^{-4}$ | $-5.600973603058\times 10^{-3}$ | negative |
| $5$ | $1$ | $1.304068975967\times 10^{-2}$ | $-9.693652513399\times 10^{-7}$ | $-7.433389408109\times 10^{-5}$ | negative |
| $5$ | $4$ | $7.069346306763$ | $+5.402240265010\times 10^{-1}$ | $+7.641781899752\times 10^{-2}$ | positive |

The quotients $\delta(4)/4$ and $\delta(8)/8$ print as $2.197109805458\times 10^{-1}$ and $2.058383109093\times 10^{-1}$ at $(2,1)$; $2.824443023849\times 10^{-2}$ and $2.816533208439\times 10^{-2}$ at $(3,1)$; $3.260172439918\times 10^{-3}$ and $3.260051269262\times 10^{-3}$ at $(5,1)$; $1.767336576691$ and $1.834864580003$ at $(5,4)$. The value $3.260172439918\times 10^{-3}$ agrees with the reconstructed quotient $3.260172439919\times 10^{-3}$ in the paragraph above through the first eleven digits after the leading $3$. The reconstruction used already rounded logarithms. The direct trace is the source of the new digits.

At $(5,1)$ the printed quotients are $3.260172439918\times 10^{-3}$ and $3.260051269262\times 10^{-3}$. Eight times their difference is $9.69365248\times 10^{-7}$. The printed $|\Delta(4)|$ is $9.693652513399\times 10^{-7}$. The two differ by $3.3399\times 10^{-15}$. The identity $\delta(8)=2\delta(4)+\Delta(4)$ rearranges to $8\big(\delta(4)/4-\delta(8)/8\big)=-\Delta(4)$ before any rounding, so the comparison tests the twelve-digit prints. It is not an integer identity, and it does not say that $\Delta$ has reached a limit. The rows show that $|\Delta|$ is still falling: $1.737\times 10^{-4}$ at side $1$, $1.068\times 10^{-4}$ at side $2$, $1.227\times 10^{-5}$ at side $3$, and $9.694\times 10^{-7}$ at side $4$. The quotients $\delta(s)/s$ at sides $4$, $6$, and $8$ share the prefix $3.260\times 10^{-3}$. That pattern is compatible with a later constant and does not identify it. Neither number is a bound in the area of the plane. At $(5,4)$ the quotient is still rising at side $8$, and $\Delta/\delta$ has fallen from $3.914\times 10^{-1}$ at side $2$ to $7.642\times 10^{-2}$ at side $4$. That is not a fixed positive ratio along the chain. The group is $\mathbb Z_2$. This is not a Wilson theory.

## 9. What a finite exponential sum gives

Write $R=R_Z+R_v$ and factor the leading terms:
$$
Z(s)=m_1\lambda_1^s\bigl(1+r_Z(s)\bigr),\qquad
|r_Z(s)|\le R_Z q^s,
$$
and likewise for $Z^v$, on every $s\ge 1$. The bound on $r_Z$ is the sum of the remaining weights. Assume $R_Z q^s\le 1/2$ and $R_v q^s\le 1/2$. For $0\le u\le 1/2$, $0\le\log(1+u)\le u\le 2u$. For $-1/2\le u<0$,
$$
-\log(1+u)=\int_0^{-u}\frac{dt}{1-t}\le\frac{-u}{1+u}\le 2(-u),
$$
because $1-t\ge 1+u\ge 1/2$ on that range. Thus $|\log(1+u)|\le 2|u|$ whenever $|u|\le 1/2$. Therefore
$$
\delta(s)=\sigma s+c+\rho(s),\qquad |\rho(s)|\le 2 R q^s.
$$
The identity gives $\Delta(s)=\delta(2s)-2\delta(s)=-c+\rho(2s)-2\rho(s)$, so
$$
|\Delta(s)+c|\le 2R q^{2s}+4R q^s.
$$
For $0\le q\le 1$ and $s\ge 0$ one has $q^{2s}\le q^s$, and the displayed bound becomes $6R q^s$. If both sums have one term, then $R=0$, $\rho=0$, and $\Delta(s)=-c$ at every $s$. The spectator is that case, with $c=\delta$ and $\sigma=0$. The gas is that case with $c=0$ and $\Delta=0$.

The pair $Z(s)=5\cdot 4^s+1$ and $Z^v(s)=2\cdot 3^s$ was not used to choose the constants $2$ and $6$. Here $\sigma=\log(4/3)$, $c=\log(5/2)$, $R_Z=1/5$, $R_v=0$, and $q=1/4$. The remainder $R_Z q^s\le 1/5<1/2$. At $s=1$, $Z(1)=21$, $Z(2)=81$, $Z^v(1)=6$, $Z^v(2)=18$, so
$$
\Delta(1)+c=\log\frac{81}{18}-2\log\frac{21}{6}+\log\frac{5}{2}=\log\frac{45}{49}.
$$
Hence $|\Delta(1)+c|=\log(49/45)$. Since $\log(1+u)<u$ for $u>0$ and $49/45=1+4/45$, this is strictly less than $4/45$. The lemma's allowance at $s=1$ is $6\cdot(1/5)\cdot(1/4)=3/10$, and $4/45<3/10$. The pair is not a gauge theory.

An absolute allowance $|\Delta(s)|\le C$ for every step of a doubling, with the same $C$, may be fed into the sufficient condition. Set $\varepsilon_k=C/(2^{k+1}\theta)$. Then
$$
\sum_{k=0}^{\infty}\varepsilon_k=\frac{C}{\theta}.
$$
One transverse direction, doubled $a$ times from a base whose free energy is at most $C_0\theta$, contributes at most $2^a(C_0+C/\theta)\theta=2^a(C_0\theta+C)$. A second direction with the same absolute allowance adds another $C$. The factor $2^a$ multiplies $C$. If $C$ stays of order one while $\theta$ is exponentially small in the plane area, the coefficient of the linear bound is not exponentially small. The expansion $\delta(s)=\sigma s+c+\rho(s)$ has coefficient $\sigma$ instead. Both $|\sigma|$ and $|c|$ have to be of order $\theta$ before the packet's shape follows. No estimate of that kind is proved here, for $\mathbb Z_2$ or for $SU(2)$.

A transfer matrix of finite size has $Z(s)=\operatorname{Tr}(T^s)$. A Jordan form writes each term as a polynomial in $s$ times an exponential. The lemma uses only pure exponentials, so it requires the leading eigenvalue to be simple, positive, and strictly larger than the others. Every entry of the transfer matrix on the $2\times 2$ slice is positive, so the trace is positive. This note does not prove simplicity, and it does not prove that every eigenvalue is real. The name of a positive-matrix theorem is not used, because no source for it was opened. Complex or repeated eigenvalues, and polynomial factors from a nontrivial Jordan block, are not covered. A logarithmically growing $|\Delta|$ was not analyzed. It is not claimed that such growth is summable in the units of $\theta$.

The three-dimensional rows are compatible with $\Delta$ moving toward a constant on $2\times 2$ at $(5,1)$, where $|\Delta|$ decreases from $1.737\times 10^{-4}$ at side $1$ to $1.227\times 10^{-5}$ at side $3$, while the two derived quotients $\delta(4)/4$ and $\delta(6)/6$ agree through $3.260\times 10^{-3}$. They are compatible with that constant not yet being visible at $(5,4)$, where $\Delta$ stays positive and $\delta/s$ is still rising at side $6$. Compatibility is not an application of the lemma.

## 10. The step that is missing

Conditional on the seed, the question in Section 5 of YM-R112 is an upper bound $\delta\le C\,\ell_3\ell_4\exp(-c\,x_1 x_2/t^2)$ with $C$ and $c$ independent of the transverse sides. The identity of Section 1 writes every dyadic value as the base value plus a weighted sum of $\Delta_j$. Section 9 says that, inside the finite-exponential class, those differences tend to constants $c$, and the free energy tends to $\sigma$ times the transverse volume plus those constants. The missing step is a bound
$$
|\sigma|+|c|\le C_{\star}\exp(-c_{\mathrm{plane}} x_1 x_2)
$$
at the base, uniform in the later transverse sides, with $C_{\star}$ and $c_{\mathrm{plane}}$ independent of those sides. The seed is a bound on a purity cost of $Z$, not a bound on $\sigma$ or on $c$. This note does not derive one from the other.

The tables do not contain a counter-model. Every exactly vanishing case that was computed is the gas, including the product extension. The spectator satisfies the upper bound and does not grow. No three-dimensional row has $\Delta$ equal to a fixed positive fraction of $\delta$ along a chain of doublings. The row $(5,4)$ on a $2\times 2$ plane has $\delta/s$ of order one through side $6$. That is a small plane at a large ratio $B/A$. It does not falsify exponential smallness on a large plane, and it does not confirm it. Passing the $2\times 3$ integers through the transfer trace does not add a counter-model and does not bound $\sigma$ or $c$. The side-$8$ rows on $2\times 2$ do not either. At $(5,1)$, $|\Delta|$ is still falling at side $4$, down to $9.694\times 10^{-7}$, so the rows do not identify $c$. The slope $\delta(s)/s$ stays near $3.260\times 10^{-3}$. At $(5,4)$ the slope is still rising at side $8$. The conclusion of the packet remains this conjecture.

Nothing in Sections 6 through 10 is true for $SU(2)$ and false for $U(1)$. The group that was summed is $\mathbb Z_2$. The finite-exponential lemma applies to any weights of that form. A mechanism for the seed is not proposed.

## Evidence

- `ledger/evidence/YM-R116/doubling_identity.rs`, output `ledger/evidence/YM-R116/doubling_identity.txt`.
- Build and run, from the repository root, with the standard library only:
```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/doubling_identity.rs -o grok-desk/build/doubling_identity
nice -n 19 grok-desk/build/doubling_identity
```
- The output prints `max relative error of the identity = 5.442e-15`, `3^10 = 59049`, `50 * 2^10 = 51200`, and ends with `ALL CHECKS PASSED`. The relative error is a floating-point check, not the proof. The spectra are $Z=1+\lambda^s$ and $Z^v=1+\mu^s$ at $(\lambda,\mu)\in\{(1/2,1/4),(4/5,4/5),(3/10,9/10),(3/2,1/2)\}$ and $s=1,\ldots,6$.
- `ledger/evidence/YM-R116/cost_sign.rs`, output `ledger/evidence/YM-R116/cost_sign.txt`.
```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/cost_sign.rs -o grok-desk/build/cost_sign
nice -n 19 grok-desk/build/cost_sign
```
- That output prints `8 > 3`, `808000000 > 32000000`, and ends with `ALL CHECKS PASSED`.
- `ledger/evidence/YM-R116/ratio_side.rs`, output `ledger/evidence/YM-R116/ratio_side.txt`.
```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/ratio_side.rs -o grok-desk/build/ratio_side
nice -n 19 grok-desk/build/ratio_side
```
- That output prints that at $\gamma=1/2$ the arguments are $2$ and $3/2$, that the argument at side $3$ is $5/4$, that the coefficients times the allowances equal $2^{a+b}$ for $a,b\le 3$, that $3^{10}=59049>51200=50\cdot 2^{10}$, and that $4/45<3/10=6\cdot(1/5)\cdot(1/4)$. It ends with `ALL CHECKS PASSED`.
- `ledger/evidence/YM-R116/z2_tables.rs`, output `ledger/evidence/YM-R116/z2_tables.txt`.
```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/z2_tables.rs -o grok-desk/build/z2_tables
nice -n 19 grok-desk/build/z2_tables
```
- That output ends with `ALL CHECKS PASSED`. The sixteen three-dimensional rows are copied in Section 8. The sign column is the integer cross product. The floating columns come from `ln_ratio`. No external page was opened.
- `ledger/evidence/YM-R116/z2_transfer.rs`, output `ledger/evidence/YM-R116/z2_transfer.txt`.
```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/z2_transfer.rs -o grok-desk/build/z2_transfer
nice -n 19 grok-desk/build/z2_transfer
```
- That output ends with `ALL CHECKS PASSED`. It records the direct-sum match on every $2\times 2$ side $2$ and side $4$, the link-sum match on $2\times 2\times 1$ and $2\times 2\times 2$, and the transfer match on $2\times 3\times 2$ and $2\times 3\times 4$. The eight reprinted doubling rows agree in the printed digits with the step $2\to 4$ of the table in Section 8.
- `ledger/evidence/YM-R116/z2_side8.rs`, output `ledger/evidence/YM-R116/z2_side8.txt`.
```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/z2_side8.rs -o grok-desk/build/z2_side8
nice -n 19 grok-desk/build/z2_side8
```
- That output ends with `ALL CHECKS PASSED`. The steps $2\to 4$ and $3\to 6$ match the digits in Section 8. The step $4\to 8$ is copied there. No external page was opened.

## Not done, not checked

- Any inequality between $p_j^v$ and $p_j$ that uses more than the sector split and one transverse trace. Section 4 uses only that.
- The conclusion of the packet is the conjecture in Section 10. It is not a lemma for the Wilson theory, and it is not a counter-model. The additive upper bound stays open.
- Simplicity of the leading eigenvalue of the three-dimensional transfer matrix. The matrices have positive entries. That fact was not turned into a spectral gap.
- A side longer than $4$ on the $2\times 3$ plane. Side $8$ on the $2\times 2$ plane is in Section 8.
- The couplings $(3,1)$ and $(5,1)$ in two dimensions, as direct link sums. They use the closed form of Section 6.
- A four-dimensional $\mathbb Z_2$ torus, and a plane larger than $2\times 3$.
- Jordan blocks and complex eigenvalues. Section 9 does not include them.
- Whether $C_0\theta$ at the box $(x_1,x_2,m,m)$ follows from the seed. This note does not assume the seed except inside the conjecture of Section 10, where the seed remains a hypothesis.
- A sufficient bound along the order that doubles side $4$ first. Section 2 writes that expansion and does not feed it into the allowances $\varepsilon_k,\varepsilon'_r$.

## Questions for a reviewer

- The coefficient of $\Delta_3$ is $2^{a+b-k-1}$. Please check that multiplying by the allowance $2^{k+1}\theta$ really cancels to $2^{a+b}\theta$, including the case $a=1$, $k=0$.
- YM-R107b, line 122, asks for $\delta(D_jx)\le C\,\delta(x)$ with a constant $C$. Please check that the reading here, distinguishing that condition from the linear factor in YM-R112 Section 5, matches the sentence on that line.
- Please check $200^2\cdot 20200>400^2\cdot 200$ and the identity $\Delta=-p$ on $Z^v=1$. Those two lines are the sign and the unbounded ratio.
- Please check $(A^P+B^P)/(A^P-B^P)=(1+\gamma)/(1-\gamma)$ at $\gamma=(B/A)^P$, and the spectator identity $\Delta=-\delta$ when $\delta$ is independent of the side.
- Please check $|\log(1+u)|\le 2|u|$ for $|u|\le 1/2$, the passage from $2R q^{2s}+4R q^s$ to $6R q^s$, and $\log(49/45)<4/45<3/10$ on the pair $5\cdot 4^s+1$, $2\cdot 3^s$.
- Please check that $\operatorname{Tr}(T^2)$ and $\operatorname{Tr}(T^4)$ are the two displayed sums, and that the full trace is divided by $2^{\#\mathrm{links}}$ only after the low bits are zero. The $2\times 3$ digits are the transfer integers, not a second copy of the old floating table by hand.

## Self-review

The referee's checks that were actually tried:

- The cancellation was expanded term by term. The two copies of $2\log Z$ and of $2\log Z^v$ cancel, and the remaining terms are $\delta(D_jx)$. Reversing $\Delta_j$ fails that comparison.
- The cases $(a,b)=(1,0)$, $(2,0)$, and $(1,1)$ were expanded by hand from one doubling at a time. They match the sums. An empty sum at $a=0$ or $b=0$ was included. The order that doubles side $4$ first was expanded by hand at $(a,b)=(1,1)$: it equals $4\delta(\beta)+2\Delta_4(\beta)+\Delta_3(x_1,x_2,m,2m)$. The side-$3$-first value at the same $(a,b)$ is $4\delta(\beta)+2\Delta_3(\beta)+\Delta_4(x_1,x_2,2m,m)$. The two expressions meet only because both equal the final $\delta$, not because the summands match.
- The fixed-ratio remark was tested against the claim it actually refutes. It refutes sufficiency of $|\Delta|=\eta\delta$ for a prefactor independent of the number of steps. It does not refute the linear bound inside the trace class, and the note does not say that it does.
- Line by line against the Result: positivity at the named boxes, the definitions of $\delta$, $p_j$, $p_j^v$, and $\Delta_j$, the order of doubling, the allowances on $\Delta_3$ and $\Delta_4$, and the independence of the sums of $\varepsilon$ are each used. The seed is not used. The threshold $1/19$ is not used. The factors $40$ and $44$ are not used.
- A proof that $v_i\le z_i$ modewise implies $p^v\le p$ was tried and dropped. Increasing the weight on a large eigenvalue can purify, so decreasing that weight can raise the cost. The pair with weights $(200,2)$ and $(200,0)$ is the example that was kept, and the opposite sign is the pure vortex $Z^v=1$. The ratio $1/\delta$ uses $\log(1+u)<u$ and was not replaced by a floating-point value.
- The witnesses were not described as gauge theories, and they were not used as a counter-model to the linear bound under the seed. They answer only the comparison of the two costs.
- For the gas, both transverse costs were expanded as one exponential of weight $1$ before the difference was called zero. The comparison of $\log((1+\gamma)/(1-\gamma))$ with $2\gamma/(1-\gamma)$ uses the derivatives, not a sample of values. The row does not constrain the Wilson theory.
- The product extension was identified with the gas by the algebraic ratio $(A^P+B^P)/(A^P-B^P)$, not by fitting the printed digits. The digits of $\log(17/15)$ were compared with the first product row afterward. Calling the product an independent confirmation of the gas would have been false, and the note does not say that.
- A constant ratio $\Delta/\delta=-1$ was tested as a possible counter-model and rejected. The sufficient condition allows $\varepsilon_k=2^{-(k+1)}$ when $|\Delta|$ equals the base free energy. The obstruction in Section 3 needs $\eta>0$. The spectator has $\eta=-1$.
- The sign column was not read off the floating value of $\Delta$. It is the comparison of $Z^v(s)^2 Z(2s)$ with $Z(s)^2 Z^v(2s)$. The residual tests `ln_ratio` only. An earlier logarithm, which treated a bit-length gap as a power of two, was discarded before this transcript. No magnitude from that discarded run is used.
- The quotients $\delta(s)/s$ at sides $4$ and $6$ were computed from the printed $\delta$ and $\Delta$ by the identity. They are not a second enumeration. The side-$4$ and side-$6$ values at $(5,1)$ agree in the first four significant digits of the quotient. That agreement is not a proof that the limit exists.
- The constants $2$ and $6$ in Section 9 were fixed by the integral bound and by $q^{2s}\le q^s$, and then the pair $21,81,6,18$ was evaluated. It was not used to choose the constants. The inequality $\log(49/45)<4/45$ uses $\log(1+u)<u$ and does not use a decimal expansion of the logarithm.
- Line by line against the new Result sentences: the product claim uses $A>B>0$ and the two closed sets; the spectator claim uses a side-independent $\delta$; the three-dimensional claim uses the sixteen rows and, for the $2\times 3$ sides $2$ and $4$, the transfer match in Section 8; the exponential-sum claim uses a unique positive leading term and the remainder bound $1/2$; the conjecture is labeled as a conjecture and keeps the seed as a hypothesis. No sentence says that the Wilson seed is discharged or that a mass gap is proved.
- The abelian filter was applied to Sections 6 through 10. Each construction is $\mathbb Z_2$ or an abstract weight system. None distinguishes $SU(2)$ from $U(1)$. No infrared mechanism was added.
- The side-$3$ and side-$6$ traces were added after the table was copied. The sixteen `ROW` lines of that transcript match the copied table. A later program evaluates $\operatorname{Tr}(T^2)$ and $\operatorname{Tr}(T^4)$ on $2\times 2$ and on $2\times 3$. On $2\times 2$ the convolution agrees with a direct state sum, and the surface sum agrees with a sum over links on $2\times 2\times 1$ and $2\times 2\times 2$. On $2\times 3$ the convolution agrees with the surface sum. The eight reprinted rows for the step $2\to 4$ match the digits already in the table, including the four $2\times 3$ rows. The match was not used to edit those digits.
- The same $2\times 3$ match was tested as a possible counter-model and rejected. No new row has $\Delta$ equal to a fixed positive fraction of $\delta$ along a doubling chain. The conjecture in Section 10 still carries the seed as a hypothesis. No sentence says that the Wilson seed is discharged or that a mass gap is proved.
- The side-$8$ digits were not typed from the older table. The program recomputed sides $2$, $3$, $4$, and $6$ and required those printed strings to match before the new row was read. The comparison $8\big(\delta(4)/4-\delta(8)/8\big)$ with $|\Delta(4)|$ at $(5,1)$ uses only those printed quotients. It was not used to adjust $\Delta$. The agreement at $10^{-15}$ is last-digit noise of the logarithms, not an integer identity.
- Session 3 read the Result against Section 8 and against `z2_side8.txt` and `z2_transfer.txt`. The sixteen sign strings, the four side-$8$ signs, and the reprinted steps $2\to 4$ and $3\to 6$ match those files. `z2_side8.rs` sets the shift to $12n$ and calls `low_bits_clear` before `shr_bits`. On $2\times 2\times n$ one has $12n=3\cdot\mathrm{volume}$. Side $8$ is a shift by $96$ bits, three whole limbs. `z2_transfer.rs` shifts by $3\cdot\mathrm{volume}$ after the same test, so the $2\times 3$ power is $18n$, not $12n$. `z2_tables.rs` does not divide: for sides $1,2,3,4,6$ it compares the trace with $2^{3\cdot\mathrm{volume}}$ times the reduced sum. The output lines `ALL CHECKS PASSED` are after those assertions. The printed mantissas $3260172439918$ and $3260051269262$ differ by $121170656$; eight times that difference is $969365248$, and $9693652513399-9693652480000=33399$, so the gap is $3.3399\times 10^{-15}$. That gap is the doubling identity on `{:.12e}` prints. An earlier sentence treated it as evidence that $\Delta$ had reached a constant near $10^{-6}$. The correction records that $|\Delta|$ is still falling at side $4$. The gas sentence that said the derivatives at $0$ vanish was false: both equal $2$. The word "proved" on the sufficient bound was replaced by the paper-argument label. No threshold was mixed, and the seed was not discharged.

## Corrections after self-review

2026-12-10. The task stays DONE. This section does not mark it again. No existing note of another author was edited. Lean was not rebuilt. The Wilson seed stays a hypothesis inside the conjecture of Section 10. This is not a mass gap.

The Result previously said that on $Z=1+2\gamma^s$ and $Z^v=1$, with $0<\gamma\le 1/2$, the ratio $|\Delta|/(\delta(p+p^v))$ equals $1/\log(1+2\gamma)$. Section 4 already has $\delta(s)=\log(1+2\gamma^s)$ and $p^v=0$, so the ratio equals $1/\delta(s)=1/\log(1+2\gamma^s)$. The side is part of the value. At $\gamma=1/2$ the arguments $1+2\gamma^s$ equal $2$ at $s=1$ and $3/2$ at $s=2$, and at $s=3$ the argument is $5/4<3/2$. Section 8 named that family without the side and now names it. The integer check is `ledger/evidence/YM-R116/ratio_side.rs`. Its transcript ends with `ALL CHECKS PASSED`.

The same transcript checks arithmetic that was not changed. For $0\le a,b\le 3$, the coefficient $2^{a+b-k-1}$ of $\Delta_3$ times the allowance $2^{k+1}$ equals $2^{a+b}$, and the coefficient $2^{b-1-r}$ of $\Delta_4$ times $2^{a+r+1}$ equals $2^{a+b}$. Empty ranges contribute nothing. $3^{10}=59049>51200=50\cdot 2^{10}$, so a fixed relative bound $\Delta=\delta$ is not a summable allowance. On the pair $5\cdot 4^s+1$ and $2\cdot 3^s$, $\log(49/45)<4/45<3/10$ and $6\cdot(1/5)\cdot(1/4)=3/10$. The doubling identity, the comparison of the gas derivatives, the identification of the product extension with the gas, and the spectator case $\Delta=-\delta$ were re-derived and left in place. At $(5,1)$ the quotients $\delta(6)/6$ and $\delta(8)/8$ share the prefix $3.26005\times 10^{-3}$. Sides $4$, $6$, and $8$ share only $3.260\times 10^{-3}$. Those sentences were left.

The bound on $|\sigma|+|c|$ by a multiple of $\exp(-c_{\mathrm{plane}} x_1 x_2)$, simplicity of the leading eigenvalue, Jordan blocks, and a sufficient bound for the order that doubles side $4$ first stay open. The thresholds $1/80$, $1/45$, $1/19$, and $1/7480$ are not used. The factors $40$ and $44$ are not used. The seed was not discharged.
