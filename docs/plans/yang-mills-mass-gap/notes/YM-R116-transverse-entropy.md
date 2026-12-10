# YM-R116. The transverse doubling identity

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R116.md](../tasks/YM-R116.md). Status: an unreviewed draft. This note derives the doubling identity for the vortex free energy, states a sufficient bound on the cost difference, and shows that the trace structure does not order the two costs. It does not prove that bound, it does not prove the seed, and it is not a mass gap.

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
An empty sum is zero. The same final value is obtained by doubling side $4$ first; that expansion is not written here.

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

**The costs are not ordered.** Let one transverse side vary, and let $Z$ and $Z^v$ be finite sums of real exponentials in that side with positive integer weights. Suppose $A_0=(Z+Z^v)/2$ and $A_1=(Z-Z^v)/2$ are of the same kind. Neither $p^v\le p$ nor $p\le p^v$ holds for every such pair. Section 4 gives one witness for each sign. There is also no constant $C$ such that $|\Delta|\le C\,\delta\,(p+p^v)$ for every such pair with $\delta>0$ and $p+p^v>0$. On $Z=1+2\gamma^s$ and $Z^v=1$, with $0<\gamma\le 1/2$, one has $p^v=0$ and $\Delta=-p$, so the ratio equals $1/\log(1+2\gamma)$, which exceeds $1/(2\gamma)$ and can be arbitrarily large. These witnesses are not gauge theories.

**The gas.** For $0<\gamma<1$, the partition functions $Z=(1+\gamma)^{\ell_3\ell_4}$ and $Z^v=(1-\gamma)^{\ell_3\ell_4}$ have $p_3=p_3^v=p_4=p_4^v=0$. Thus $\Delta_3=\Delta_4=0$, and $\delta=\ell_3\ell_4\log((1+\gamma)/(1-\gamma))$ is exactly linear in the transverse area. Section 5 records the comparison with $2\gamma/(1-\gamma)$. This family is not the Wilson theory.

## Labels

| Statement | Label |
|---|---|
| The doubling identity and the dyadic expansion | **conjectured**: a paper proof |
| The sufficient bound with summable $\varepsilon_k,\varepsilon'_r$ | **conjectured**: a paper proof; not shown to hold for Wilson |
| The constant-ratio sequence grows faster than every fixed multiple of $2^k$ | **conjectured**: a paper proof; $3^{10}>50\cdot 2^{10}$ is **reproduced** |
| The floating-point check of the identity | **reproduced** on the four spectra in `doubling_identity.rs` |
| Neither cost dominates, and no constant $C$ gives the bound with factor $\delta(p+p^v)$ | **conjectured**: a paper proof; the two sign comparisons are **reproduced** in `cost_sign.rs` |
| On the gas of lines, $\Delta_3=\Delta_4=0$ and $\delta$ is linear in $\ell_3\ell_4$ | **conjectured**: a paper proof |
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
which is linear in the transverse area. If $\gamma=\alpha^{x_1x_2}$ with $0<\alpha<1$, the derivatives at $0$ vanish and $\frac{2}{1-\gamma^2}<\frac{2}{(1-\gamma)^2}$ for $\gamma\in(0,1)$, so $\log\frac{1+\gamma}{1-\gamma}\le\frac{2\gamma}{1-\gamma}$. Hence $\delta\le \ell_3\ell_4\cdot 2\alpha^{x_1x_2}/(1-\alpha^{x_1x_2})$. That is the shape in the packet for this one family, with $\Delta_j=0$, hence with every allowance $\varepsilon_k=\varepsilon'_r=0$. It does not use the seed. It is not a statement about the Wilson theory. The two-dimensional and three-dimensional $\mathbb Z_2$ tables are not this row.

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
- That output prints `8 > 3`, `808000000 > 32000000`, and ends with `ALL CHECKS PASSED`. No external page was opened.

## Not done, not checked

- Any inequality between $p_j^v$ and $p_j$ that uses more than the sector split and one transverse trace. Section 4 uses only that.
- The tables for the two-dimensional $\mathbb Z_2$ gauge theory and the three-dimensional $\mathbb Z_2$ gauge theory. The gas of lines is the closed form in Section 5, not a numerical table.
- A conclusion of one of the three kinds in the packet. The sufficient condition is not a proof of the linear bound.
- The expansion that doubles side $4$ before side $3$.
- Whether $C_0\theta$ at the box $(x_1,x_2,m,m)$ follows from the seed. This note does not assume the seed.

## Questions for a reviewer

- The coefficient of $\Delta_3$ is $2^{a+b-k-1}$. Please check that multiplying by the allowance $2^{k+1}\theta$ really cancels to $2^{a+b}\theta$, including the case $a=1$, $k=0$.
- YM-R107b, line 122, asks for $\delta(D_jx)\le C\,\delta(x)$ with a constant $C$. Please check that the reading here, distinguishing that condition from the linear factor in YM-R112 Section 5, matches the sentence on that line.
- Please check $200^2\cdot 20200>400^2\cdot 200$ and the identity $\Delta=-p$ on $Z^v=1$. Those two lines are the sign and the unbounded ratio.

## Self-review

The referee's checks that were actually tried:

- The cancellation was expanded term by term. The two copies of $2\log Z$ and of $2\log Z^v$ cancel, and the remaining terms are $\delta(D_jx)$. Reversing $\Delta_j$ fails that comparison.
- The cases $(a,b)=(1,0)$, $(2,0)$, and $(1,1)$ were expanded by hand from one doubling at a time. They match the sums. An empty sum at $a=0$ or $b=0$ was included.
- The fixed-ratio remark was tested against the claim it actually refutes. It refutes sufficiency of $|\Delta|=\eta\delta$ for a prefactor independent of the number of steps. It does not refute the linear bound inside the trace class, and the note does not say that it does.
- Line by line against the Result: positivity at the named boxes, the definitions of $\delta$, $p_j$, $p_j^v$, and $\Delta_j$, the order of doubling, the allowances on $\Delta_3$ and $\Delta_4$, and the independence of the sums of $\varepsilon$ are each used. The seed is not used. The threshold $1/19$ is not used. The factors $40$ and $44$ are not used.
- A proof that $v_i\le z_i$ modewise implies $p^v\le p$ was tried and dropped. Increasing the weight on a large eigenvalue can purify, so decreasing that weight can raise the cost. The pair with weights $(200,2)$ and $(200,0)$ is the example that was kept, and the opposite sign is the pure vortex $Z^v=1$. The ratio $1/\delta$ uses $\log(1+u)<u$ and was not replaced by a floating-point value.
- The witnesses were not described as gauge theories, and they were not used as a counter-model to the linear bound under the seed. They answer only the comparison of the two costs.
- For the gas, both transverse costs were expanded as one exponential of weight $1$ before the difference was called zero. The comparison of $\log((1+\gamma)/(1-\gamma))$ with $2\gamma/(1-\gamma)$ uses the derivatives, not a sample of values. The row does not constrain the Wilson theory.
