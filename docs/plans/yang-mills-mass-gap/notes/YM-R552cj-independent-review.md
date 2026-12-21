# Independent paper review of the conditional-memory test

**Verdict: accept Sections 2–4** of `YM-R552cj-conditional-memory.md` at `12e37dc637a09e405ae771d401f9b9250d614f39`. The entropy identity and the staple transport bound hold on the actual finite Wilson ring. Their use in the returns is conditional. A small conditional mutual information pays for replacing the two reflected band readings. The single-slice sign, CI (2), remains a separate **conjectured** Wilson input. This is a same-family paper review. CI's native passage and the existing R136 sphere bound are **source-claims** here.

## Section 2, lines 99–172. Accept (3)–(5).

An independent way to check the sign is to write the conditional density ratio explicitly. Set $U=X_{-D}$, $B=X_0$, $V=X_D$, and use Haar as the slice reference. The joint three-slice density is proportional to $K_D(U,B)K_D(B,V)K_{P-2D}(V,U)$. Dividing the conditional joint density at $B$ by its two conditional marginals leaves
\[
 \frac{K_{P-2D}(V,U)K_P(B,B)}
      {K_{P-D}(U,B)K_{P-D}(B,V)} .
\]
The two denominator kernels may be reversed by transfer symmetry. Taking the *ring* expectation of its logarithm gives the exact nonnegative second difference
\[
 J_D=L_{P-2D}-2L_{P-D}+L_P .
\]
All terms use the same ring, spatial volume and bare coupling. This formula is invariant under a scalar renormalization per elementary step. It also clarifies why a Markov approximation at the outset could miss the quantity being tested.

For the budget itself, the reference Markov path starts in the actual marginal $K_P(x,x)/S(P)$. The ground factors in its transitions telescope. Stationarity makes the endpoint log ground functions cancel in expectation, giving $A_l=L_{P-l}-L_P$. The pair density divided by its marginals then gives $I_s-z=A_s+A_r\ge0$, where $z=\log S(P)$. Gram's bound on the return kernel and Jensen under the actual marginal give $A_l\le\log[S(P-l)/S(P)]$. Ground normalization and $r\ge s$ give the upper end of (3).

Sample an arc of length $l$ every $D$ units and drop its last incomplete step. The sampled reference transition is exactly $Q_D$. Splitting each chain-rule divergence through the actual conditional law given just the previous slice leaves a nonnegative one-step divergence and an information about the more distant history. From the second full step onward keeping only the penultimate slice lower bounds the latter by $J_D$. This gives $\lfloor l/D\rfloor-1$ contributions when $l\ge D$. Summing the two arcs yields the claimed $n_D$, including nondivisible lengths. For fixed $D$ this count is $P/D+O(1)$ through the returns. Hence sublinear $I_s-z$ suffices. Sublinear $I_s$ also suffices because $z\ge0$.

## Section 3, lines 174–224. Accept (6) and its conditional application.

Fix the middle slice. The two adjacent blocks contain their outer endpoint slices. Conditional on those endpoints as well, their interiors are independent bridges, each depending only on its own endpoints. The third arc reweights the *joint endpoint law*. The conditional law of the full blocks and the product of their marginals extend the respective endpoint laws by the same bridge channels. Relative entropy is therefore exactly $J_D$ after averaging over the middle slice. The identity includes temporal links assigned to the intervals they cross. Reading the endpoints alone also gives the reverse data-processing bound.

For two complex disk-valued readings, their conditional covariance is an integral against the difference of the conditional joint and product laws. Its absolute value costs at most twice their TV. Conditional Pinsker followed by Jensen thus gives $\sqrt{2J_D}$ in mean, in nats. Use this once across zero and once across $d$. Reflection and translation give the same one-slice conditional mean $f$ at each use. This proves (6). At $d=0$ the second replacement is exact. One fixed aligned $D\ge L+4h$ covers all three CI readings for a given shifted template. Take cutoff at fixed issued period and then the outer return before increasing the shift or support. The coefficient errors in the signed stencil tend to zero at each such fixed shift.

**Sign check.** On a stationary fair-bit transfer of energy $\lambda>0$, fix the middle bit positive. At a fixed $D$ write $c=e^{-\lambda D}$ and $t=e^{-\lambda(P-2D)}$. The endpoint law on signs $i,j$ has mass $u_i u_j(1+tij)/(1+tc^2)$ with $u_i=(1+ci)/2$. Their covariance is $t(1-c^2)^2/(1+tc^2)^2$, strictly positive at a finite period. The law tends to the product as $P$ grows, giving $J_D\to0$. But for $0<\lambda<-\log(q)/(2h)$ the returned signed reading of the bit is $(1-e^{-2h\lambda})(e^{-2h\lambda}-q)>0$. Thus (6) pays the replacement error and cannot certify the required sign.

## Section 4, lines 226–318. Accept (7) and the strong-coupling check.

Let $R_e$ be the previously revealed links and $Y=X_s$. Both observations are measurable in the complement of $e$. Conditional on that complement, the link law is $k_{V_e}(dx)$, proportional to $\exp(\beta x\cdot V_e)$ on the unit three-sphere. The radius of the six-staple sum is at most six. The tower property gives the two mixtures in (7). Their mixing laws are the actual posteriors of $V_e$ and retain the weight from integrating the link.

For $F(v)=\log\int\exp(\beta x\cdot v)\,dx$, the directed divergence is $F(v')-F(v)-\nabla F(v)\cdot(v'-v)$. Its Hessian is $\beta^2\operatorname{Cov}_{k_v}(x)\preceq\beta^2 I$. Lift the two mixtures to a common coupling of $v,v'$ and attach $k_v$ or $k_{v'}$ respectively. Forgetting the latent pair lowers KL. Infimizing over couplings gives precisely the squared Euclidean $W_2$ cost with coefficient $\beta^2/2$. Averaging over $(R_e,Y)$ and summing the chain rule proves (7). With $X_0$ in the common information and $X_{-D}$ in the extra information, the same calculation bounds $J_D$ directly.

For the normalization check, minimize the *total* expected chord cost over couplings of the two constrained Gibbs fields. To update a common free link keep the joint exteriors, then draw a coupled pair using the two respective one-exterior Gibbs laws. This preserves each full marginal. Global optimality bounds the original **mean** coordinate cost by the mean recoupling cost. Maximal coupling and Pinsker bound that cost by $\beta|V-V'|$. The six three-link staples contribute at most 18 partner distances, counted with multiplicity. Iteration from diameter two gives $2(18\beta)^{m-1}$ at each partner. The squared staple discrepancy is at most 12 times its chord discrepancy. Thus the factor is $12\cdot18\cdot2=432$. This calculation requires $18\beta<1$ for decay and says nothing at running weak bare coupling.

**Available sharpening.** R136, `YM-R136-ball-transport.md`, (1) gives $\operatorname{Var}_{k_v}(u\cdot x)\le |u|^2/4$. Using it in the same Hessian argument improves (7) to $I_s\le(\beta^2/8)\sum_e T_e$. R136 (2) gives one-link chord $W_1\le(\beta/4)|V-V'|$. Using optimal transport at the recoupling step accordingly replaces $18\beta$ by $18\beta/4$ in the separate decay check. At finite regulator a measurable optimal one-link coupling can be selected on the compact sphere (continuous cost and continuous marginal kernels). Neither improvement changes the required return scaling.

**Volume and scope.** The antipodal criterion needs the *total* $\beta^2\sum_e T_e=o(P)$ over all $3V_{\rm space}$ links on each issued ring. The direct conditional-information criterion instead needs the corresponding total $o(1)$ at each required fixed $D$. Small per-link or per-site averages alone establish neither. I checked the entropy bookkeeping against R296 and R400 and the reflected-band use against CI Section 4. I did not independently audit CJ Sections 1 and 5 as a whole, reprove R136 or the native construction, measure a transport cost, or verify the returned Wilson sign.
