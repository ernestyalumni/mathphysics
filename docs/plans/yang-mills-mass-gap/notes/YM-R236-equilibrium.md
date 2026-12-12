# YM-R236 | Reverse contraction and equilibrium screening in the directed chains

## Result

Use either smooth chain of YM-R219 on the active path \(0,\ldots,n\), with the whole layer denoted by \(Z_i\). This includes the array with \(p=\lceil 2n^{3/2}/(a\log n)\rceil\) unit circles per layer for fixed \(a>0\). Write \(\mu_i\) for the equilibrium marginal. There are numerical \(D<\infty\), \(0<\delta<1\) such that for all sufficiently large \(n\) and \(0\le i<j\le n\)
\[
 \begin{split}
 I(Z_i,Z_j)&\le (\log D)(1-\delta)^{j-i-1},\\
 {\rm Corr}_{\max}(Z_i,Z_j)^2&\le (1-\delta)^{j-i}.
 \end{split}                                                       \tag{1}
\]
Here \(I\) denotes mutual information in nats. The threshold for \(n\) may depend on \(a\). These estimates hold even though an external tilt of the first layer retains an asymptotic fraction one of its relative entropy at the last layer. The **reverse** channel retains at most the fraction in the second line of (1) for any finite input relative entropy, as shown in (5).

On the time-translation invariant ring of shifted copies in YM-R219 Section 7 let \(X,Y\) be the full layers at times \(0,n\) and \(C_r\) the layers at \(r,-r\), \(1\le r<n\). Then
\[
 \boxed{\displaystyle
       I(X,Y)\le 2(1-\delta)^{n-r}I(X,C_r).}       \tag{2}
\]
This inequality passes to any finite number of independent copies. For polynomially many copies the absolute information at the opposite layer also vanishes exponentially. The factor in (2) compares equilibrium mutual informations of full slices in this example. The interval of ages used below requires the layer at \(-r\).

## Labels

**conjectured**. Paper derivation using the prefix estimate of YM-R219 (2) and its smoothing and locking construction. We give the estimates for the complete layer kernels. The Poincaré and Hessian bounds of YM-R219 are not used. The shifted copies use internal ages and directed couplings. We make no assumption of a reversible transfer for this construction. No measurements or formal replay.

## Evidence

### 1. A reference measure on each layer

Write \(J=n^{3/2}\), \(K=n^{5/4}\), and use the function \(q\) of YM-R219 Section 1. It is \(3/\pi\)-Lipschitz in circular distance and vanishes on \(|\theta|\le\pi/3\). Its smoothing \(q_*\) uses a nonnegative probability kernel of radius \(n^{-4}\). In particular \(\|q_*-q\|_\infty\le n^{-4}\). For the single chain set \(p=1\). For a layer \(z=(\phi_b)_{1\le b\le p}\) put \(u_b(z)=q_*(\phi_b)\). Introduce one probability measure \(\lambda\) on this layer. In the coordinates
\[
       \theta=\phi_1,\qquad d_b=\phi_b-\phi_{b-1}\pmod {2\pi}
                   \quad(2\le b\le p)
\]
take \(\theta\) uniform and the increments independent with densities proportional to \(\exp[-n^{24}(1-\cos d_b)]\) against uniform angle. For \(p=1\) there are no increments. The transformation preserves product Haar, so \(\lambda\) absorbs all of the within-layer locking energy.

Define the potentials
\[
 U(z,y)=\frac1p\sum_{b=1}^p
       \big[8u_b(z)+J u_b(z)(1-u_b(y))\big],\qquad
 W(z)=\frac{8+K}{p}\sum_{b=1}^p u_b(z).
\]
The exact active law is proportional to
\[
       e^{-W(z_n)}\prod_{i=0}^{n-1}e^{-U(z_i,z_{i+1})}
                         \prod_{i=0}^n d\lambda(z_i).
\]
In particular \(W\) cancels from conditional distributions of earlier layers given the next layer. Every potential is nonnegative.

Use principal increments and let \(G\) be the set where \(\max_{b\ge2}|d_b|\le n^{-6}\) and \(|\theta|\le\pi/3-2n^{-4}\), treating an empty increment condition as automatic. For sufficiently large \(n\), \(p\le n^2\). Each copy then lies within \(n^{-4}\) of its leader on the increment event. On \(G\) every \(u_b\) is zero, so \(U(z,y)=0\) there for every \(y\).

For a single increment the normalizing integral is at least \(c n^{-12}\) by restricting to \(|d_b|\le n^{-12}\). The bound \(1-\cos x\ge2x^2/\pi^2\) on the principal interval shows that the probability of any increment exceeding \(n^{-6}\) on at most \(n+1\) layers under product reference is at most
\[
                         C n^{15} e^{-c' n^{12}} .
\]
Consequently \(\gamma=\lambda(G)\ge1/3-C'n^{-4}\), so \(\gamma^i\ge3^{-i}/2\) for every \(0\le i\le n\) at sufficiently large \(n\). All constants here can be chosen independent of \(a\) once \(p\le n^2\).

### 2. Uniform conditional laws in reverse order

For \(0\le i\le n\) write
\[
 F_i(y)=\int \prod_{k=0}^{i-1} e^{-U(z_k,z_{k+1})}
                   \prod_{k=0}^{i-1}d\lambda(z_k),\qquad z_i=y ,
\]
with \(F_0=1\). We claim for all \(y\)
\[
                \gamma^i\le F_i(y)\le C_*3^{-i},
                         \qquad C_*=2c_1+1,                         \tag{3}
\]
where \(c_1\ge1\) is the absolute constant in YM-R219 (2). The lower bound integrates over all earlier layers in \(G\).

For the upper bound discard only the interaction \(J u_b(z_{i-1})(1-u_b(y))\) across the last edge, keeping the field price \(8u_b(z_{i-1})\). The case \(i=0\) is immediate. On the good increment event for the earlier layers, each \(u_b(z_k)\) differs from \(q(\theta_k)\) by at most \(2n^{-4}\). Thus the remaining total price differs by at most \(2i(8+2J)n^{-4}=o(1)\) from
\[
           8\sum_{k<i}q(\theta_k)
               +J\sum_{k<i-1}q(\theta_k)(1-q(\theta_{k+1})) .
\]
Integrating the exponential of the negative of this expression against the independent uniform leaders gives at most \(3^{-i}R_i(1)\) in YM-R219, since the omitted active-site weights there are at least one. For clarity, \(R_i(w)\) is \(3^i\) times this unsmoothed prefix integral with terminal value \(q(\theta_i)=w\), including the last interaction and the additional factor \(\exp(\sum_{k<i}\mathbf1_{\{q(\theta_k)>0\}})\). The recursion in YM-R219 uses \(\rho=e(e^{-8}+1/8)<1\) and bounds \(\sup_w R_i(w)\) by \(R_i(0)/(1-\rho)\), with \(R_i(0)\le \exp(C i/J)\). This provides the common \(c_1\). The bad increments contribute at most their product reference probability because all remaining prices are nonnegative. That probability is \(o(3^{-n})\). More explicitly, at fixed leaders the good-increment integral costs at most a factor \(e^{\varepsilon_n}\) times the exponential for the unsmoothed leaders, since the increment probability is at most one. Hence
\[
 F_i(y)\le e^{\varepsilon_n}3^{-i} R_i(1)+b_n,\qquad
 \varepsilon_n=2n(8+2J)n^{-4},\quad b_n=Cn^{15}e^{-c'n^{12}} .
\]
As \(e^{\varepsilon_n}\to1\) and \(3^n b_n\to0\), this proves (3) even at atypical values of the fixed next layer.

In the reverse direction the transition from \(Z_{i+1}=y\) to \(Z_i\) is independent of all later layers once \(y\) is given. Its density against \(\lambda\) is
\[
           k_i(y,z)=\frac{F_i(z)e^{-U(z,y)}}{F_{i+1}(y)} .
\]
By (3) and \(\gamma^{i+1}\ge3^{-(i+1)}/2\),
\[
    k_i(y,z)\le D=6C_*,\qquad
    k_i(y,z)\,d\lambda(z)\ge
          \delta\,d\lambda(z\mid G),\qquad \delta=\frac1{2C_*}.      \tag{4}
\]
Indeed on \(G\) the exponential is one, so the density times \(\gamma\) is at least \(\gamma^{i+1}3^{i+1}/C_*\). The bounds apply for every step \(0\le i<n\). The common probability in (4) is independent of the later layer.

### 3. Contraction and actual information

Let \(P_i\) be the reverse kernel in (4) and \(P_{j\to i}=P_{j-1}\cdots P_i\), with probabilities composed from the left. For every input probability \(\nu\) absolutely continuous with respect to \(\mu_j\) and of finite relative entropy,
\[
 D_{\rm KL}(\nu P_{j\to i}\Vert\mu_i)
               \le(1-\delta)^{j-i}D_{\rm KL}(\nu\Vert\mu_j).         \tag{5}
\]
In fact write \(P_i=\delta\lambda(\cdot\mid G)+(1-\delta)Q_i\), with \(Q_i\) a probability kernel. Add the Bernoulli choice to the output of a step. The common branch has zero divergence and the other branch costs at most the input divergence by data processing. Forgetting the choice only decreases divergence. Since \(\mu_{i+1}P_i=\mu_i\), iteration proves (5). Applying the same inequality conditionally and averaging gives the mutual information version for any external variable \(V\) followed by the reverse chain. This requires \(V\) to be conditionally independent of the earlier layers given \(Z_j\). The rare input at age zero is at the output end of that chain.

For maximal correlation, for square-integrable \(f(Z_i)\) its conditional expectation given \(Z_{i+1}\) has variance
\[
 (1-\delta)^2{\rm Var}_{\mu_{i+1}}(Q_i f)
       \le (1-\delta)^2{\rm Var}_{\mu_{i+1}Q_i}(f)
       \le (1-\delta){\rm Var}_{\mu_i}(f).
\]
The last inequality uses the variance decomposition under the two-component mixture. Iterate along the path and use Cauchy–Schwarz to get the second line of (1). For adjacent layers the mean divergence of \(P_i(y,\cdot)\) from \(\lambda\) equals \(I(Z_i,Z_{i+1})+D_{\rm KL}(\mu_i\Vert\lambda)\). The left side is at most \(\log D\). For \(i<j-1\), (5) on one step with external variable \(Z_j\) gives \(I(Z_j,Z_i)\le(1-\delta)I(Z_j,Z_{i+1})\). Iterate to the adjacent pair to obtain the first line of (1).

More generally, observations of the path at times in two disjoint sets with mutual distance at least \(d\ge1\) have information at most
\[
               \left\lfloor n/d\right\rfloor
                    (\log D)(1-\delta)^{d-1}.
\]
To see this, sort the observed layers and combine successive layers from the same set into one group. There are at most \(\lfloor n/d\rfloor\) changes of set. The divergence of the joint group law from the product of the individual group laws bounds the desired information above, by subtracting the two within-set divergences. By the chain rule the joint divergence sums the information of each new group with all earlier groups. The Markov property reduces each term to the information of the last observed layer of the preceding group with the first observed layer of the new group. Equation (1) bounds each term. Processing the layers further can only decrease the result.

### 4. Full slices in the time-translation invariant construction

Use the \(2n\) independent copies indexed by starting time modulo \(2n\), with age \(i\) of each path placed \(i\) steps after its start. A path meets both times \(0,n\) exactly when it starts at \(0\) or \(n\). The two cases put the endpoints in opposite orders. By independence and symmetry of mutual information,
\[
                     I(X,Y)=2I(Z_n,Z_0).
\]
In the path starting at time \(n\), age \(n\) belongs to \(X\) and age \(n-r\) belongs to the screen at time \(-r\). Thus \(I(Z_n,Z_{n-r})\le I(X,C_r)\). Using (5) from age \(n-r\) to age zero proves (2). It is the availability of the path in this orientation that gives the ratio estimate. For the single directed path with source at age zero, (1) still gives the absolute estimate.

For \(N\) independent copies of the shifted system the two informations in (2) are both multiplied by \(N\), while (1) gives the absolute upper bound \(2N(\log D)(1-\delta)^{n-1}\). Any polynomial \(N=N(n)\) preserves exponential decrease. A report generated from the source with fresh randomness obeys the same absolute upper bound by data processing. This does not assert (2) with an arbitrary report substituted for \(X\).

## Not done / not checked

GAP: The common component in (4) is in the earlier-layer conditional law. The forward tilt of YM-R219 on the rare high event survives, including its bounded-divergence mixture. Its randomized report with nonvanishing information uses exponentially many copies. The present estimates explain why neither fact gives persistent equilibrium information on polynomially many chains. The proof relies on the flat low arc and the directed price. It establishes no Wilson bound on equilibrium screens, continuum limit or mass gap.

## Resume here

When testing an entropy obstruction, evaluate the joint law of the actual screen and both data layers as well as the worst input likelihood. In a model with a preferred direction, the useful conditional law may run in reverse.
