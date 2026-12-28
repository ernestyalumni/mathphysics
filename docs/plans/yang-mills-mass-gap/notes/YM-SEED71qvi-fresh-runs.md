# YM-SEED71qvi. Removing transport readings from the actual signed projection

## Result

At the true radius of SEED71qvc the charged example g of SEED71qvf has exponentially small sign overlap,
\[
           |E[m_r g]|=|E[Sg]|\le C e^{-r/(1+6\beta)}
                  \quad\text{for }r/(1+6\beta)\ge1.                 \tag{1}
\]
In fact its entire dependence on one fresh product falls in a subspace with this bound times the actual \(L^2\) norm. For a common active seam and many distinct runs we bound an entire conditional projection with arbitrary joint functions of their products. For \(O(s^2)\) rails and length at least \(5(1+6\beta)\log s\), the projection has squared norm \(O(s^{-8})\). These bounds leave the use of individual links of the runs outside their products open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the one-link estimate, radial layers and charged test. The PI's review of SEED71qvf supplied the straight-run calculation in (1) and the joint information extension. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71c-sign SEED71qvc-radial-response SEED71qve-axis-test SEED71qvf-charged-obstruction
do
    git show 52370ade5:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A fresh run with arbitrary surrounding data

Use \(a=(1+6\beta)^{-1}\), \(f(u)=(1+u)/(1-u)^3-1\). Take a fixed straight run of l longitudinal links at the radial layer, missed by the complete P and Q inputs and with no two on a common elementary plaquette. Condition on the full raw complement H of this run. The run product Y then has density p against probability Haar with
\[
         \|p-1\|_2^2\le f(e^{-2al}),\qquad
         \|p-1\|_\infty\le f(e^{-al}).                             \tag{2}
\]
Indeed the conditional links are independent translates of the spherical exponential densities with field at most \(6\beta\). In dimension d their product has Fourier operator norm at most \(e^{-al(d-1)}\) by SEED71c §2. Plancherel gives the first estimate. The absolute trace bound in Fourier inversion gives the second, using \(\sum_{d\ge2}d^2 u^{d-1}=f(u)\). Interspersed factors fixed in H and reversing the product are allowed.

Suppose \(G\in L^2(X_r)\) has the form \(G(H,Y)\) with zero Haar mean in Y at each relevant H. Since S is fixed at H,
\[
             |E[m_rG]|=|E[SG]|\le C e^{-al}\|G\|_{2,\rm true}.     \tag{3}
\]
For \(al\) large use (2) and conditional Cauchy with Haar measure after subtracting one from p. The squared Haar norm is at most twice the conditional squared norm by the uniform lower estimate. Integrate by Cauchy. The bounded range of \(al\) uses ordinary Cauchy with an enlarged constant.

Apply (3) to the raw part of the path in SEED71qvf §4 with time \(-r\), longitudinal anchors \(-r,\ldots,-1\). This whole run is outside the fitted interval and its two-dimensional sheets. It misses P by time, and Q as well. At fixed complement the detour uses the product once, with the other factors fixed. The Haar sign mean of the real coordinate in (7) there is zero by negation. This proves (1) and allows arbitrary H-measurable bounded weights whenever the resulting function is observed at \(X_r\).

### 2. A joint projection estimate

Let A be any subreading of \(X_r\). Take a list \(Y_1,\ldots,Y_N\) also measurable there. At each step i fix \(l_i\) fresh links as above used once in \(Y_i\), whose full raw complement determines \(A,S,Y_{<i}\) and all other factors in \(Y_i\). One can use the same collection of straight products with many different subsequent readings. The estimate concerns the sigma-field of those products and A. Applied successively, the first part of (2) gives
\[
 \begin{split}
 I(S;Y\mid A)&\le\sum_i f(e^{-2al_i}),\\
 \|E[m_r\mid A,Y]-E[m_r\mid A]\|_2^2
                       &\le 2\sum_i f(e^{-2al_i}).                  \tag{4}
 \end{split}
\]
Indeed KL to Haar is bounded by squared density deviation and decreases under mixing the unobserved complement into each true conditional row. Subtracting the KL without S and summing gives the first inequality. The second is binary Pinsker for the two sign posteriors, followed by the tower identity. No orthogonality of the listed transports is required.

Take any active interval \([a_0,a_0+l]\) strictly inside \((0,s)\). Keep **all** of \(X_r\) except for the individual j links on the M crossing rails in that interval. This retained A includes all visible transverse links even between those steps. Add one product per rail across the interval. A single step center flip fixes A and reverses S. Hence (4) gives

\[
        \|E[m_r\mid A,Y]\|_2^2\le 2M f(e^{-2al}) .                 \tag{5}
\]
In particular the announced length gives \(O(s^{-8})\) as \(M\asymp s^2\). At the same length, the second part of (2) places every successive row density given \(A,S,Y_{<i}\) between \(1-u\) and \(1+u\), \(u=f(e^{-al})<1\). Conditional odds multiplication gives
\[
           |E[S\mid A,Y]|\le\tanh(M\operatorname{artanh}u)
                                  =O(s^{-3})\quad\text{a.s.}
\]
The estimate in (5) is sharper in mean square. Both results keep the true inward predictor. For the short fitted interval in SEED71qvf one can choose a disjoint such interval among the unfitted active steps when h is minimal in the physical range. The estimate then permits arbitrary joint functions, even with access to all the fitted data. The negative-time run of §1 separately works for the full stated h range there.

## Not done / not checked

**GAP:** The unexplained square is exactly
\(\|m_r-E[m_r\mid A,Y]\|_2^2\).
With transverse links retained, the internal longitudinal degrees of freedom are generally informative beyond the products. Equation (5) bounds a projection of the true sign, with no estimate on the complement or on a sum of projections onto different choices of A. There is no continuum assertion.

## Resume here

Test dependence on the individual links inside a long active interval in the true squared norm. Keep the signed conditioning on the inward data and account explicitly for layers on which there is no degree restriction.
