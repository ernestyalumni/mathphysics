# YM-SEED49. Positive finite annular products on the true Wilson marginals

## Result

At every step of the SEED41 product one can keep **both** true marginals and positivity at total angular degree proportional to the square root of the coupling. The finite matrix product has absolute prediction error at most \(8\sum_i\sqrt{\delta_i}\). The guarantee is integrated. SEED41 §5 gives a pointwise relative guarantee at a different degree. An alternative here propagates the approximate marginals and controls the square root of the prediction by \(\sqrt{8\sum_i\delta_i}\) in absolute error.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED41 and SEED48. Two author-side readers checked the orbit, marginal repair and selector estimates. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED41-annuli SEED48-wilson-projection
do
    git show 75b743397:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The true chain and a finite row

Use the ordinary pure SU(2) Wilson field on periodic sides \(4s,8s,8s,8s,\ s\ge8,\ \beta\ge1\). Choose any list of nested boundary skins of SEED41 from \(S_0\) to \(S_s\), in increasing order. Index the list by \(0,\ldots,d\). Let \(\mu_i\) denote the actual law on the ith skin. On step i, from skin \(i-1\) to skin i, use the true transfer \(K_i\) with its two arguments separately averaged over site gauges. This is a probability kernel with the two prescribed margins. By SEED41 (1)–(2) the product gives exactly the actual endpoint pair at the initial law \(\mu_0\). Adjacent skins can share vertices. Equivariance lets the gauge projections commute through the raw transfers, and only at the two distant ends are the two separate projections redundant. The product of projected kernels defines the comparison chain throughout.

On the output skin take \(c_i\) cotree links and set
\[
 M_i=\left\lceil 2\sqrt{12\beta}
      (c_i\log3+19\log(1/\delta_i))\right\rceil,\qquad
 r_i=2^{c_i}\binom{2M_i+3c_i}{3c_i},\qquad 0<\delta_i<1 .
\]
Use SEED48 (1) on this output skin with the rest of the lattice, including its tree, in the complement. Distinct skins have disjoint sets of positive links. Thus the raw input is fixed in the complement even for nearest neighbors. Form the conditional output law given the raw input under that projected experiment. Finally average the input and output arguments separately over their site gauges, giving \(A_i\).

The proof of SEED48 (4) uses the local six-plaquette incidence and applies to each listed skin. Applying a common channel and forgetting a mixing variable increase affinity. Thus the two row laws have
\[
        \operatorname{Aff}(K_i(x,\cdot), A_i(x,\cdot))
                    \ge\sqrt{1-\delta_i},\qquad
        \operatorname{TV}(K_i(x,\cdot), A_i(x,\cdot))
                    \le\sqrt{\delta_i}.                            \tag{1}
\]
The orbit averages use the same channel and mixing on both rows. The bound holds for all x using the continuous finite-volume versions. Conditional on x the projected output density in Haar has total output chord degree at most \(2M_i\). The extra output gauge average preserves the degree by link rotations and makes the density invariant. Tree fixing then gives rank at most \(r_i\) by SEED48 §5. Changing from Haar to \(\mu_i\) divides by the same positive density in every row. The input averaging cannot increase rank. Consecutive steps can use distinct projected experiments.

### 2. Restore the exact margins

For one step let \(\mu,\nu\) be the true input and output laws, A its approximate probability kernel and \(w=d(\mu A)/d\nu\). Set
\[
    h(y)=\min(1,1/w(y)),\qquad
    a=\int (1-w)_+\,d\nu=\operatorname{TV}(\mu A,\nu)
                                          \le\sqrt{\delta_i}.
\]
Use \(h=1\) where \(w=0\). Draw y from the row of A, keep it with probability \(h(y)\), and otherwise replace it independently with law \((1-w)_+\,d\nu/a\). Skip replacement for \(a=0\). The resulting kernel B has \(\mu B=\nu\), since the kept mass has density \(\min(1,w)\). It is A composed with an output channel, hence rank at most \(r_i\). The channel need not preserve polynomial degree, and the harmonic cutoff concerns the input to this channel.

Under the true input, the replacement probability is a. Therefore
\[
        E_\mu\operatorname{TV}(K_i(x,\cdot),B_i(x,\cdot))
                         \le2\sqrt{\delta_i}.                      \tag{2}
\]
Write P for the true endpoint law and R for the joint law from the repaired product starting at \(\mu_0\). Replacing each transition by telescoping with the true prefix and the repaired suffix yields \(\operatorname{TV}(P,R)\le2\sum_i\sqrt{\delta_i}\). Indeed the prefix supplies precisely the input marginal for (2), while applying a probability channel to the output, retaining the first endpoint, cannot increase TV.

Both laws have margins \(\mu_0,\mu_d\). For their density ratios relative to that product evaluate G by SEED48 §6. The integrand \(F(a,b)=(a-b)^2/[2(a+b)]\) has each partial derivative between \(-3/2\) and \(1/2\) away from the origin. Adding \((a+b)/2\) makes each Lipschitz constant at most one, extends continuously at zero and changes both integrals by the same one. Hence
\[
         \boxed{|G(P)-G(R)|\le 4\operatorname{TV}(P,R)
                                   \le8\sum_i\sqrt{\delta_i}.}      \tag{3}
\]
The original marginal at every cut is exact. The uniform conditional assertion (1) is used before repair, and (2) after repair.

### 3. A finite normalized product test

View the factors as operators from output to input functions in the two true probability spaces. They preserve constants in both directions and contract by Jensen. Let \(B_i^\circ\) denote restriction to mean-zero functions here, after the earlier orbit averaging. Then
\[
 G(P)\le 8\sum_i\sqrt{\delta_i}+
         \frac{U}{1+U},\qquad
    U=\|B_1^\circ\cdots B_d^\circ\|_{\rm HS}^2 .                    \tag{4}
\]
Indeed if r is the repaired density ratio, then \(\int r^2=1+U\) by splitting off constants. For each x the row has integral one. With \(r,r'\) at independent output slots, Cauchy–Schwarz gives
\(E[2rr'/(r+r')\mid x]\ge1/E[r^2\mid x]\) by pairing the square roots of the harmonic mean and \(rr'(r+r')/2\). Average and use Jensen. This gives (4) by the same scalar argument as SEED41 (4), without requiring any domination of the repaired kernel by the true one.

One may compute U by contracting successive separated factors with their **true** middle Grams as in SEED41 (13). With \(\delta_i=(10^{-6}/(8d))^2\), \(U\le12\cdot10^{-6}\) suffices for \(G\le13\cdot10^{-6}<2\epsilon-\epsilon^2,\ \epsilon=1/150000\). This is only a sufficient value. Direct use of (3) also admits low-probability coincidences with large second moments.

### 4. An alternative without repair

Take the product of the original \(A_i\), starting at \(\mu_0\) and propagating its actual successive laws, ending at \(\nu'\). Call the resulting endpoint pair \(P'\). By (1) the endpoint affinity between P and \(P'\) is at least \(\prod_i\sqrt{1-\delta_i}\). Indeed integrate square roots of the two path densities backward using each uniform row bound, then forget the middle. Marginalization gives the same lower bound for the affinity of \(\mu_d,\nu'\).

Evaluate the binary prediction of each law with its own independent second output. The first branch triple laws are \(P\otimes\mu_d,P'\otimes\nu'\) of affinity at least \(\prod_i(1-\delta_i)\). The second branch permutes the output slots. Writing a,b for the square roots of the two branch densities in one experiment, its \(\sqrt G\) is the norm of
\[
                      (a^2-b^2)/\sqrt{2(a^2+b^2)} .
\]
This function is zero at the origin and has gradient norm at most \(\sqrt2\), by writing it as radius times \(\cos(2\theta)/\sqrt2\) in polar coordinates. Use a common dominating measure invariant under the permutation. The two slots have equal square-root errors, so
\[
  |\sqrt{G(P)}-\sqrt{G(P')}|
       \le 2\sqrt{2(1-\prod_i(1-\delta_i))}
       \le\sqrt{8\sum_i\delta_i}.                                  \tag{5}
\]
This estimate specifically uses the propagated output law for the second slot in the altered experiment.

## Not done / not checked

**GAP:** The positive finite product and its true marginal normalization do not establish small U. The rank can grow exponentially with the surface. A rare output region can have a large relative correction. Equation (2) does not by itself control normalized operator error. No further masks or continuum conclusion follow. Use the issued running family at \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at fixed outer index and then the same outer returns.

## Resume here

Use both directed conditional square roots for a separate operator estimate. Compare singular transport along the retained subspaces with (4), which also charges the number of transmitted directions.
