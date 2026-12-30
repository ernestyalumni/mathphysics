# YM-SEED71qvzxpb. A matrix of pairing changes on the two ordinary short rings

## Result

Use the setup of OY and PA, with ordinary positive SU(2) Wilson transfer T, even m, a fixed spatial cube of side \(2m\), \(Z_m=\operatorname{Tr}T^m\), \(H=Z_{2m}/Z_m^2\). Every probability used for the entries below starts on **two independent ordinary m-rings**. Cut the rings into two halves, keep one half unchanged, and update the other using the conditional equilibrium law with *both pairings allowed*. Its local unnormalized weight is known.

Given a finite family of such stationary kernels \(K_i\) with available stationary reversals \(K_i^*\), set
\[
 D_{ij}=2\Pr_{\rm short}\{\text{pairing changes after }
                                  K_i^*\text{ followed by }K_j\}.
\]
For every real vector w with \(\sum w_i=1\),
\[
              \boxed{\,w^\top D w\le H\,}.                         \tag{1}
\]
This gives a sufficient test \(w^\top D w\ge17/18\) for the OY threshold. In particular a **single** kernel and its reversal need switch probability at least \(17/36\). No decorrelation assumption is required for validity. Mixing affects how sharp the resulting lower bound is. A separate statement of scale matching and ordinary return hypotheses is required for any continuum application.

**Conjectured** finite paper derivation. **Source-claims** for the Wilson transfer. R13 used the two possible paired amplitudes at the four pins. OZ and PA used forward and reverse work starting at the two different time periods. Here a common equilibrium with a free pairing bit permits a positive semidefinite remainder on the shorter time period alone. The PI checked the pairing identity and suggested the common retained-data bound in §3.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 0dfa24193 "$N" | grep -E 'R13-replica-swap|SEED71qvzx(oy|oz|pa)-'
~~~

## 1. Pin distribution and the exact remainder

Let \(l=m/2\) and \(A=T^l\). Retain the ordered initial pair \(x_1,x_2\) and the **unordered** pair \(\{y_1,y_2\}\) at time l. Call the pins z. Use any fixed measurable order for y, for instance lexicographic on the raw arrays. Ties have zero probability. An intrinsic order using gauge-invariant readings can also be used with a measurable tie rule. Both halves are oriented from x to y by reversing the other half, including the directed links. In each half set bit 0 for the matching \(x_i\to y_i\), bit 1 for the other matching. Each slab has the original magnetic half weights and normalized Haar time links. Put
\[
     a=A(x_1,y_1)A(x_2,y_2),\qquad b=A(x_1,y_2)A(x_2,y_1).
\]
Use Haar measure on x and the pushforward of the two independent Haar measures to unordered y. With this reference the short pin density is \((a^2+b^2)/(2 Z_m^2)\) and the joined pin density is \(ab/Z_{2m}\). Indeed the two assignments of the ordered endpoints have equal reference probabilities, and the crossed four-kernel product integrates to \(\operatorname{Tr} A^4\).

At fixed z take the probability \(\mu_z\) on **one half**, including the bit B and both interiors. Use counting measure on the bit and the actual product of the two slab integrands. The masses are \(p=a/(a+b)\) for \(B=0\) and \(q=1-p\) for \(B=1\). The conditional law given the bit is the product of the two corresponding Wilson bridges. Under the actual short experiment the two halves initially have the **same** bit, with probabilities \(p^2/(p^2+q^2)\) and \(q^2/(p^2+q^2)\), and their interiors are independent conditional on that bit. Only one half will be updated. Thus recording the initial bit is enough. Drawing a fresh stationary bit at the start would generally give a different test.

Let \(f_z=(1_{\{B=0\}}-p)/\sqrt{pq}\). For any \(\mu_z\)-stationary Markov kernel R on this half write \(R_{ij}\) for the probability of finishing at j if started from \(\mu_z\) conditional on i. Then
\[
       pR_{01}=qR_{10}=pq(1-\langle f_z,Rf_z\rangle_{\mu_z}).
\]
The first equality is stationarity of the two masses. The second follows by expanding the covariance. In particular the short switch probability given z is
\[
         \frac{ab}{a^2+b^2}(1-\langle f_z,Rf_z\rangle_{\mu_z}).
\]
All kernels can depend measurably on z, with the same rule for both initial bit values. They may use independent auxiliary variables with the prescribed conditional initialization. They must preserve the stated common law with those variables. Dependence on an unrecorded original matching or on the other arm requires a separate stationarity proof.

Use \(R=K_i^*K_j\), with transition operators acting on functions. Integration gives
\[
 D_{ij}=H(1-E_{\rm join}\langle K_i f_z,K_j f_z\rangle_{\mu_z}),\qquad
 H-w^\top D w=H E_{\rm join}\Big\|\sum_i w_i K_i f_z\Big\|^2_{\mu_z}.  \tag{2}
\]
Here \(E_{\rm join}\) is over the pins only. It is used in the proof, never for initializing a switch experiment. Equation (2) proves (1), including its sign for a stationary kernel that is neither reversible nor positive semidefinite. A deterministic list of Gibbs steps at a fixed z has reversal given by the reversed list. These arguments do not require the pair bit itself to be Markov under repeated updating.

## 2. Concrete tests

Include the identity as \(K_0\). The optimal lower bound from (1) is
\[
 d^\top G^\dagger d,\quad d_i=D_{0i},\quad
                 G_{ij}=D_{0i}+D_{0j}-D_{ij}\quad(i,j\ne0).        \tag{3}
\]
Indeed G is the Gram matrix of \(f_z-K_i f_z\) with the weight H and joined pin law, and d gives their inner products with \(f_z\) in the same metric. Thus d is in the range of G. With \(w_0=1-\sum_{i\ne0}w_i\), (1) maximizes \(2d^\top w_{\ne0}-w_{\ne0}^\top G w_{\ne0}\). With just one nontrivial kernel the result is \(D_{01}^2/(2D_{01}-D_{11})\), interpreted as zero for a vanishing denominator. Fit with a separate trial sample if desired, then validate the original quadratic (1). An approximate inverse on noisy entries need not give a lower bound.

For a self-adjoint K, take \(K_i=K^i\), \(i=0,\ldots,d_*\). Then \(D_{ij}\) depends only on \(i+j\). Any polynomial P of degree at most \(d_*\) with \(P(1)=1\) has coefficient vector w giving the relative residual
\[
            1-w^\top D w/H=E_{\rm join}\|P(K)f_z\|^2.
\]
For example if K is positive semidefinite and \(\gamma\in(0,1)\), let \(P(x)=T_{d_*}(2x/(1-\gamma)-1)/T_{d_*}(2/(1-\gamma)-1)\) for the Chebyshev polynomial. With \(\nu\) the joined average of the probability spectral measures of \(f_z\) for K, the residual is at most
\[
             \nu((1-\gamma,1])+4 e^{-4d_*\sqrt\gamma}.
\]
Indeed the denominator is at least \(\tfrac12 e^{2d_*\sqrt\gamma}\) by the hyperbolic cosine formula, and P has absolute value at most one on the rest of the positive unit interval. This example is sensitive to sampling precision. Even large coefficients do not invalidate an exactly evaluated lower bound.

An alternative for a fixed w is to draw i and j independently with probabilities \(|w_i|/\|w\|_1\), run the test in (1) and record
\(2\|w\|_1^2\operatorname{sign}(w_i w_j)1_{\{\rm switch\}}\).
Its mean is \(w^\top D w\). With n independent repetitions including fresh ordinary initial fields, the probability of absolute error exceeding \(\epsilon\) is at most \(2\exp[-n\epsilon^2/(8\|w\|_1^4)]\) by Hoeffding. This expresses an explicit penalty for using an unstable linear combination. With directed entry intervals of radius \(\delta\), subtract \(\delta\|w\|_1^2\) from the reported quadratic instead. Neither procedure supplies independent Wilson draws.

## 3. Exact effect of a common frozen field

Let W be any retained data on the half space at z. If every \(K_i\) preserves W along transitions, then
\[
   \sup_w w^\top D w
     \le H E_{\rm join}\{1-\|E_{\mu_z}[f_z\mid W]\|^2\}.             \tag{4}
\]
Indeed the projection onto functions of W of each \(K_i f_z\) is the same. The conditional redraw given W attains (4) by itself if it is available. For conditional laws of W with densities \(r_0,r_1\) given B against any common dominating measure, the braces equal
\[
                   \int\frac{r_0 r_1}{p r_0+q r_1}.
\]
Use conditional variance of the bit, with zero integrand where the denominator vanishes. In particular even arbitrary signed combinations cannot overcome a fixed informative exterior.

For a proper allowed W the overlap test can be attempted without evaluating these densities. For example apply a composition of conditional heat baths and a bit update at fixed interiors, then its adjoint in the order in (1). The bit heat bath needs only the two explicit assignments of the last plaquettes at the retained pins. Such a bit-only change encounters a substantial cost at physical coupling. A simultaneous change of the bit and interior can instead be implemented by the following procedure.

## 4. A simultaneous proposal on the bit and both interiors

At fixed pins let \(h_0,h_1\) be the **unnormalized** half densities. Choose a forward protocol changing \(h_0\) into \(h_1\), with the reverse protocol in the other direction. For example in the last step of each member of the pair reduce the electric coefficient to zero, change the endpoint assignment at zero, and then restore the coupling as in PA. The product of the two endpoint magnetic factors is unchanged. Between successive parameter changes one may apply a list of reversible updates at the current positive weight. They need not equilibrate. Include all randomness of the schedule with matched forward and reverse probabilities. Let P and Q be the laws of the forward and reversed records read forward, started from the respective normalized bit-conditional bridge laws. With W the sum of the changes of log unnormalized density at fixed state, detailed balance gives
\[
                           e^W=\frac{b\,dQ}{a\,dP}.
\]
Only actual evaluations of the unnormalized changes are needed. The protocol is fixed conditional on the pins and orientation. From bit 0 take the proposed final state and bit 1 with probability \(e^W/(1+e^W)\), retaining the original state and bit on rejection. From bit 1 run in reverse and use \(1/(1+e^W)\) in the forward convention.

This defines a reversible **positive semidefinite** K. To check both assertions put \(U=p\,dP/d\lambda,\ V=q\,dQ/d\lambda\) on record space for a common dominating measure \(\lambda\). The forward and reverse accepted flows agree with density \(UV/(U+V)\). For a test g let \(g_0,g_1\) be its values on the initial and terminal states. Then
\[
      \langle g,Kg\rangle_{\mu_z}
       =\int\frac{(Ug_0+Vg_1)^2}{U+V}\,d\lambda .
\]
This follows by subtracting the flow integral of \((g_0-g_1)^2\) from the stationary norm squared. Thus the **single** proposal, without an adjoint replay, gives
\[
 \begin{split}
 D_{0K}
   &= 2\Pr_{\rm short}(\text{accept})
     =H E_{\rm join}\int\frac{dP/d\lambda\ dQ/d\lambda}{U+V}\,d\lambda,\\
 H E_{\rm join}\operatorname{Aff}(P,Q)^2
   &\le D_{0K}\le H .                                               \tag{5}
 \end{split}
\]
The first inequality is Cauchy and \(\int(U+V)=1\). The upper bound follows from positivity, or by the same conditional-variance calculation as in §3. Computing the proposal probability itself instead of its independent acceptance coin gives the same mean. The two directions here are chosen by the actual initial bit on the short rings. No long ring, evaluated half-kernel, or independently prepared reverse bridge is needed to estimate \(D_{0K}\).

For a finite list of protocols the observed change frequencies, with (1) or (5), can therefore certify H from below despite arbitrary rejection and incomplete relaxation. A failed lower bound is inconclusive. In particular nothing here establishes a physical mean of \(17/36\). The forward and reverse conditional record laws can have very small overlap even for a favorable value of H.
