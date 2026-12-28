# YM-SEED40b. Local cycle tests can miss a redundant sign

## Result

On the crossing graphs of SEED39 take the same positive fractional Wilson generator and the same two-candidate experiment. Change the central and end measures in SEED39b (3). One can then make every one-edge conditional density uniformly close to Haar, every fixed local joint reading nearly independent of the sign, and the sum of all edge conditional variances exponentially small in a growing power of the side. The global prediction can converge to any prescribed \(p\in(0,1)\), including a small value above the desired first-mask threshold. Even the exact generator loss is small in this example.

Consequently a proof of SEED40 (10) must exploit more than gauge invariance, positivity of the fractional kernels, the two-copy structure and good individual conditional densities. This is a test of those hypotheses only. The changed measures need not arise from a Wilson path integral.

## Labels

**Conjectured** pending independent review. **Source-claims** for the graph and definition of the comparison in SEED39–40. Analytic control only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED39-cycles SEED39b-flow SEED40-local
do
    git show ce38c45f7:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A gauge-invariant experiment on the same graphs

Fix \(\beta\ge1\). In each of the two cut graphs of SEED39 (4) use the upper grid \(P_4\) of §4 there. In its three grid directions select elementary squares in the first two, separated by using even lower coordinates after translating the grid to start at zero. Use all levels in the third direction. The squares are edge disjoint. On a grid of side m there are \(\lfloor m/2\rfloor^2m\) of them. Match n such squares between the two graphs by taking the smaller count, so \(n\asymp s^3\) uniformly for the prescribed cuts. Write \(x_d,y_d\) for the real parts of the oriented four-edge products on the two lists, \(1\le d\le n\).

Use independent probability Haar on every edge as reference. Each trace variable has mean zero, square mean \(1/4\), absolute value at most one, and energy \(4\kappa\) for the product generator. In fact the product of independent Haar elements and their inverses on a single such loop is Haar. Its real part is a fundamental matrix coefficient in each link separately, or a real linear combination of these coefficients. The disjoint loops are independent at the reference law.

Take \(0<p<1\), \(0<a\le1/2\). Replace the central one-copy law by the positive density
\[
        (1-p)+p\prod_{d=1}^n(1+a x_d y_d).                       \tag{1}
\]
Its two margins are product Haar. Use constant labels and product Haar also for the detached end measures. These choices are deliberate. In particular we do not impose the deterministic flat relative paths of the actual inner arm in SEED39 §4. The graph, including unused edges, and its endpoint gauge transformations remain unchanged.

Draw two independent copies, choose a fair sign J, and read the selected first list and both second lists as in the usual binary experiment. Write \(y_d^+,y_d^-\) for the two second-list variables. Apply the same product fractional semigroup for time t to each observed list. With Haar end density one, this is exactly the abstract factorization SEED39b (3), now with the chosen measures. At either sign the density relative to product Haar becomes
\[
       (1-p)+p\prod_{d=1}^n(1+a_t x_d y_d^J),
                         \qquad a_t=a e^{-8\kappa t}.              \tag{2}
\]
Indeed on the selected pair of loops a nonconstant factor uses eight fundamental links. Distinct pairs have disjoint edges. The unselected second list has its full Haar marginal. Formula (2) holds for every \(0\le t\le1\).

### 2. Near-Haar local laws

Given every other coordinate and either sign, the one-edge conditional law has density between \(1-a_t\) and \(1+a_t\) against Haar. For an involved coordinate the local factor in the product in (2) has conditional integral one, and the conditional law is a mixture of that factor with Haar. The bound holds also after mixing signs. Thus the Metropolis acceptance of SEED40 is at least \((1-a)/(1+a)\) at every position and every configuration. On any fixed number of coordinates the sign-conditional law tends uniformly to product Haar as \(a\to0\), since the same one-edge bounds survive removal of conditioning by the tower property and can be multiplied on a fixed list.

### 3. Global prediction and its edge losses

Represent the mixture (2) by an indicator I of the product component, with probability p at either sign. Set \(B=IJ\). Conditional on \(I=0\), J is independent of the readings z and has mean zero. Thus the actual posterior satisfies
\[
 b=E[J\mid z]=E[B\mid z],\qquad
                   p-g(t)=E(B-b)^2,\qquad g(t)=E b^2.             \tag{3}
\]
Its unconditional mean is zero. To estimate B, take the average of
\(x_d(y_d^+-y_d^-)\)
on any designated l of the n pairs. Given \(I,J\), these statistics are independent, take values in \([-2,2]\), and have means \(B a_t/16\) by the square moments. Predict zero when the absolute average is below \(a_t/32\), and the sign of the average otherwise. The squared error is at most four and vanishes whenever the average is strictly within \(a_t/32\) of its mean. Consequently
\[
        E|\widehat B_l-B|^2\le8\exp(-l a_t^2/8192).                \tag{4}
\]
For example a centered variable of range length four has log moment at parameter u at most \(2u^2\), since every tilted variance is at most four. Multiply the moments, apply exponential Markov in each direction and optimize. This proves (4) with the displayed constant.

With \(l=n\), (3)–(4) show \(0\le p-g(t)\le8e^{-na_t^2/8192}\). For any single involved edge e one can still use the other \(n-1\) pairs after forgetting e. Write \(\hat z\) for the other coordinates. Then
\[
 \begin{split}
 J_e&\le E\operatorname{Var}(b\mid\hat z)
          \le E\operatorname{Var}(B\mid\hat z)
          \le 8e^{-(n-1)a_t^2/8192},\\
        \sum_e J_e&\le96n e^{-(n-1)a_t^2/8192}.                  \tag{5}
 \end{split}
\]
The first inequality keeps the unordered-pair data of SEED40 (5) and the second uses conditional expectation as an orthogonal projection. There are at most \(12n\) involved positions and the remaining ones have zero effect. The same argument bounds the loss from forgetting an entire block if it misses l designated loop pairs, by the right side of (4). Blocks that leave a fixed fraction of the pairs untouched can still give exponentially small loss.

The exact generator does not repair this example. For the joint law of \(B,J,z\) its score in time is
\[
           S_t=-8\kappa a_t I\sum_{d=1}^n
                       \frac{x_d y_d^J}{1+a_t x_d y_d^J}.
\]
Conditional on \(I,J\) its summands are independent and centered, yielding
\(E S_t^2\le256\kappa^2 a_t^2 n\).
Differentiating the optimal payoff \(E(2B b-b^2)\) kills the explicit derivative of b by (3). Since \(E[S_t B^2]=0\), we get
\[
    0\le-g'(t)=E[S_t(B-b)^2]
       \le32\kappa a_t \sqrt{n(p-g(t))}.                          \tag{6}
\]
The lower bound uses the semigroup ordering, and the upper uses \(|B-b|\le2\). This is the full loss of SEED39b (4) in this modified law. On each allowed pair of values of B and J the density in z is positive and smooth at every finite n.

### 4. A simultaneous range

Take \(a=n^{-1/4}/2\). By K3a (1), \(\kappa\le\operatorname{asinh}(2/\beta)\le\operatorname{asinh}2\). Hence uniformly on \([0,1]\), \(n a_t^2\ge c\sqrt n\) for an absolute \(c>0\). Thus \(g(t)\to p\) while the local sum in (5) and the loss in (6) are bounded by polynomials times \(e^{-c'\sqrt n}\). For \(\beta\) growing at most polynomially in s, this contradicts the putative implication of SEED40 (10) at \(\gamma\) of order \(1/(\beta s)\) and errors \(o(1)\) **from the listed local hypotheses alone**. The same obstruction holds for sums of polynomially many block losses if each block misses a fixed positive fraction of the pairs. This is a one-cut countercontrol. It assumes no compatibility of the changed measures across distinct cuts.

## Not done / not checked

**GAP:** Nothing shows that (1) describes an actual Wilson posterior. The true central integral, both end laws and their compatibility at successive widths are additional constraints. The countercontrol does not refute a Wilson estimate exploiting them. No physical gap or absence of a gap is inferred.

## Resume here

A discriminating test should either bound the response after forgetting a set touching nearly every independent loop family or use a multi-cut property of the actual middle integral. Single-edge conditional regularity alone cannot distinguish (1) from a weak local signal.
