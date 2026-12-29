# YM-SEED71qvx. Positive reciprocal trials from interface cycles

## Result

Take the SU(2) Wilson grid of SEED71qvw, including its antipodal convention, with \(s\ge8,\ \beta\ge0,\ 0<\epsilon\le1/2\). This covers (6) for each of the eight masks and (7) for the separate single sign. Retain the raw product quadrature \(\lambda\) on the exposed links. Define
\[
 d\theta=\frac{2wM}{Z_0^{\rm grid}N}\,d\lambda,\qquad
 \theta(1)=1-u_{\rm grid},\qquad \mu=\theta/\theta(1).
\]
The excess over the grid statistic in SEED71qvw (10) is \(\theta((1-Nh)^2)\).

Use any spanning forest on the graph of interface links \(\mathcal I\) from SEED71qvw §3. Give its n nonforest edges, called chords, angular mesh widths \(0<\ell_i\le1/20\). Put \(H=\sum_i\ell_i^2\). For absolute constants \(c,C>0\) and \(\beta H\le c\), a table of at most \(\prod_i(C/\ell_i)^3\) positive denominator values gives two trials. First, a pointwise upper envelope \(\widehat N\ge N\) on the original grid satisfies
\[
  \theta((\widehat N/N-1)^2)\le C(\epsilon+\beta H)^2,\qquad
  (1-u_{\rm grid})\,\mu\{\log(\widehat N/N)>t\}
      \le \frac{C(\epsilon+\beta H)^2}{(e^t-1)^2}\quad(t>0).       \tag{1}
\]
Both \(h=1/\widehat N\) and positive multilinear interpolation of **table reciprocals** in each angular cell satisfy
\[
               \theta((1-Nh)^2)\le C(\epsilon+\beta H)^2.         \tag{2}
\]
Thus the upper test SEED71qvw (2) is at most \(u+2\epsilon+C(\epsilon+\beta H)^2\). The scaled test (11) can only improve this. The size of u stays open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the quadrature and overlap identity of SEED71qvw and the single-face estimate of SEED41e. The PI suggested a one-sided envelope with an overlap tail. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71qvt-annular-twist SEED71qvw-reciprocal-tensors
do
    git show 8012c30f9:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Continuous forest reduction and discrete comparison

Write \(N_*\) for the denominator with continuous hidden integrals and N for the denominator at arbitrary pins with only its hidden links integrated by quadrature. The two pairs \((N,M)\) are
\[
       (A D_1+B_1 C_1,A B_1 C_1),\qquad (A+A',A A').              \tag{3}
\]
Each capital integrates the factors for faces with at least one hidden link for that marginal. In both cases \(a=wA\) is the unnormalized exposed marginal. In the second \(A'(x)=A(Tx)\) with T the center step and \(w(Tx)=w(x)\).

Transform each continuous capital's exposed arguments by arbitrary site gauges and change its hidden integration variables by the same gauges. Each retained face trace is fixed, product Haar is invariant and T commutes with all rotations. Thus \(N_*\) is gauge invariant. Exposed links outside \(\mathcal I\) do not affect N or \(N_*\). A link hidden in a particular capital stays integrated there even if it belongs to the forest in the joint exposed array.

Root each forest component and rotate its edges to 1 with the gauge at its root set to 1. Each chord now records a fundamental cycle transport in its rooted frame. There are
\[
           n=|\mathcal I|-|V(\mathcal I)|+
                                \#\{\text{components}\}\le C s^3
\]
of them. In continuous integration one can also transform all other exposed links. Given the original forest variables, the other links retain product Haar under the reference measure, so a gauge-invariant integrand integrates with the forest fixed to 1. Include the pure factor w on the transformed array when present.

Here the final contraction uses the **original** grid. It lacks exact site symmetry. Instead SEED71qvw §4 applied at arbitrary exposed values gives
\[
                      e^{-\epsilon}N_*\le N\le e^\epsilon N_*     \tag{4}
\]
since each product has at most two capitals and removing a pure exposed factor preserves relative errors. Thus N at any pair of gauge-equivalent interface pins differs by a factor in \(\exp(\pm2\epsilon)\), including off-grid pins.

### 2. The angular table

Use the spherical angles of SEED71qvw §4. Mesh each of the three angles on chord i by the fewest equal intervals of length at most \(\ell_i\). At product vertices v store \(N_v=N(\mathbf 1_{\rm forest},v)\). Take arbitrary unneeded exposed values. The empty product gives a single entry.

For an original raw x rotate the forest to 1 and determine the chord angles with fixed conventions at poles and seams. Round each angle independently to the endpoints of its enclosing interval with probabilities matching its mean. Write \(E_v\) for this average conditional on x. Rotate the rounded chords back by the inverse of the **same** rotations, leaving all other original pins alone, to get \(x'\). By (4),
\[
                   e^{-2\epsilon}\le N_v/N(x')\le e^{2\epsilon}.  \tag{5}
\]
Write \(x'_i=\exp(R_i)x_i\) on a rounded chord with the small imaginary-quaternion logarithm. Conditional on x the \(R_i\) are independent and
\[
                     |R_i|\le3\ell_i,\qquad |E_v R_i|\le C\ell_i^2.
                                                                    \tag{6}
\]
Indeed the sum of absolute angle increments bounds spherical distance. The quaternion map has bounded second derivatives even at poles. The first-order change has zero mean and the fixed rotations are isometries. The small logarithm has bounded second derivatives in the resulting cap. No angular inverse is differentiated.

### 3. Both signs of a change in face action

At raw x draw a term of N with probabilities proportional to its value. For each capital of that term independently draw its hidden array with the corresponding positive normalized grid weights conditional on its own exposed arguments. Write \(E_x\) for these draws independent of the rounding at fixed x. In a drawn term let L be the log of the product of its included Wilson face weights. Vary only chord arguments exposed in their respective copies along \(\exp(t R_i)x_i\). Call the log change from 0 to 1 D. The displacement of an exposed argument of \(A'\) acts on the T-transformed argument by the same left multiplication.

Write \(a_i\in\mathbb R^3\) for the left gradient of L at chord i at zero, summed across the copies using this pin. There are at most twelve incident faces counted with multiplicities. Thus \(|a_i|\le12\beta\), and
\[
     \left|D-\sum_i a_i\cdot R_i\right|\le216\,\beta H.           \tag{7}
\]
Indeed the second derivative of a unit-quaternion product in a face has norm at most the square of the sum of the speeds. Bound this square by four times the sum of their squares and use (6) and the factor \(1/2\) in Taylor's bound. In (6) one may take \(C=5\). Along a straight angle displacement every second partial of the unit vector has norm at most one, giving \(9\ell_i^2/2\) for the mean displacement. Replacing the imaginary displacement by the logarithm costs at most \((3\ell_i)^3/6\).

Consequently \(E_v D\ge-300\beta H\). The logarithm of the moment generating function for \(a_i\cdot R_i\) has second derivative equal to a tilted variance at most \(9\ell_i^2|a_i|^2\). Independence and (7) give
\[
     E_v e^{\pm D}\le e^{300\beta H}\exp\!\left(5\sum_i\ell_i^2|a_i|^2\right).
\]
At a fixed rounding \(N(x')/N(x)=E_x e^D\), and its inverse is at most \(E_x e^{-D}\) by Jensen. Set
\[
   b=2\epsilon+300\beta H,\quad
   L_x=E_x\exp\!\left(5\sum_i\ell_i^2|a_i|^2\right),\quad
   \widehat N=e^b E_v N_v,\qquad h_{\rm lin}=E_v(1/N_v).
\]
Now (5), Jensen and the two exponential estimates give
\[
   1\le \widehat N/N\le e^{2b}L_x,\qquad
       (e^b L_x)^{-1}\le N h_{\rm lin}\le e^b L_x.                \tag{8}
\]
For the first lower bound use \(E_x E_v e^D\ge e^{-300\beta H}\). For the second use \(E_v(1/N_v)\ge1/E_v N_v\).

### 4. Paying the square at the overlap weight

The full raw grid Wilson probability \(\mathbb P_g\) obeys for each face f with \(c_f=1-\operatorname{ReTr}U_f/2\)
\[
                       E_{\mathbb P_g}e^{\beta c_f/2}\le C.        \tag{9}
\]
Under full Haar use SEED41e (3) for one face. The numerator after inserting the exponential is the partition integral in the centered convention with that coupling reduced to \(\beta/2\). Both partitions satisfy SEED71qvw (8) over all links since the single-link tilt bound only decreases. This gives (9) for the grid used to compute every capital.

We claim \(\theta((L_x-1)^2)\le C(\beta H)^2\). This is immediate for \(\beta H=0\). Otherwise use Jensen under \(E_x\). In each term,
\[
         |a_i|^2\le24\beta^2\sum_{f\ni i} c_f
\]
with only the included incidences counted, because the gradient norm of each real trace in normalized units is at most \(\sqrt{2c_f}\). Put mass \(\ell_i^2/(12H)\) at each such incidence and any missing mass at zero. For \(t=1440\beta H\le1/8\), convexity of \(z\mapsto(e^z-1)^2\) on \(z\ge0\) bounds the squared exponential excess by the resulting average of
\[
                      (e^{t\beta c_f}-1)^2\le C t^2 e^{\beta c_f/2}.
\]
The last inequality follows by bounding \(x^2 e^{-x/4}\) for \(x\ge0\).

Drop each mixture probability at cost at most a sum over its two terms since the estimates are nonnegative. Each remaining incidence reads one copy. For the whole mask \(M/N\le A\), hence \(\theta\le2p\,d\lambda\), \(p=w A/Z_0^{\rm grid}\). For **each** capital the true p marginal on its own exposed pins followed by its own normalized conditional hidden draw gives precisely \(\mathbb P_g\). Omitted pure factors depend only on those pins and cancel in this conditional law. This also applies to A for the single sign. For \(A'\) use instead \(M/N\le A'\), hence \(\theta\le2w A'\,d\lambda/Z_0^{\rm grid}\). By antipodal symmetry the transformed pins now have exactly the p distribution. This is why the face in that term also has (9). The estimate only invokes separately restored marginals. No independence under the overlap measure has been used.

This proves the claim. Since \(\theta(1)\le1\) and b is bounded, (8) gives the first part of (1) and both assertions in (2). Markov's inequality gives the remaining part of (1). More generally, for any upper envelope satisfying \(\mu\{\log(\widehat N/N)>t\}\le\rho\), its reciprocal costs at most \((1-u_{\rm grid})[\rho+(1-e^{-t})^2]\) in (2).

## Not done / not checked

**GAP:** This table can still grow exponentially in n. For equal mesh widths the condition involves \(\beta n\ell^2\). It can demand more angular resolution than the original raw quadrature. The result removes tree coordinates from the table, controls the trial error and permits positive interpolation. It gives no useful bound on the internal rank, the full contraction cost, or u at the physical scale. No numerical contraction or continuum conclusion.

## Resume here

The reciprocal table enters the second trial linearly with nonnegative basis weights. If its entries are replaced by positive values of uniform relative precision r, the new squared excess is at most \(C[(\epsilon+\beta H)^2+r^2]\) by (8) and §4. A compressed representation still has to pay that precision or the actual weighted residual of SEED71qvw (10).
