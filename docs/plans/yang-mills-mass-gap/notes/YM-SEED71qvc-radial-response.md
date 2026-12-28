# YM-SEED71qvc. Centered Wilson response at a radial separator

## Result

Keep the ordinary one-bit law, \(B=(P,W,[K])\), \(S=\pm1\), and \(m_f=E[S\mid B,D]\) with D the distance-two **cell** shell. Use lattice distance r of the **anchor** from the target box, in the periodic maximum metric. Let \(X_r\) consist of B and the raw positive links of exact anchor distance r, omitting duplicate P pins. Write
\[
 m_r=E[S\mid X_r],\qquad
 \Delta_r=E(m_{r-1}-m_r)^2.
\]
There is a deterministic radius \(s/4\le r\le s/2\) with \(\Delta_r\le C/s\). It can be chosen before choosing phase tests, without observing the Wilson sample. At this radius
\[
                          E m_f^2\le E m_r^2.
\]

Take a \(4h\)-step interval of the active j coordinate inside \([0,s]\) with staggered h-step sets as in §1. Let M count the crossing rails there, \(M\asymp s^2\), and \(V_i\) denote the derivative of the full Wilson log weight under a common radian advance of the h selected phases on rail i. Write \(v_i=E[V_i\mid X_r]\). At the chosen radius the centered signed response satisfies
\[
 \boxed{\displaystyle
 \frac{1}{M\beta h}\sum_i E
         |E[S V_i\mid X_r]-m_r v_i|^2\le C/s .}                   \tag{1}
\]
More generally for every deterministic rank-k orthogonal projection Q on the rail directions, \(1\le k\le M\),
\[
          E\|Q\nabla m_r\|^2\le C\beta h\,(k+\log s)/s.           \tag{2}
\]
For \(h/\beta,\beta\) large there is also the uniform weighted cancellation (9) below for **all** fixed transverse rotations of SEED71qvb. These results use the original hidden Wilson response. The density derivative remaining in the signed half-density is explicit in §5.

## Labels

**Conjectured** pending independent review. **Source-claims** for the angular tests and one-bit geometry. The PI identified the signed derivative criterion of SEED71qvb and stressed retaining the density term in the unitary comparison. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71-actual-pins SEED71c-sign SEED71qs-axial-ramps SEED71qu-visible-witnesses SEED71qub-ambient SEED71qvb-parity-spectrum
do
    git show dbd8421d3:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Fixed radial law and geometry

Use the target anchor box \([0,s-1]^4\) and torus in SEED71 §1. Put \(\mathcal H_r=\sigma(B,\text{raw links at distances at least }r)\). Given all P, the remaining factors for \((S,W,[K])\) have their chart inputs at distance zero. Plaquette anchors differ in maximum norm by at most one. At every \(r\ge1\), the unfixed levels below r and above r thus have no common factor after pinning the exact layer and P. Conditioning also on the interior chart \((W,[K])\) preserves the separation by disintegration. Hence \(m_r=E[S\mid\mathcal H_r]\). For the radii in the statement and large s,
\[
 E[m_{r-1}\mid X_r]=m_r,\qquad
 \Delta_r=E m_{r-1}^2-E m_r^2,\qquad
 E m_f^2\le E m_r^2.                                                \tag{3}
\]
In the last inequality every D anchor is at distance at least \(s+1\). The nonnegative differences over this radial range sum to at most one. Use the least minimizer of \(\Delta_r\) in the range.

For \(0\le x_j<s\) the layer's longitudinal edges are on exactly the lines indexed by
\[
     [-r,s-1+r]^3\setminus[-r+1,s-2+r]^3,\qquad
           M=(s+2r)^3-(s+2r-2)^3.
\]
There is no P anchor there by the one-bit geometry. To partition into disjoint rectangular facets classify using the first transverse coordinate at an outer endpoint. The earlier transverse coordinates are strictly interior, and the later ones have their full range. Each facet has both lengths at least three.

Use the pairs and triples, designated neighbors and staggered sets from SEED71qvb §1 on these facets. The two transverse rungs of every designated face are read at this same radius, and the faces are distinct. The internal rail vertices miss P and the chart, and all other observed longitudinal links are outside the interval. The remote center seam beyond \(4s\) misses the whole layer and P. Thus the transverse and longitudinal actions \(\Gamma_q,T_x\) of SEED71qvb apply using this M. They preserve the reference \(\mu_r\) consisting of the B marginal times independent Haar for the new readings.

Write \(p_r=d\mathcal L(X_r)/d\mu_r\). In this section and below all shifts change only actual radius-r links. In particular the predictor \(m_{r-1}\), represented using just B and the distance-\((r-1)\) layer by (3), has **no moving input**.

### 2. A joint bound for the scores

Use \(V\) for the log weight and \(\mathbf V=(V_i)\) for its vector of first derivatives. Any real vector t of radian increments applies to h selected links per line. Along the path \(T_{u t}\) the second derivative in u has absolute value at most \(12\beta h\|t\|^2\). At most two moving links occur on a face, and each link occurs on six faces. Haar translation along the phase coordinates as in SEED71qvb §2 yields
\[
              E e^{t\cdot\mathbf V}
                        \le e^{6\beta h\|t\|^2}.                  \tag{4}
\]
This is for the full original law and does not require the directions to be probabilistically independent.

For any deterministic rank-k projection Q, integrate (4) against a standard real Gaussian on its range, taking \(t=g/\sqrt{24\beta h}\). It gives
\[
              E e^{\|Q\mathbf V\|^2/(48\beta h)}\le 2^{k/2}.
\]
The same bound holds with \(E[\|Q\mathbf V\|^2\mid X_r]\) in the numerator by Jensen.

### 3. The exact subtraction

Differentiate \(m_r\) using both versions in (3). The same integral argument as in SEED71qvb (5) works for the bounded \(m_{r-1}\), which is a fixed function of unmoved data. Thus
\[
 \begin{split}
       \partial_i m_r
        &= E[S V_i\mid X_r]-m_r v_i\\
        &= E[(m_{r-1}-m_r)V_i\mid X_r].
 \end{split}                                                       \tag{5}
\]
Every pure visible score cancels. The equality is for the true conditional averages before taking any absolute values. For example it also follows by testing the two representations of \(m_r\) under the Haar change of the raw rail phases, then differentiating the weighted densities. One need not condition on a modified choice of P or an artificially independent hidden layer.

Put \(a_r=E[(m_{r-1}-m_r)^2\mid X_r]\) and \(B_Q=E[\|Q\mathbf V\|^2\mid X_r]\). We have \(0\le a_r\le1\) by conditional variance, \(E a_r=\Delta_r\), and
\[
 \begin{split}
      E\|Q\nabla m_r\|^2
          &\le E[a_r B_Q]\\
          &\le 48\beta h\,\Delta_r
                   \left[(k/2)\log2+\log(1/\Delta_r)\right].        \tag{6}
 \end{split}
\]
For positive \(\Delta_r\), Jensen under the probability density \(a_r/\Delta_r\) bounds its mean of \(B_Q/(48\beta h)\) by the log of its exponential moment, at most \((k/2)\log2+\log(1/\Delta_r)\). The zero case is immediate. Equations (1) and (2) follow at the deterministic radius. The all-directions bound averages the squared response over M. Equation (2) applies separately for each prescribed subspace. A random maximizing projection at the observed data would require its own payment.

### 4. Finite displacements with their actual overlaps

For any common-parity vector q with entries modulo \(2h\), let d denote the coordinatewise shortest lift. Define \(t=-\pi d/h,\ \omega=\beta\|d\|^2/h\). Under the full Wilson law let
\[
            W=\exp[V(T_t U)-V(U)],\qquad
            w=E[W\mid X_r]=p_r(T_t X_r)/p_r(X_r).
\]
The translation preserves reference Haar and acts only on the observation, in the sense that it fixes all other raw links. Thus
\[
     m_r(T_t X_r)-m_r(X_r)
            =\frac{E[(m_{r-1}-m_r)W\mid X_r]}{w}.                 \tag{7}
\]
Using the second derivative bound and (4), \(E W^j\le e^{C_j\omega}\) for any fixed real j, including negative powers. In particular
\[
       E(W^2/w)\le (E W^4)^{1/2}(E w^{-2})^{1/2}
                          \le e^{C\omega}
\]
by conditional Jensen on the inverse power. The signed difference is at most two in absolute value. Multiplying its absolute value by \(2\sqrt w\) in (7) and using Cauchy gives
\[
       E\left[\sqrt w\,|m_r(T_t X_r)-m_r(X_r)|^2\right]
                        \le C\sqrt{\Delta_r}\,e^{C\omega}.          \tag{8}
\]
The overlap weight is important here.

By gauge covariance (3) of SEED71qvb, the density at the transverse rotation is \(p_r(T_t X_r)\) and the signed prediction is \(\chi_*(q)m_r(T_t X_r)\). The visible test of SEED71qvb §3 applies to the present staggered geometry. Although there it sufficed to use even shifts, the same test works for either common parity. On every witness the first ramp changes the complex face by \(\exp(-\mathrm i\pi d_i/h)\) with its partner step unselected. The proof through the two visible testing errors has no parity condition beyond the legal gauge.
 Thus \(E\sqrt w\le C e^{-c\omega}\). Take the minimum of this estimate times four and (8), and bound the minimum by the weighted geometric mean with a sufficiently small positive exponent on (8). For absolute \(\alpha,c'>0\) this proves
\[
 \boxed{\displaystyle
 \int\sqrt{p_r(X)p_r(\Gamma_q X)}\,
   |m_r(\Gamma_q X)-\chi_*(q)m_r(X)|^2\,d\mu_r(X)
        \le C\Delta_r^\alpha e^{-c'\omega}
        \le C' s^{-\alpha} e^{-c'\omega}.}                        \tag{9}
\]
All constants are uniform over fixed q. This is an integrated estimate. The choice of a favorable shift depending on the field could invalidate the use of (4).

For \(F_r=m_r\sqrt{p_r}\), expansion of the square in (9) gives the corresponding estimate for one spectral pairing,
\[
 \begin{split}
 \chi_*(q)\langle F_r,F_r\circ\Gamma_q\rangle_{\mu_r}
  &=\tfrac12\int\sqrt{p_r(X)p_r(\Gamma_q X)}
            \left[m_r(X)^2+m_r(\Gamma_q X)^2\right]d\mu_r(X)
        -\tfrac12\mathcal E_q,
 \end{split}
\]
where \(\mathcal E_q\) is the nonnegative left side of (9). This isolates the surviving density-weighted square at the same pins.

### 5. The unsigned contribution in the signed derivative

In the original normalization \(F_r=m_r\sqrt{p_r}\) set
\[
   K_r=\frac{\sum_i\|\partial_i F_r\|_{2,\mu_r}^2}{M\beta h},
   \qquad
   J_r=\frac{E[m_r^2\sum_i v_i^2]}{M\beta h}.
\]
Since \(\partial_i\log p_r=v_i\), (1) and the triangle inequality for the full vector give
\[
          |\sqrt{K_r}-\tfrac12\sqrt{J_r}|\le C/\sqrt{s}.           \tag{10}
\]
The proof of (9) in SEED71qvb uses only visible affinity and the covariance under the rotation group, both verified here. Consequently
\[
  E m_f^2\le E m_r^2\le C K_r+C e^{-c M}
                       \le C' J_r+C'/s .                          \tag{11}
\]
For the reverse comparison use \(\sum_i v_i^2\le B_{\rm Id}\) and §2. Above \(C M\beta h\) its excess has expectation at most \(C'\beta h e^{-cM}\) by integration of the exponential bound. Thus \(J_r\le C E m_r^2+C'e^{-cM}\). In particular \(J_r=o(1)\) at these radii is sufficient for terminal suppression, but is already equivalent to suppression at the selected radial separator. Merely estimating the centered derivative does not pay it. The PI's concern about the density term therefore persists even after (1).

## Not done / not checked

**GAP:** The centered signed response has a small normalized energy on a deterministic physical-scale separator. The remaining weighted square in (10)–(11) is uncontrolled at vanishing scale. Equation (9) estimates a signed mismatch for each prescribed rotation in its actual overlap measure. Its leading term can persist with the energy of the density. No assertion is made about all pins, all terminal signs or the continuum gap.

## Resume here

A new input must bound the mass surviving in the density term or a true unweighted prediction. Further improvements of (1) alone leave (10) unchanged at leading order.
