# YM-SEED71qt. A short list for the protected transverse links

## Result

In the one-bit Wilson experiment of SEED71qs keep the complete raw cut \(C_L\), including every rail, and any allowed Z. Write R for the erased transverse raw links, \(M=54s^2\) for the number of rails and h for the number of private steps chosen on each. We give a randomized reading Y of R using a public deterministic list of rotations. The index is withheld. The observation \((C_L,Z,Y)\) specifies R up to a list whose length in bits is much smaller than the orbit index of SEED71qs.

In detail let \(b=1+6\beta,\ a=h/b\ge2\), and n be an even integer at least 2. Define
\[
 B_m=\begin{cases}
     \exp[-m^2/(2bh)] & |m|\le h,\\
     \exp[-(|m|-h/2)/b] & |m|>h,
 \end{cases}\qquad
 F_n=2\sum_{m\in\mathbb Z}|\sin(\pi m/(2h))|^n B_m.
\]
There are two deterministic lists of K rotations each, with
\[
 K=\left\lceil s^{10}\exp(48\pi^2\beta M n/h)\right\rceil .
\]
Choose one entry uniformly among the \(2K\) labeled entries, independently of the Wilson sample and any seeds in Z. Disclose the resulting rotated transverse links Y. For the actual sign S, writing \(\Pi(G)=E[E(S\mid G)^2]\), we obtain
\[
  \boxed{\quad
  \Pi(C_L,Z,Y)\le E|E[S\mid C_L,Z,Y]|
       \le M F_n+2e^{-2M}+s^{-5}.\quad}                          \tag{1}
\]
One additional index of length \(1+\lceil\log_2 K\rceil\) bits suffices to restore all of R exactly.

Take \(h=\lfloor L/3\rfloor\) and the logarithmically running family of SEED71qs. The choices below include its optional first transcript.

| Protected length L | n | Bound in (1) | Additional bits |
| --- | --- | --- | --- |
| \(\lfloor s/2\rfloor\) | 16 | \(O(s^{-5})\) | \(O(\beta s)\) |
| \(\lceil15 b\log s\rceil\) | \(2\lceil C_0\log(2s)\rceil\) | \(O(s^{-1/4}\log s)\) | \(O(s^2)\) |

Here \(C_0\) is a sufficiently large absolute constant. The lists work under the integrated law. Their construction by averaging gives no pointwise approximation guarantee for a prescribed pin.

## Labels

**Conjectured** pending independent review. **Source-claims** for the shell, sign and ramp geometry. The PI checked the two frequency ranges and the integrated list selection in outline. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71c-sign SEED71d-blanket SEED71qm-blind-windows SEED71qr-common-collar SEED71qs-axial-ramps
do
    git show c4a58b072:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A signed comparison on the original field

Adopt SEED71qs §§1–2. The coordinates on the selected rails are D and \(z\in(\mathbb Z/(2h))^M\). D includes the transported axes, unselected phases, selected phase differences and one phase residue per line. At fixed D, \(z_i\) adds \(\pi z_i/h\) on every selected step of line i. The remaining links form \(U_{\rm off}\). Write \(g_q\) for the site rotation of SEED71qs (4) for each q with common parity p. It fixes D and translates z by q. It preserves the ordinary Wilson law by the conditional Haar disintegration at fixed axes, keeps \(E=C_L\) with the rails removed unchanged, preserves Z and sends S to \((-1)^p S\).

Choose p fair, then an independent-field vector q with law \(\mu_p\) supported on that parity class. Disclose \(Y=g_q R\) together with the original \(C_L,Z\). The notation denotes the site action at **both** endpoints of every transverse edge. The axes are known from \(C_L\), so q and Y recover R.

Transform the entire field by \(g_q\) and denote it by primes. This field has the Wilson law independently of \((p,q)\). Enlarge the observation to
\[
        H=(D,U'_{\rm off},\text{public seeds}),\qquad
        w=z'-q.                                                   \tag{2}
\]
Indeed H includes Y, the unchanged E, and the inputs needed for Z since the latter is invariant and omits the selected steps. The original raw rails follow from D and w. Also \(S'\) is determined by H since the connector chart uses no rail. Hence \(S=(-1)^p S'\) and
\[
 E|E[S\mid C_L,Z,Y]|
 \le E|E[(-1)^p\mid H,w]|
 =\operatorname{TV}(\mathcal L(H,w\mid p=0),\mathcal L(H,w\mid p=1)).
                                                                    \tag{3}
\]
The last equality uses the balanced prior and half-\(L^1\) convention for TV.

Write \(\lambda\) for the common law of H and \(P_H(z)\) for the conditional mass function of \(z'\). At fixed H and q the density of w against counting measure is \(P_H(w+q)\). In particular we compare the mixtures of these **normalized** probability functions at a common H.

### 2. Product shifts for comparison

For the moment take independent coordinates \(q_i\) given p, each distributed as a binomial \((n,1/2)\) conditioned to parity p, reduced modulo \(2h\). Interpolate between the two product laws by changing one coordinate distribution at a time in (2). This is an interpolation of distributions of w. Only the two endpoint shift laws require the site action.

In one change fix H, \(z'_{-i}\), and all other shifts. By SEED71qs (5) the conditional mass at \(z'_i=j\) is proportional to
\[
             \exp(\rho\cos(\phi+\pi j/h)),\qquad 0\le\rho\le6\beta h.
\]
The sine and cosine coefficients here may depend on every fixed link. No independence between the rail tilts is needed. The difference between the two conditional binomial shift multipliers at frequency \(\ell\) has modulus
\[
 2\left|\frac{1-\exp(\mathrm i\pi\ell/h)}2\right|^n
       =2|\sin(\pi\ell/(2h))|^n,
\]
by inserting the parity sign into the binomial sum.

For the ordinary Fourier coefficients \(I_m(\rho)\) of \(\exp(\rho\cos x)\), contour translation as in SEED71qs gives
\[
 |I_m|/I_0\le\exp[-|m|u+\rho(\cosh u-1)].
\]
At \(0\le u\le1/b\) the positive term is bounded by \(bh u^2/2\), since
\(\cosh u-1\le u^2/[2(1-u^2/12)]\) and \(\rho\le (b-1)h\). Choose \(u=\min(1,|m|/h)/b\) to obtain \(B_m\). The discrete normalizer divided by \(2h I_0\) is at least
\[
          1-2e^{-3a/2}/(1-e^{-2a})\ge 1/2
\]
by summing the nonzero aliases at multiples of \(2h\). Thus the characteristic function of the discrete tilt at \(\ell\) has modulus at most \(2\sum_{m\equiv\ell\bmod 2h}B_m\). Inversion bounds the TV of the changed coordinate by half the sum of absolute differences of characteristic functions. The preceding sine multiplier is periodic in absolute value, giving \(F_n\). Integrating and summing all changes bounds (3) for these product shifts by \(MF_n\).

### 3. A second moment with the common normalization

We now thin both shift distributions to finite lists. Under the product construction keep the integer binomial lifts of q and set \(q^0_i=n/2,\ e_i=q_i-q^0_i\). Before parity conditioning the centered binomial has moment generating function \(\cosh(t/2)^n\le \exp(nt^2/8)\). Each parity has probability \(1/2\), so
\[
 P(|e_i|\ge x\mid p)\le4e^{-2x^2/n},\qquad
 E[\exp(e_i^2/n)\mid p]\le5.
\]
The second bound follows by integrating the tail above 1. Trim each product law to \(\sum_i e_i^2\le4Mn\) and renormalize. This costs TV at most \((5e^{-4})^M\le e^{-2M}\) per parity by independence before trimming.

Here is a uniform bound on each retained component relative to the **same** translate \(q^0\). At fixed H let \(P_H(z)\propto e^{V(z)}\), with V the Wilson log weight \(\beta\sum_f\operatorname{Re}U_f\). Reference Haar has uniform z by SEED71qs. Move along \(z+t e\) by continuously shifting each of the h selected rail phases on line i at speed \(\pi e_i/h\). This fixes all the axes and other links. A plaquette contains at most two moving links. Twice differentiating its product bounds the second derivative of its real trace by the square of the sum of absolute speeds on it. Using the six incidences per edge gives
\[
        |\partial_t^2 V(z+t e)|
              \le (12\pi^2\beta/h)\sum_i e_i^2=:D_e.
\]
In particular \(2V(z+e)-V(z)-V(z+2e)\le D_e\) by integrating twice over the unit square. Since integer translations permute the phase lattice,
\[
 \sum_w\frac{P_H(w+q)^2}{P_H(w+q^0)}
    \le e^{D_e}\sum_z P_H(z+2e)
    \le \exp(48\pi^2\beta Mn/h).                                  \tag{4}
\]
This comparison uses all simultaneous interactions between selected links, including the two moving edges in a common face.

Draw K shifts independently from each trimmed law. For a given parity the expected squared \(L^2\) error of the empirical mixture density relative to its trimmed mean, both taken against the probability measure
\[
                   \lambda(dH)P_H(w+q^0),
\]
is at most \(\exp(48\pi^2\beta Mn/h)/K\). Indeed the variance of the sample mean divides by K and (4) bounds the integrated second moment of a single draw. Cauchy gives expected TV error at most \(s^{-5}/2\) per parity. Select a deterministic pair of lists with the sum of these TV errors at most \(s^{-5}\). This selection is after integrating over H and w. No entry choice depends on the field. Equations (2)–(3), the two trimming costs and §2 prove (1).

### 4. Scales and remaining information

For n fixed, summing the Gaussian part after bounding the sine by \(\pi|m|/(2h)\), then the geometric tail, gives
\[
       F_n\le C_n\sqrt{bh}(b/h)^{n/2}+Cb e^{-a/2}.
\]
For example, group the Gaussian sum into bands of width \(\sqrt{bh}\) and sum the polynomial times a Gaussian. For \(h\asymp s,\ b\asymp\log s,\ n=16\), multiplication by M gives \(O(s^{-11/2}(\log s)^{17/2})=o(s^{-5})\).

For the shorter interval \(a\ge5\log s-1\), split the series at \(|m|=19h/20\). Below that level the sine is at most \(c_0=\sin(19\pi/40)<1\). Beyond it use \(B_m\le\exp[-(|m|-h/2)/b]\), valid also below h by the square inequality. Thus
\[
          F_n\le C h c_0^n+ C b e^{-9a/20}.
\]
Take \(C_0\ge4/(1-c_0)\). Then \(c_0^n\le (2s)^{-8}\). This proves the second rate. In both cases the index length is at most \(3+(48\pi^2\beta M n/h+10\log s)/\log2\). The stated physical family has \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and \(\beta\) asymptotic to a positive constant times \(\log(1/a_{\rm lat})\). Both choices of L fit on this family and the private positions fit as in SEED71qs §1.

Put \(G=(C_L,Z,Y)\), and denote the withheld labeled index by I. At \(G,I\) the raw R is recovered. Conversely \(C_L,Z,R,I\) determines Y and I is independent of the original experiment. Thus
\[
 \begin{split}
 E m_f^2 &\le\Pi(C_L,Z,R)
          =\Pi(G)+E\operatorname{Var}(E[S\mid G,I]\mid G),\\
 m_f&=E[S\mid B,D_{\rm shell}].
 \end{split}                                                       \tag{5}
\]
The inequality uses SEED71d sufficiency and is equality without Z. In particular the first term of the decomposition, including the gain of the masked transverse observation, vanishes at the displayed rates.

## Not done / not checked

**GAP:** The last conditional variance in (5) remains open. The lists exist by averaging, with no efficient way of choosing them proved. The bound on index length alone cannot imply a small sign gain. No full sign or continuum gap claim.

## Resume here

Test the true posterior weights of the withheld list entries at fixed G. Preserve the original raw rails in comparing the resulting sign predictions.
