# YM-GLUE5b — Static bad-pin domination for a binary reversible chain

**Status:** exact conditional paper result, December 23, 2026.
Independent of the general-alphabet \(\theta=0\) result in YM-GLUE5 §4
(ca3e86a10). Cross-family review requested. No Wilson-specific
or multidimensional conclusion.

This elementary case of Question S allows all \(\theta<1\) and
\(z<1\), and gives a quantitative bound. The good-pin influence
condition alone detects the symmetric slow chain; the static
domination condition detects arbitrarily rare slow states in
asymmetric chains. Together they exclude a small positive transfer
gap in the binary reversible setting.

## 1. Assumptions

Let \(X\) be a stationary binary nearest-neighbor chain, with strictly
positive transition matrix
\[
 T=\begin{pmatrix} a&1-a\\1-b&b\end{pmatrix},
 \qquad 0<a,b<1 .
\]
The second eigenvalue is \(\lambda=a+b-1\). Assume
\(\lambda\ge0\), the case of a positive transfer. Every such chain
is reversible in its stationary law. At time \(i\), the pins of
the single-site block are \((X_{i-1},X_{i+1})\).

A given subset of pin pairs is good. For any two good pin pairs,
assume the total variation distance of their single-site conditional
laws satisfies the Hamming influence bound from GLUE4:
each differing left pin contributes at most \(c_L\), each differing
right pin at most \(c_R\), with \(c_L+c_R\le\theta<1\).
Let \(B_i\) be the event of bad pins at time \(i\). Assume the static
domination
\[
 \Pr\bigl(\bigcap_{i\in A} B_i\bigr)\le z^{|A|}
 \quad\text{for every finite }A\subset\mathbb Z,\qquad 0\le z<1 .
                                                               \tag{1}
\]
No assumption about auxiliary update-time lifetimes is made.

## 2. Bound

**Proposition.** Under these assumptions,
\[
 \boxed{\lambda\le
 \max\left\{z,\frac{\theta}{1+\sqrt{1-\theta^2}}\right\}.}       \tag{2}
\]
In particular, the positive logarithmic transfer gap is bounded
below by minus the logarithm of this maximum.

**Proof.** If the pair \((0,0)\) is bad, a constant run of zeroes
from time 0 to \(n+1\) makes all the \(n\) pins at times \(1,\ldots,n\)
bad. With the stationary probability \(\pi_0>0\),
\[
 z^n\ge\Pr\bigl(\bigcap_{i=1}^n B_i\bigr)
            \ge \pi_0 a^{n+1}.
\]
Taking \(n\)-th roots and sending \(n\) to infinity yields
\(z\ge a\ge a+b-1=\lambda\). Identically, if \((1,1)\) is bad,
\(z\ge b\ge\lambda\). This step uses the full joint domination in
(1), not only the one-site rarity.

In the remaining case both diagonal pin pairs are good. Put
\(c=(1-a)(1-b)>0\). The conditional probabilities of \(X_i=1\)
for the two pin pairs are
\[
 u=\frac{c}{a^2+c},\qquad v=\frac{b^2}{b^2+c}.
\]
Since \(ab-c=\lambda\ge0\), their TV distance equals \(v-u\).
By the assumed influence bound \(v-u\le\theta\). Direct algebra gives
\[
 v-u=\frac{\lambda(\lambda+2c)}
                 {\lambda^2+c(1+\lambda)^2}.
\]
For \(\lambda>0\), this expression decreases with \(c\), since
the numerator of its derivative is \(-\lambda^2(1+\lambda^2)\).
Also \(c\le(1-\lambda)^2/4\) by AM–GM on \(1-a,1-b\).
Substituting this largest possible \(c\) gives
\[
 v-u\ge\frac{2\lambda}{1+\lambda^2}.
\]
The same inequality holds at \(\lambda=0\). The function on the
right is increasing on \([0,1)\); inverting its comparison with
\(\theta\) gives
\(\lambda\le\theta/(1+\sqrt{1-\theta^2})\).
This proves (2) in every case. \(\square\)

If \(\lambda=0\) the centered spectrum is zero and the positive
logarithmic gap is infinite, with the usual limiting interpretation
of (2).

## 3. Sharpness and limits

The \(\theta\)-branch is sharp: take the symmetric chain
\(a=b=(1+\lambda)/2\), with every pin pair good. Both mixed-pair
conditional laws are Bernoulli with parameter \(1/2\), so one may
choose each of \(c_L,c_R\) equal to half the difference between
the two diagonal conditional probabilities, giving
\(\theta=2\lambda/(1+\lambda^2)\). Bad events are empty and \(z=0\).
Equality holds in (2).

For a slow rare-state chain, a bad constant pin pair already forces
the all-A bound to have a large \(z\). This is why stationary rarity
of the rare state alone would have been inadequate.

The proof exploits the fact that a positive binary chain has only
two constant pin pairs and one nontrivial eigenvalue. The corresponding
statement with arbitrary local alphabets and higher-dimensional
fields is not established by it. It supplies an exact nontrivial
test of Question S and the dependence on the good-pin and joint
domination constants, for arbitrary binary \(\theta<1\).


## 4. Extension to finite-state reset chains

The same bound (2) holds for any finite alphabet of size \(k\ge2\)
and the strictly positive reset transition
\[
 P_{ij}=\lambda\,1_{i=j}+(1-\lambda)\pi_j,\qquad
 0\le\lambda<1,\quad \pi_i>0,\quad\sum_i\pi_i=1.
\]
It has eigenvalue 1 on constants and eigenvalue \(\lambda\) on the
centered subspace. Assume the same single-site good-pin influence and
joint static domination as in §1, for this alphabet.

If a constant pin pair \((i,i)\) is bad, constant runs imply
\(z\ge P_{ii}\ge\lambda\), exactly as before. Otherwise every
constant pin pair is good. The bridge law at pins \((i,i)\) equals
\[
 \gamma_i=\alpha_i\delta_i+(1-\alpha_i)\pi,\qquad
 \alpha_i=
 \frac{\lambda^2+2\lambda(1-\lambda)\pi_i}
      {\lambda^2+(1-\lambda^2)\pi_i}.
\]
Indeed \(P^2_{ii}=\lambda^2+(1-\lambda^2)\pi_i\), and for \(j\ne i\)
the probability of the middle state \(j\) is
\((1-\lambda)^2\pi_i\pi_j/P^2_{ii}\).
For \(0<\lambda<1\) the displayed \(\alpha_i\) is decreasing in
\(\pi_i\), because the derivative with respect to that probability has
numerator \(-\lambda^2(1-\lambda)^2\). For \(k\ge3\) choose two
distinct states \(i,j\) of smallest stationary probabilities.
Both \(\pi_i,\pi_j\le1/2\), so
\[
 \alpha_i,\alpha_j\ge
 \frac{2\lambda}{1+\lambda^2}.
\]
Relabel these two states to have \(\alpha_i\ge\alpha_j\).
The event consisting only of state \(i\) gives
\[
 \operatorname{TV}(\gamma_i,\gamma_j)
 \ge \gamma_i(i)-\gamma_j(i)
 = (1-\pi_i)\alpha_i+\pi_i\alpha_j
 \ge \frac{2\lambda}{1+\lambda^2}.
\]
Since both pin pairs are good, the left side is at most \(\theta\).
The same inversion proves (2). For \(k=2\) use §2, and \(\lambda=0\)
is immediate. This extension covers the arbitrary stationary weights
in the independent slow reset chains. It does not cover arbitrary
finite-state transition matrices.

