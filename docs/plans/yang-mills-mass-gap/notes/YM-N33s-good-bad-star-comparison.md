# YM-N33s. Good/bad star partitions, sharper asymptotics and replica scaling

## Result

Following the checked radial formula of N33 at
682505b28 (normalization clarified in 3360c103f)
and N33r, compare the root outgoing SU(2) star
on the open unit four-cube with good center pins
(all plaquettes positive) and with a single negative
ij face at that star (the bad uniform-face field).
Let \(A_\pm(\beta)\) be the conditional partition
relative to the maximum density at the chosen pin.
Both are exactly two-dimensional positive radial
integrals. Their normalized high-\(\beta\) expansions
have the sharper forms
\[
 \begin{split}
 A_+(\beta)&=
  2^{-9/2}\pi^{-3/2}\beta^{-9/2}
       \left[1-\frac9{256\beta^2}+O(\beta^{-3})\right],\\
 A_-(\beta)&=
   2^{-3/4}\Gamma(3/4)\pi^{-2}\beta^{-15/4}
       \left[1-\frac{21}{128\beta}
                                 +O(\beta^{-3/2})\right].       \tag{1}
 \end{split}
\]
In particular the naive first correction of
order \(\beta^{-1}\) in the good case and of
order \(\beta^{-1/2}\) in the bad case integrates
to zero. This gives analytic stretch predictions
for the independently planned numerical pilot.
No measurement here. The expansions and their
coefficient cancellations need independent review
before reliance.

## 1. Exact good-pinned radial formula

Use the root's four outgoing quaternions \(q_i\),
and the independent pair radii
\(a=|q_1+q_2|\), \(b=|q_3+q_4|\) from N33r.
Both have density
\[
                 p(t)=(2/\pi)t^2\sqrt{1-t^2/4}.
\]
The normalized good-pinned star has relative
plaquette cost
\[
 F_+(q)=\tfrac12\sum_{i<j}|q_i-q_j|^2
       =8-(a^2+b^2)/2-ab\cos\phi .
\]
The bad pin has, by N33,
\(F_-(q)=4+(a^2-b^2)/2-ab\cos\phi\).
Both minima are zero after their pinned shift.
The angular law of the two independent pair
directions gives
\[
 A_\pm(\beta)
  =\int_0^2\int_0^2 p(a)p(b)
       e^{-\beta c_\pm+\beta(\epsilon_\pm a^2+b^2)/2}
                \frac{2I_1(\beta ab)}{\beta ab}\,da\,db,        \tag{2}
\]
where \(c_+=8,\epsilon_+=1\) and
\(c_-=4,\epsilon_-=-1\). The angular expression
is continued as one at zero.

The good prefactor in (1) has an independent
small-log check. After fixing one quaternion
by simultaneous multiplication, the complete
four-vertex Laplacian has reduced 3 by 3
matrix with diagonal 3 and off-diagonal -1,
hence eigenvalues 1,4,4 and determinant 16.
The local product Haar log density is
\((2\pi^2)^{-3}\). Integrating the corresponding
nine-dimensional Gaussian gives
\((2\pi)^{9/2}16^{-3/2}(2\pi^2)^{-3}
=2^{-9/2}\pi^{-3/2}\).

## 2. Common radial amplitude expansion

For \(h=2-a\) one has exactly
\[
            p(2-h)=(8/\pi)\sqrt h
                            (1-h/2)^2\sqrt{1-h/4}.
\]
Extract the exponential and asymptotic angular
power by defining
\[
 K(t)=\frac{e^{-t}(2I_1(t)/t)}
                    {\sqrt{2/\pi}\,t^{-3/2}}\quad(t>0).
\]
The dot-product integral represents it as
\[
 K(t)=\frac1{\Gamma(3/2)}
     \int_0^{2t} e^{-s}\sqrt{s}\sqrt{1-s/(2t)}\,ds.
\]
In particular \(0\le K(t)\le1\), and
\(1-K(t)\le 3/(4t)\) by
\(1-\sqrt{1-x}\le x\) for \(0\le x\le1\)
and the same estimate for the omitted tail.
Taylor expansion of the square root gives
\[
             K(t)=1-\frac3{8t}-\frac{15}{128t^2}
                                      +O(t^{-3}),\quad t\ge1. \tag{3}
\]
For the uniform remainder split the integral
at \(s=t\). For \(s\le t\), the argument
\(s/(2t)\le1/2\) and its third derivative
is uniformly bounded. After integrating
the cubic remainder one gets \(O(t^{-3})\).
For \(s>t\), compare both the exact square
root and the retained polynomial to a
constant times \(1+s^2/t^2\) and use
\(s^3\ge t^3\) in the gamma tail to obtain
the same order.

Write \(h_a=2-a,h_b=2-b\). Combining each
radial-density correction with its part of
\((ab/4)^{-3/2}\) from the angular power
leaves the common amplitude
\[
        S(h_a)S(h_b)K(\beta ab),\qquad
        S(h)=\sqrt{(1-h/2)(1-h/4)}
          =1-\tfrac38 h-\tfrac1{128}h^2+O(h^3).
                                                               \tag{4}
\]
The remainders for \(S\) are uniform for
\(0\le h\le1\). We use this corner region
\(a,b\ge1\) for the expansions below.

Outside that corner the extracted exponent
for the good integral is at most
\(-7\beta/2\), since \(a+b\le3\).
For the bad integral it is at most
\(-\beta/2\), since its exponent divided
by \(\beta\) is \(b^2-4-(a-b)^2/2\).
The positive angular integral is at most
\(e^{\beta ab}\), so these complement
integrals are exponentially small.
Consequently they contribute no displayed
power corrections.

## 3. Good-pinned correction

Put \(h_a=X/\beta,\ h_b=Y/\beta\),
\(T=X+Y\). The extracted exponential in (2)
is exactly
\[
                        e^{-4T} e^{T^2/(2\beta)} .
\]
The radial Jacobians and angular prefactor
give
\[
  A_+(\beta)=
  \frac{8\sqrt{2/\pi}}{\pi^2}\beta^{-9/2}
       \int_{\text{corner}}
       \sqrt{XY}\,e^{-4T} e^{T^2/(2\beta)}
            S(X/\beta)S(Y/\beta)K(\beta ab)\,dX\,dY
       +O(e^{-7\beta/2}).
\]
The corner is \(0\le X,Y\le\beta\).
After expanding (3)--(4) with
\(\beta ab=4\beta(1-h_a/2)(1-h_b/2)\),
the combined amplitude equals
\(1+b_1/\beta+b_2/\beta^2+O(\beta^{-3})\)
with polynomially dominated coefficient
remainders, where
\[
 \begin{split}
 b_1&=-3T/8-3/32,\\
 b_2&=-(X^2+Y^2)/128+9XY/64
                              -3T/256-15/2048 .
 \end{split}
\]
The exponential expansion adds
\(T^2/(2\beta)\) and \(T^4/(8\beta^2)\).
For justification, \(T\le2\beta\) on
the corner, so the exact exponential
is bounded by \(e^{-3T}\). The positive
Taylor remainder of \(e^{T^2/(2\beta)}\)
after second order is at most
\(C\beta^{-3}T^6 e^{T^2/(2\beta)}\).
The uniform amplitude remainders above
are likewise bounded by \(\beta^{-3}\)
times polynomials in \(X,Y\), using
\(a,b\ge1\). All are integrable with
\(\sqrt{XY}e^{-3T}\). Extending each
coefficient integral beyond the
corner creates exponential tails.

The normalized leading density uses
independent \(X,Y\) of Gamma shape
\(3/2\), rate 4. Its integral is
\((\sqrt\pi/16)^2=\pi/256\).
Thus the leading prefactor reduces
to \(2^{-9/2}\pi^{-3/2}\).
The first correction is
\(\mathbb E(b_1+T^2/2)=0\) because
\(T\) has Gamma shape 3, rate 4, with
\(\mathbb ET=\mathbb ET^2=3/4\).
For the second correction,
\(\mathbb EX^2=\mathbb EY^2=15/64\),
\(\mathbb EXY=9/64\) imply
\(\mathbb E b_2=0\).
Also
\(\mathbb ET^3=15/16\),
\(\mathbb ET^4=45/32\), so
\[
  \mathbb E(b_1T^2/2+T^4/8)
    =-\frac3{16}\frac{15}{16}
     -\frac3{64}\frac34
     +\frac18\frac{45}{32}
    =-\frac9{256}.
\]
This proves the first expansion in (1).

## 4. Bad-pinned correction

Set \(\epsilon=\beta^{-1/2}\),
\(h_a=\epsilon X,h_b=\epsilon^2Y\).
The bad extracted exponential is
\[
 \exp(-X^2/2-4Y)
               \exp(\epsilon XY+\epsilon^2Y^2/2).
\]
The leading prefactor and limiting
density are those of N33r. The
amplitude (4) has first two
coefficients in \(\epsilon\):
\[
 \begin{split}
 q_1&=-3X/8,\\
 q_2&=-X^2/128-3Y/8-3/32 .
 \end{split}
\]
The exponential's first coefficient
is \(XY\), its second
\((Y^2+X^2Y^2)/2\).
The first correction after multiplication
is \(X(Y-3/8)\). The normalized leading
density factors as a positive \(X\)
with density proportional to
\(X^{1/2}e^{-X^2/2}\), and an independent
Gamma \(Y\) of shape \(3/2\), rate 4.
Because \(\mathbb EY=3/8\), this
correction is zero.

For the second coefficient use
\(\mathbb EX^2=3/2\),
\(\mathbb EY^2=15/64\),
and independence:
\[
 \begin{split}
 &\mathbb E\big[
   q_2-3X^2Y/8+(Y^2+X^2Y^2)/2\big]\\
 &= -3/256-36/256-24/256-54/256
                             +30/256+45/256
  =-21/128 .
 \end{split}
\]
The uniform remainder is \(O(\epsilon^3)\).
To see this on the corner
\(0\le X\le1/\epsilon,\ 0\le Y\le1/\epsilon^2\),
the exact extracted exponential is bounded
by \(e^{-X^2/4-5Y/2}\), as in N33r.
The positive Taylor remainder after the
displayed \(\epsilon^2\) terms is dominated
by \(\epsilon^3\) times a polynomial in
\(X,Y\), multiplied by the exact correction
exponential. Equations (3)--(4) have the
same polynomial remainder bounds after
the substitutions, since \(a,b\ge1\).
Use the integrable majorant with
\(\sqrt{XY}\), and extend the coefficient
integrals to infinity with exponential
tails. This proves the second expansion
in (1).

## 5. Conditional energy and positive replica consequences

Let \(F=F_\pm\) denote the respective
relative block energy, with minimum zero,
under its normalized tilted conditional
law at that exact pinned star. For real
\(s>-1\),
\[
        \mathbb E_\beta e^{-s\beta F}
             = A_\pm((1+s)\beta)/A_\pm(\beta).
\]
Thus as \(\beta\to\infty\) the law of
\(\beta F\) converges to Gamma shape
\(\alpha_+=9/2\) or \(\alpha_-=15/4\),
respectively, with unit rate. The ratio
at a fixed negative \(s>-1\) gives a
uniform exponential-moment bound, so
the first and second moments converge
as well. In particular
\[
           \beta\,\mathbb E_\beta F\to\alpha_\pm,\qquad
           \beta^2\operatorname{Var}_\beta F\to\alpha_\pm.
\]
These are conditional pinned-star
statements, not physical lattice
thermodynamic limits.

For the N32b unshifted affected-plaquette
weights, the good pin already has maximum
one. The bad root pin has one negative
face in its six affected plaquettes,
and (1) of N33r proves its minimum
ordinary plaquette cost is two.
Its unshifted conditional partition is
therefore \(e^{-2\beta}A_-(\beta)\),
whereas the good one is \(A_+(\beta)\).

At fixed exact exterior, N32b's
replica truncation retains fraction
\(1-(1-A)^{m+1}\) of any nonzero
conditional variance. For fixed target
fraction \(f\in(0,1)\) and \(A\to0\),
the smallest number of terms \(m+1\)
satisfies
\[
         m+1\sim-\log(1-f)/A .
\]
Thus the required unshifted replica
order grows as \(\beta^{9/2}\) at
the good pin and as
\(e^{2\beta}\beta^{15/4}\) at the
bad pin, with the explicit inverse
constants in (1). If the exact
maximum weight at the bad pin is
factored into the unchanged exterior
factor, the relative conditional
weight becomes at most one with
partition \(A_-\), and the
exponential factor disappears,
leaving order \(\beta^{15/4}\).
A general joint-factor tensor
contraction would need a justified
pin-dependent normalization or a
uniform alternative bound; these
two exact pins do not provide one
for arbitrary exterior configurations.

The exact integral (2) and the
asymptotic coefficients (1) supply
independent finite-dimensional
controls for a registered CUDA
quadrature and directed CPU reader.
They do not certify any full
non-Haar block-generator spectral
gap, a uniform weak inequality, or
the continuum mass gap.
