# YM-R428c C7e. Both ends of the first Wilson excitation band

## Result

Use [C7d-2](YM-R428c-wilson-sextic.md) at `156044a7`, on
even periodic spatial cubes of side \(L\ge10\). The assertions
are conditional on that calculation and the uniform analytic
bounds of [C7c](YM-R428c-wilson-isotropic.md). Use isotropic
coupling \(\beta>0\) sufficiently small, with a single window
independent of L. Put
\[
 x=I_2(\beta)/I_1(\beta),\quad p_*=(\pi,\pi,\pi),\quad
 h=2\pi/L,\qquad \rho=4\sin^2(\pi/L).
\]
The following describe the **entire first group** of
\(3L^3\) physical excitation energies, in log-ratio units.
Let g and H denote its bottom and top.

| Energy in this group | Momenta | Multiplicity |
|---|---|---:|
| g | zero | 1 |
| second distinct energy | \((\pm h,0,0)\) and permutations | 6 |
| second highest distinct energy | \(p_*+(\pm h,\pm h,0)\) and permutations | 12 |
| H | \(p_*\) | 3 |

Momenta are modulo \(2\pi\). The simple minimum is from C7c.
The two edges have expansions
\[
\begin{aligned}
 g&=-4\log x+2x^2-\frac{98}3 x^4-\frac{20984}{405}x^6+O(x^8),\\
 H&=-4\log x+2x^2-\frac{14}3 x^4+\frac{14656}{405}x^6+O(x^8).
\end{aligned}
\]
The two spacings from the edges to their nearest distinct
energy in this table are respectively
\[
 \boxed{\delta_{\rm low}=\rho x^4(7/3+O(\rho+x^2)),\qquad
        \delta_{\rm high}=2\rho x^6(1+O(x^2)).}                \tag{1}
\]
The finite-size losses from the upper edge are smaller
by two powers of x. At fourth order there are exact ties
between the corner and whole lines in momentum. The sixth
order breaks those ties. In particular the upper edge of
the infinite-side symbol also occurs only at the corner.
This is a property of a low group, not a largest energy
of the unbounded spectrum.

**Status.** Proposed analytic consequence of the cited
inputs. The isotropic coefficients already appear in
[Münster (1985), eq. (28)](https://www-library.desy.de/preparch/desy/postpr/1985/desy85-007.pdf#page=6).
Here the issue is the location and uniform control of the
extrema for a nonzero coupling, also as momentum spacings
shrink. The spatial mesh remains fixed.

## 1. Symbols and uniform edge errors

In the centered orientation basis of C7c let
\[
 X_i=2\cos(k_i/2),\quad R=|X|^2,\quad
 Q=12-R=4\sum_i\sin^2(k_i/2).
\]
Use \(U=G+4I\ge0,\ W=C+2I=XX^*\ge0\), with the incidence
factorizations in C7c. The perpendicular adjacency A has
entries \(X_i X_j\) off the diagonal and zero diagonal. Thus
\[
           D=U+W=RI+2A,\qquad U-10W+2A=2D-RI-11W .           \tag{2}
\]
At \(p_*\) both U and W vanish. At zero D has eigenvalues
\(28,4,4\). The all-order matrix at zero commutes with
permutations of the three normals, so is scalar on the
invariant line and on its orthogonal plane. At \(p_*\) it is
a scalar on all three orientations. Indeed, a face with
normal i has a half shift in exactly the other two coordinates.
Reflection in one coordinate sends the corner to the same
momentum modulo \(2\pi\), acting by \(+1\) on its normal and
\(-1\) on the other two face types. These symmetries force
a diagonal matrix. Permutations then make all entries equal.
Both assertions apply directly to the Riesz chart because
the free projection and the normalization of the chart
intertwine the spatial symmetries.

For each remainder of order \(O(x^j)\) used below, the
difference from its value at \(p_*\) is \(O(x^j R)\)
and from zero is \(O(x^j Q)\). Here the lower estimate uses
the expansion through degree four, so \(j=6\) suffices.
To verify the factors, first work with the limiting symbol
of C7c. A fixed smaller complex strip and Cauchy give
the same order for two momentum derivatives. Inversion
acts evenly at zero and at the corner, since all three
phases under a full \((2\pi,2\pi,2\pi)\) shift are positive.
Hence the linear terms vanish. Taylor's inequality near
the indicated point and boundedness away from it give
the claim. Representatives near the corner may be lifted
through the boundary using the centered diagonal signs.
The scalar corner is invariant under this change.

For the finite grids, order-n coefficients stabilize on tori
of side exceeding \(c_1(n+1)\) in the expansion in s, as
in C7c §3. They agree for all t in the small disk there.
Cauchy and the geometric tail give an error \(O(x^j e^{-c_2 L})\)
in the remainder on large grids, after discarding the fixed
number of powers j. On the other finitely many sides use
the uniform bound for that same remainder. Both R and Q
are at least \(\rho\) if nonzero. This absorbs the
exponential discrepancy, and the finite set only costs a
constant. Equivalently the correction is controlled
relative to the squared momentum distance even at the
nearest nonzero grid points. In these estimates changes of
the centered signs must be made for the whole matrix on
the chosen lift.

## 2. Upper edge and its nearest shell

Subtract the corner matrix from the log-energy matrix
\(\mathcal E(k)\) of C7d-2. By (2),
\[
 \mathcal E(k)-\mathcal E(p_*)=
  -x^4(1-2x^2)D-x^6(RI+11W)+O(x^8 R).                       \tag{3}
\]
Consequently every energy at \(k\ne p_*\) is at most
\(H-x^6 R(1-O(x^2))\). Take the real part of the quadratic
form on a normalized right eigenvector. This works for
the possibly non-Hermitian exact chart. Its true energies
are real. The same argument for the limit uses either
C7c or convergence from finite momenta. The strict
corner assertion follows.

At \(k=p_*+(h,h,0)\), \(X=(d,d,0)\) with \(d^2=\rho\).
The vector \((1,-1,0)\) belongs to the kernels of D and W.
It remains an exact eigenline, since exchange of coordinates
one and two acts by permutation. The other two dimensions
are invariant under that exchange and have \(D\ge RI\)
there. Thus precisely one of the three energies has loss
\(2\rho x^6+O(\rho x^8)\). Its twelve copies are related
by spatial symmetry.

To see that these are the nearest, the smallest positive R
is \(\rho\) on the axial neighbors of the corner, where
\(D=RI\). Their losses are of order \(x^4\rho\).
The only remaining points with \(R<3\rho\) are the twelve
just considered, since a displacement by two grid units
costs \(4\cos^2(\pi/L)\rho>3\rho\) in one direction.
On \(R\ge3\rho\) the bound from (3) exceeds the loss of
the twelve when x is sufficiently small uniformly in L.
This proves the upper part of (1).

## 3. Lower edge and its nearest shell

For a unit vector y,
\[
  y^*Ay=|\textstyle\sum X_i y_i|^2-\sum X_i^2 |y_i|^2
        \le \tfrac23 |\textstyle\sum X_i y_i|^2
        \le \tfrac23 R.
\]
Thus \(\lambda_{\max} D\le7R/3\). Write
\(g_*=g+4\log x\) for the shifted minimum. For some
\(d_x=84x^6+O(x^8)>0\), and the projector \(P_\perp\)
off the constant orientation,
\[
  \mathcal E(k)=g_* I+x^4(28I-D(k))+d_x P_\perp+O(x^6Q).        \tag{4}
\]
To check the sign of \(d_x\), the transverse splitting at
zero from C7d-2 is \(24x^4+84x^6+O(x^8)\) and
\(28I-D(0)=24P_\perp\). Section 1 controls the difference
of the remaining terms from their zero-momentum value.
Every energy at momentum k is at least
\(g+x^4(7/3-O(x^2))Q\).

At one axial neighbor of zero, \(X=(\sqrt{4-\rho},2,2)\).
The constant vector gives a Rayleigh increment for the
Hermitian part displayed explicitly in (4) of
\[
 x^4\rho\left(1+\frac{16/3}{2+\sqrt{4-\rho}}\right)
                     <\tfrac52 x^4\rho .
\]
There is just one eigenvalue at this scale. Indeed,
\(D=RI+2(XX^*-\operatorname{diag}X_i^2)\) has second
eigenvalue at most R by rank one. Thus the second eigenvalue
of the displayed reference matrix in (4) is at least
\(g_*+16x^4\). Switching on the \(O(x^6\rho)\) perturbation
preserves the count by a resolvent contour around the simple
root of that Hermitian reference, and it moves this root by
at most the perturbation norm. Every other nonzero momentum
has \(Q\ge2\rho\), and the two higher zero-momentum energies
are already separated. The six symmetry-related axial points
therefore yield the next energy. Expanding the upper
Rayleigh estimate at \(\rho=0\) and using the lower bound
proves (1).

## 4. Unequal couplings

For small nonzero s and small \(t>0\) satisfying
\(t\ge M s^2\) with a sufficiently large fixed M, the
corner and its twelve nearest **energy** neighbors at the
upper edge persist. More precisely the spacing there is
\[
  2\rho\,\frac{s^4t^2}{4096}
       \left[1+O(t^2+s^2+s^4/t^2)\right].
\]
The error in brackets can be made uniformly smaller than
\(1/10\) by first increasing M and then shrinking the window.

Indeed, replace A in C7d-2 (1) by \((U+W-RI)/2\), and
subtract the corner. The resulting matrix has the form
\[
 -\alpha U-\delta W-\frac{s^4t^2}{4096}RI+
            O\!\left(R(s^4t^4+s^6t^2+s^8)\right),
\]
where
\(\alpha=(s^2t^2/256)(1+O(s^2+t^2))\) by C7a, and
\(\delta=(s^4/256)(1+O(s^2+t^2))\).
The R factor follows as in §1 using that the whole
quadratic s term was retained. Both positive coefficients
dominate \(s^4t^2/4096\) uniformly as the window shrinks.
Sections 1 and 2 apply with \(\min(\alpha,\delta)D\)
as lower form for \(\alpha U+\delta W\), which still
annihilates the exchange-odd vector on the twelve points.
The assertion here concerns only the upper shell. This
estimate leaves more extreme ratios \(t/s^2\) open.

All of these statements use small bare couplings. They
do not imply a gap in a continuum scaling limit.
