# YM-CMV7. Carry range defects through the reverse variance recurrence

## Proposed result

For a reverse two-level variance comparison with energy splitting,
carry the weak defect as a coefficient of the **squared total range**
through all steps. This avoids multiplying the previous weak defect
by the physical window volume at each stage. The positive constants
take a minimum with a geometric cube enlargement loss, and the weak
defects add. If the physical cube and observation-window halos have
summable lengths, the coarse geometry can remain uniformly bounded
through arbitrarily many finer steps. The range form of the defect
is sufficient for the finite-window covariance argument R552ar.

This is a conditional bookkeeping lemma for the improved reverse
energy comparison and the finite-window bisection CMV6a–b.
No actual estimate of a stage's native posterior variance, ordinary
coarse variance, joint-law trial error or collar coupling is proved.
No measurement or Lean execution.

## 1. Reverse comparison with global range charges

Use the same actual finite hidden-observed marginals as the
reverse variance comparison. At stage \(i\) the coarser
observed marginal is \(\nu_i\) on a physical observation
window, and the finer target marginal \(\nu_{i+1}\) is
inside it with the needed observation halo. Denote their
normalized truncated cube conditional variance sums by
\(\mathcal E_i,\mathcal E_{i+1}\).
For each of the aligned fine-grid shifts \(q\), let
\(Y^q\) be the auxiliary shifted observation of the actual
finer law. Let \(f\) be a real bounded fine invariant test
on the finer target window, and
\(g_q=\mathbb E[f\mid Y^q]\) its conditional mean on the
observed window. In particular \(O(g_q)\le O_f\), where
\(O\) denotes the total range over the relevant space.
Assume the earlier stage has
\[
         \omega_i\operatorname{Var}_{\nu_i}(g)
               \le \mathcal E_i(g)+\eta_i O(g)^2.                \tag{1}
\]
If the assumed earlier-stage inequality instead uses
\(\varepsilon_i\mathcal J_i(g)\), one may initially take
\(\eta_i=\varepsilon_i M_i\), where
\(M_i=v_i^{-4}\#\{x:V_{x,i}\cap\Omega_i\ne\varnothing\}\)
is the normalized count of its truncated \(v_i\)-cubes
meeting the observed window \(\Omega_i\).

Use a coarse cube side \(v_i\) and an enlarged fine comparison
cube side \(u_i=L_i(v_i+2b_i)\), with \(b_i\ge0\)
an integer padding in coarse cells, \(L_i=a_i/a_{i+1}\).
Write
\[
        A_i=\left(\frac{u_i}{L_i v_i}\right)^4
              =\left(\frac{v_i+2b_i}{v_i}\right)^4\ge1 .
\]
Let \(P_{i,q}(f)\) be the aligned posterior energy form from
CMV6a and the improved reverse comparison: conditional
variance of \(f\) given \(Y^q\) and the finer target
coordinates exterior to each enlarged cube \(u_i\) based
at the aligned shifted coarse grid, normalized by
\((v_i+2b_i)^{-4}\).
Use the same truncated cubes and exact joint laws in
the fine ordinary form and in this posterior form. Suppose
the posterior part has
\[
 \omega_{p,i}\,\mathbb E_q\mathbb E\operatorname{Var}(f\mid Y^q)
                 \le \mathbb E_q P_{i,q}(f)+\eta_{p,i}O_f^2,     \tag{2}
\]
where an averaged inequality suffices. Also suppose the
energy-split comparison has
\[
 \mathbb E_q\mathcal E_i(g_q)
     \le A_i\left(\mathcal E_{i+1}(f)
                         -\mathbb E_q P_{i,q}(f)\right)
                    +3\delta_i M_i O_f^2 .                     \tag{3}
\]
Here \(\delta_i\) is an upper bound on the averaged joint TV
from conditional product of the varied coarse cube and the
fine exterior of its enlarged comparison cube, given the
other coarse observations. If the split comparison is
proved with another explicit universal error multiplier,
replace 3 in this note by that multiplier. Equation (3)
is a separate physical input, not a consequence of (1)
or (2); it also requires the exact shift-averaged cube-base
count.

By the law of total variance, for every shifted channel
\(\operatorname{Var}_{\nu_{i+1}}(f)
=\mathbb E\operatorname{Var}(f\mid Y^q)
     +\operatorname{Var}_{\nu_i}(g_q)\).
Divide (1) for \(g_q\) by \(A_i\), average over shifts, and
then substitute (3). Add (2). The aligned posterior
energies cancel, using exactly the same posterior forms
in both inequalities. This gives
\[
 \boxed{\quad
 \omega_{i+1}\operatorname{Var}_{\nu_{i+1}}(f)
        \le \mathcal E_{i+1}(f)+\eta_{i+1}O_f^2,\quad
   \omega_{i+1}=\min(\omega_{p,i},\omega_i/A_i),\quad
   \eta_{i+1}=\eta_{p,i}+\frac{\eta_i+3\delta_i M_i}{A_i}.
 \quad}                                                         \tag{4}
\]
The coarse test's global range bound \(O(g_q)\le O_f\)
is sufficient; no worst-case conditional posterior
coupling estimate for its individual coarse cube oscillations
is needed. This is why the defect is carried in the
range form (1). Converting at every stage from
\(\eta_i O(g)^2\) to a fine local oscillation sum would
unnecessarily multiply the existing defect by powers of the
number of cubes in the window.

## 2. Common constants and additive defects over stages

If all stage posterior constants obey a common
\(\omega_{p,i}\ge\omega_p>0\), direct iteration of (4) gives
\[
 \begin{split}
   \omega_n &\ge
             \frac{\min(\omega_k,\omega_p)}
                         {\prod_{i=k}^{n-1} A_i},\\
   \eta_n &\le
             \eta_k+\sum_{i=k}^{n-1}
                           (\eta_{p,i}+3\delta_i M_i).
 \end{split}                                                     \tag{5}
\]
The defect estimate uses \(A_i\ge1\); its exact recurrence
may of course be smaller. Each error pays the volume of
only its own window and the fixed physical cube normalization,
rather than a product of all subsequent window volumes.
A posterior variance estimate such as CMV6a can itself
be retained in range form: before the last local-oscillation
conversion in that note, its defect cost is at most
\(2\bar\eta\, (N_T-1)O_f^2\), for \(N_T\) padded tiles
and averaged complement-TV bound \(\bar\eta\), with
the corresponding fixed positive variance coefficient
after normalization of the leaf energy. This is an
appropriate form of (2).

Choose the output fine block of one comparison as the
coarse block of the next, meaning \(v_{i+1}=u_i\).
For physical cube lengths \(\ell_i=v_i a_i\) this gives
\[
       \ell_{i+1}=\ell_i+2b_i a_i,\qquad
             \prod_{i=k}^{n-1}A_i=(\ell_n/\ell_k)^4 .             \tag{6}
\]
Thus summability of the physical padding lengths \(b_i a_i\)
keeps the geometric loss bounded. In particular if the
initial physical cube side has a fixed positive lower
bound and the sum of all padding lengths has a fixed
upper bound, the right side of the first line of (5)
has a common positive lower bound.

The enlarged observation windows required by the local
conditional comparisons may likewise be accommodated by
starting with a physical observation window of side
\(P_k\) and choosing a finer target window inset from
the preceding observation window by a physical halo
\(h_i a_i\) on each face, with an additional mesh unit if
needed for exact centered alignment. If these halo lengths
are summable, the final target still contains any prescribed
fixed physical support once \(P_k\) is sufficiently large.
The observation windows can be made rectangular in their
own aligned grids; rounding an inner window further inward
costs at most a mesh unit on each face.

One sufficient scale regime for the lengths alone is to
take mesoscopic padding and halo cells of order
\(1+s_i^2\) where \(s_i=\log(1/a_i)\).
Then \(a_i s_i^2\) is summable because the native mesh
decreases at least geometrically. A bisection overlap in
CMV6a can use any positive integer
\(h\le\lfloor u/32\rfloor\); its counting proof only uses
that upper bound. Hence there is no combinatorial need
to take an overlap of fixed physical width at every
stage. Mesoscopic overlaps can meet these summable-length
requirements if the actual conditional comparison estimates
give sufficiently small errors at those widths.
In particular any loss from stage-dependent local
reset constants or block comparison radii must be checked
separately. The mere existence of fixed-stage constants
at fixed \(L,J\) does not show that these halo widths
are sufficient on an actual growing schedule.

A finite rectangular observation window with physical
side at most \(P_k+O(a_i)\) and physical cube side
\(\ell_i\ge\ell_->0\) has
\[
       M_i \le (P_k/\ell_-+C)^4
\]
for a universal rounding constant. Indeed there are at most
the site's window length plus \(v_i-1\) choices of cube
base in each coordinate giving a nonempty intersection.
This bounds the normalized count of bases by a physical
volume ratio, uniformly in the later mesh.
For \(P_k=O(s_k^2)\), as in R552ar, this is polynomial in
the fixed starting scale \(s_k\), not in the later finest
number of mesh cells.

If the nonnegative finite-stage errors
\(\eta_{p,i},\delta_i\) have uniform bounds smaller than
every fixed power of \(a_i\) on the stages and fitting
regulators being used, their sum over \(i\ge k\) is
smaller than every fixed power of \(a_k\).
For each desired power, apply the uniform estimates at
a slightly larger exponent and sum using
\(a_{i+1}\le a_i/3\).
With \(P_k\) polynomial in \(s_k\), the normalized
window count cannot spoil that conclusion. The initial
\(\eta_k\), and any other error entering the finite-stage
hypotheses, must also admit the indicated control.
Importantly, a zero ordered return at each separately
fixed stage does **not** justify summing all stages up to
a moving finest cutoff. For example the error array
\(e_{i,N}={\bf1}_{i=N-1}\) has zero \(N\)-limit at every
fixed \(i\), but its sum to \(N-1\) is one.
One must have summable bounds on the actual stages used
in a common finite proof or another justified uniform
comparison. This is distinct from CMV5's valid selection
of one already established fine inequality from several
fixed intermediate levels.

## 3. Application to finite-window covariance with a range defect

A squared-global-range defect is admissible directly in
R552aq/R552ar's propagation argument. For clarity, assume
on its actual marginal window law \(\nu\)
\[
             \omega\operatorname{Var}_\nu(f)
                       \le\langle f,Af\rangle_\nu+\eta O_f^2 ,
\]
with its exact conditional block generator \(A\).
Run the trial collar generator \(B\) and write
\(f_s=e^{-sB}f\). Its updates preserve the interval
between the infimum and supremum of \(f\), so
\(O_{f_s}\le O_f\).
The derivative of the actual-law variance is, as in
R552aq (9),
\[
       \tfrac12\frac d{ds}\operatorname{Var}_\nu(f_s)
        =-\langle f_s-\nu f_s,Bf_s\rangle_\nu .
\]
Substitute the range-defect inequality for the exact
\(A\) term. The difference between the two generators is
controlled by the same weighted local oscillation
propagation and collar error in R552aq/R552ar.
For a nonconstant local \(f\), the normalized count
\(s_f\) of cube bases meeting its support is at least
one: even one support cell belongs to \(n^4\) translated
cubes, also when counting their intersections with the
marginal window. Thus the contribution
\(\eta O_{f_s}^2\) is bounded by
\(\eta s_f O_f^2 e^{Qs}\).
The variance integral and final covariance argument
of R552ar therefore go through with \(\eta\) in place
of its local oscillation coefficient \(\epsilon\).
Constant functions have zero centered covariance and
can be omitted.

Alternatively, CMV6a (3) on the final finite marginal
gives \(O_f^2\le24^4 N_T\mathcal J_{u,\Lambda}(f)\),
where \(N_T\) grows polynomially in the fixed physical
window ratio. Converting the defect once at this
final window gives the original local-oscillation form
of R552ar. This also preserves superpolynomial decay
whenever \(\eta\) has that rate in the starting mesh.
The amplitudes of the bounded native replacements are
still paid in R552ar's stated manner and its actual
collar influence premise remains required.

## 4. Geometry of boundary coarse updates

For the finite-window energy comparison (3), the coarse
update \(W_y\) may be truncated at the observation window
boundary. The enlarged aligned fine comparison cube is
also intersected with the finer target window.
It is not enough to assert an outward posterior coupling
only for cubes deep inside the observed window.

A proposed sufficient geometry for the physical coupling
input is to infect both the exterior of the observed
window and the changed coarse block \(W_y\) at the start,
including their full fixed comparison-window halos.
Explore the common observed region between them, requiring
a common-good front as in LEM8z and its outward variant
LEM8zrs. The exterior of the fine near cube *within* the
finer target window lies at distance at least the smaller
of the physical observation inset and the physical
fine-cube padding from this initial infected region,
up to fixed margins for the local supports and lattice
rounding. Thus a seed-path comparison would pay the
joint fine-exterior discrepancy by a rare path from
either the changed cube or the unobserved outer boundary.
The count of possible path starts can depend on the
finite physical window as above. Coarse cubes disjoint
from the observed window have zero coarse energy and no
posterior influence error.

This is only a proposed application geometry for the
separate conditional comparison at each actual native
stage. It still needs the local trial or genuine
posterior estimates that hold under the required
conditioning pins and observations. The range-defect
recurrence (4) and bounds (5)–(6) presuppose (2)–(3) at
every stage to which they are applied. Neither the
outer/inward exploration nor a local block comparison
by itself establishes the missing coarse/Poincare or
induced-input controls.
