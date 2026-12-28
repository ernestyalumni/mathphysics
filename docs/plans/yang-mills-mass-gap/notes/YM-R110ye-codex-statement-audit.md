# YM-R110ye. Independent statement audit of the joint small-torus theorem

**Verdict.** The numbered items 0–6 are supported by the fourth-version
formal statement at `76a75868f`, with the lattice, sector, and subsequence
scopes below. The opening sentence should restrict what passes to zero
spacing to the spectral and flux-energy data of items 5–6. This was a
source-level comparison of statements. The registered compilation and
kernel replay are recorded in the original evidence.

## Geometry and quantifiers

The finite lattices have sides $(x,Y,L_N,L_N)$ in lattice units. For
a site $z$, write

$$
 U_{ij}(z)
 =U_i(z)U_j(z+\widehat i)
       U_i(z+\widehat j)^{-1}U_j(z)^{-1},\qquad
 S_\vartheta(U)=
 \sum_{z,i<j}\left(1-
 s_\vartheta(z,i,j)\frac{\operatorname{Re}\operatorname{tr}U_{ij}(z)}2
 \right).
$$

The compact-plane stack $(i,j)=(2,3)$, $z_2=z_3=-1$ modulo the
periods, has sign $-1$. When $\vartheta=1$, the $(0,1)$ stack
at $z_0=z_1=-1$ also has sign $-1$. The other signs are $+1$.
With Haar product measure and $Z_\vartheta=\int e^{-\beta S_\vartheta}\,dU$,
the two sector functions are

$$
 A_\epsilon(x,Y;L_N,\beta)=\tfrac12(Z_0+\epsilon Z_1),
 \qquad \epsilon\in\{+1,-1\}.
$$

These are the definitions in `PrintJoint.out.txt`, lines 174–209.
The finite-volume expectation in `PlaneState` is the normalized sum
over the two long-plane twist actions, with the short-plane twist in
both terms. It is the zero-long-electric-flux expectation
$$
 \langle F\rangle_{x,Y,L_N,\beta}
 =\frac{\displaystyle
     \sum_{\vartheta=0}^1\int F(\operatorname{unwrap}U)e^{-\beta S_\vartheta(U)}\,dU}
         {Z_0+Z_1}.
$$

Write $B$ for the prescribed lower threshold on the actual coarsest
Wilson coupling $\beta(0)$. The quantifier order in `JointPage.lean`,
lines 91–106, is

$$
 \exists D\in\mathbb R\
 \forall\eta>0\
 \exists C\in\mathbb R,\ k\in\mathbb N\
 \forall B\in\mathbb R\
 \exists P,d,\beta,\sigma^{\rm lat},\mu\
 \bigl[\beta(0)\ge B,\ \text{items 0--4},\
        \exists\phi,s,e:\ \text{items 5--6}\bigr].
$$

Here $d:\mathbb N\to\mathbb N$, $\beta,\sigma^{\rm lat}:\mathbb N\to\mathbb R$,
and $\mu_N$ is a measure on the unwrapped links. Put $L_N=P d_N$.
The subsequence $\phi:\mathbb N\to\mathbb N$ is strictly increasing
and shared by both sectors and every integer circle length $j\ge6$
in the cutoff limit. The witnesses may depend on $B$ and $\eta$.
The single $D$ is chosen before $\eta$. The proof supplies the
closed theorem `YM.Bridge.theorem_joint_pi : OnePage.TheoremJointPi`
in `JointMain.lean`, lines 217–248. The conditional lemma
`joint_of_window` is antecedent to this theorem and its window is
discharged in `theorem_joint`, lines 193–204.

## Items 0–4 at finite spacing

**0. Scale.** Let $c=11/(3\pi^2)$, $\delta_N=\beta(N)-\beta(0)-c\log d_N$.
The statement requires

$$
 \begin{aligned}
  d_0&=1,& d_N&\ge3^N,&
  100\bigl((\log\beta(0))^2+1\bigr)&\le P\le C(\log\beta(0))^k,\\
 |\delta_N|&\le10^{-6}\log d_N \quad(\forall N),&
 \frac{\beta(N)}{\log d_N}&\longrightarrow c .
 \end{aligned}
$$

The ratio at $N=0$ plays no role in the limit. Since $P\ge100$
and $d_N\ge3^N$, the choice of length unit $\ell>0$ gives
$a_N=\ell/(P d_N)\le\ell/(100\,3^N)\to0$. Even if the abstract
witness $d$ is not monotone, this limit still holds. Divisibility of
successive $d_N$ is absent from this statement. The slope limit
separately gives $\delta_N/\log d_N\to0$.

For example, with the leading perturbative length convention
$a_N^{(1)}\Lambda=e^{-\beta(N)/c}$, one obtains

$$
 \begin{aligned}
 L_N a_N^{(1)}\Lambda
 &=P d_N\exp\!\left(-\frac{\beta(0)+c\log d_N+\delta_N}{c}\right)\\
 &=P e^{-\beta(0)/c}e^{-\delta_N/c}
 =P e^{-\beta(0)/c}d_N^{o(1)} .
 \end{aligned}
$$

The last factor need not converge to a positive constant. This
calculation interprets the coupling information and supplies no
nonperturbative matching of the scale $\Lambda$.

**1–2. Gap and first mass.** A `Reads` family has
$\lambda_*>0$, $0\le\lambda_j\le\lambda_*$,
$\sum_j\lambda_j^2<\infty$ and
$A_\epsilon(x,Y)=\sum_j\lambda_j^x$ for every integer $x\ge2$.
For either $\epsilon$ and every integer $Y\ge6L_N$, the
`gap` field explicitly gives a reading and then requires every
reading to satisfy

$$
  j\ne *\ \Longrightarrow\
  \frac{\lambda_j}{\lambda_*}\le e^{-(13/10)/L_N}
  \ \Longrightarrow\
   -L_N\log(\lambda_j/\lambda_*)\ge 13/10
   \quad(\lambda_j>0).
$$

The field `mass` uses integer $Y=jL_N$, $j\ge1$.
Set $a=\pi-\eta,\ b=\pi+\eta$. The existence of a reading is again
explicit. Every reading satisfies both a universal upper bound on
non-top ratios and an attained positive lower bound by some
non-top index,

$$
   e^{-b/L_N}
   \ \le\ \max_{i\ne *}\frac{\lambda_i}{\lambda_*}
   \ \le\ e^{-a/L_N}.
$$

To see attainment, a positive lower witness $q>0$ leaves only
finitely many eigenvalues $\lambda_i\ge q\lambda_*$, since otherwise
$\sum_i\lambda_i^2$ diverges. Take the maximum over that finite set.
Taking negative logs after multiplication by $L_N$ places the
least non-top mass, in units of $1/\ell$, in $[a,b]$.
For $0<\eta<\pi$ the upper ratio bound also implies strict
separation on these integer circles. The `gap` and `mass`
fields are at `JointPage.lean`, lines 53–57, with `Reads` and
`MassBetween` expanded in `PrintJoint.out.txt`, lines 85–97.

These conclusions concern excitation energies above the chosen top
within each sector. A comparison between the two sector tops is the
separate flux statement. `JointOperator.lean`, lines 23–34, gives
the actual compact, positive self-adjoint lattice operator and simple
top for $Y\ge6L_N$ when $\beta(0)\ge0$. This hypothesis is available
by choosing $B\ge0$ in the joint theorem. Indeed
$$
 \beta(N)\ge\beta(0)+(c-10^{-6})\log d_N\ge0 .
$$

**3. Flux and tension.** For $Y\ge6L_N$ the readings of the two
sector spectra exist. Write $\lambda_{*,\pm}(Y)$ for their tops,
$y=Y/L_N$, and
$\tau_N=L_N^2\sigma_N^{\rm lat}$.
Then `TensionBox` gives

$$
 \begin{aligned}
 &\left|\log\frac{\lambda_{*,+}(Y)}{\lambda_{*,-}(Y)}
                  -\sigma_N^{\rm lat}Y\right|
 \le\frac{11}{8Y}e^{-Y/L_N}\\
 &\hspace{12mm}\Longrightarrow\
 \left|L_N\log\frac{\lambda_{*,+}(Y)}{\lambda_{*,-}(Y)}
                  -\tau_N y\right|
 \le\frac{11}{8y}e^{-y}.
 \end{aligned}
$$

The tops are positive, and the power sums determine their values.
In fact

$$
 \lambda_*^x\le A_\epsilon(x,Y)
 \le\lambda_*^{x-2}\sum_i\lambda_i^2
 \quad\Longrightarrow\quad
 \lambda_*=\lim_{x\to\infty}A_\epsilon(x,Y)^{1/x}.
$$

Thus the universal statement over pairs of readings concerns the
same flux energy. The remaining clauses give
$0<s_0\le\tau_N\le\eta$ for all $N$ and
$\tau_N\ge e^{-D\beta(0)}$ eventually, for this sequence.
The lower bounds have different quantifiers. The eventual bound
can shrink as the initial coupling weakens. See `JointPage.lean`,
lines 59 and 98–102, and `PrintJoint.out.txt`, lines 98–106.

**4. Plane state, correlations, and area law.**
`PlaneState` specifies a probability measure invariant under both
integer translations of the long plane. For a bounded measurable
real function $F$ supported on the projected rectangle $u\times v$
and $|F|\le A$, it supplies

$$
 \left|\langle F\rangle_{x,Y,L_N,\beta(N)}-\int F\,d\mu_N\right|
 \le3A \exp\!\left[-\frac{13}{40}\frac{\min(x,Y)}{L_N}\right]
 \quad\bigl(\min(x,Y)\ge \max(6L_N,4\max(u,v))\bigr).
$$

`Decorrelates` applies to bounded measurable real $F,G$ supported
on that common projected rectangle. With $|F|\le A,\ |G|\le B'$
and translation $(t,s)$, it gives

$$
 \left|\operatorname{Cov}_{\mu_N}(F,G\circ\operatorname{move}(t,s))\right|
 \le AB' e^{-(13/10)r/L_N}
 \quad\bigl[(u\le w\ \land\ u+r\le|t|)
      \ \lor\ (v\le w\ \land\ v+r\le|s|)\bigr]
$$

for every $w\in\mathbb N$. The rectangle only bounds the first two
coordinates and can include all compact directions. These are
axial separations. The separate finite-spacing result YM-R110yi
uses the bound $\pi-\eta$ in place of $13/10$ for
$0<\eta<\pi$ and witnesses with nonnegative $\beta(0)$.
It gives a correlation upper bound.

For a rectangular Wilson loop in the $(0,1)$ plane at any base
point, with lattice lengths $R,T\in\mathbb N$,

$$
 \left|\langle W_{R,T}\rangle_{\mu_N}\right|
 \le e^{-\sigma_N^{\rm lat}RT}
 =e^{-\tau_N(RT/L_N^2)}.
$$

Here $RT/L_N^2$ is area in units of $\ell^2$, and the same
$\sigma_N^{\rm lat}$ occurs in item 3. These checks come from
`PrintJoint.out.txt`, lines 107–151 and 212–232.

## Items 5–6 along the common cutoff subsequence

**5. Spectral data.** Write $L'_n=L_{\phi(n)}$. For every
$\epsilon=\pm1$, integer $j\ge6$, every real $t>3$, and
every integer sequence $x_n$ with $x_n/L'_n\to t$,
`LimitAt` requires convergence for every sequence of readings,

$$
 \frac{A_\epsilon(x_n,jL'_n;L'_n,\beta(\phi(n)))}
       {(\lambda_{\epsilon,*,n})^{x_n}}
 \longrightarrow 1+\sum_{k\ge0}r_{\epsilon,j}(k)^t,
 \qquad 0\le r_{\epsilon,j}(k)\le e^{-13/10}.
$$

The time clause has test sequences, since $x_n=\lfloor t L'_n\rfloor$
satisfies $0\le t-x_n/L'_n<1/L'_n\to0$. `SpectrumLimit` supplies
a sequence of readings and a nonincreasing $r_{\epsilon,j}$.
The `first` field gives, for every valid $r=r_{\epsilon,j}$,

$$
 0<e^{-(\pi+\eta)}\le r(0)\le e^{-(\pi-\eta)},\qquad
 \max(13/10,\pi-\eta)\le-\log r(0)\le\pi+\eta.
$$

This rules out an empty excited spectral limit. The normalized
positive eigenvalue ratios raised to the $L'_n$-th power converge
level by level, in nonincreasing order with multiplicity and zeros
included as padding. For $r(k)>0$ the associated finite energy
converges to $-\log r(k)$. For $r(k)=0$ use $+\infty$ as the
energy of a vanishing ratio. Lean’s real-valued `Real.log` at zero
does not represent that extended-real convention. Indeed for any $M>0$ a
converging sequence of ratios whose limit is zero eventually lies
below $e^{-M}$. See `JointPage.lean`, lines 76–80,
`PrintJoint.out.txt`, lines 152–173, and `LevelLimit.lean`,
lines 85–87 and 134–149.

**6. Flux-energy data.** By `InTheLimit.tension` and
`InTheLimit.flux`, with $e_N(j)$ denoting the rescaled flux
energy at $Y=jL_N$,

$$
 \tau_{\phi(n)}\to s,\qquad e_{\phi(n)}(j)\to e(j)\quad(j\ge6),
 \qquad
 0<e^{-D\beta(0)}\le s\le\eta .
$$

Limits of both top ratios are evaluated on actual readings, which
exist by the `spectrum` field. The finite bound in item 3 passes
by continuity:

$$
 |e(j)-s\,j|
 =\lim_n\left|e_{\phi(n)}(j)-\tau_{\phi(n)}j\right|
 \le\frac{11}{8j}e^{-j},
 \qquad
 \left|\frac{e(j)}j-s\right|\le\frac{11}{8j^2}e^{-j}\to0 .
$$

The proof first takes a common subsequence for tension and all
flux energies, then a further subsequence for spectra.
Explicitly, $\phi=\psi\circ\chi$ in `JointLimit.lean`,
lines 66–98. The limit is singular in no clause needed to infer
the positive tension or the first excitation.

## Requested wording corrections

1. In the opening of `YM-R110ye-one-sequence.md`, line 7, and
   the `JointPage.lean` header, lines 6–8, say that the joint theorem
   gives all finite-spacing conclusions on one sequence and passes
   the spectra, string tension and flux energies to a subsequence.
   The fields $\mu_N$, their correlations, and the Wilson loops
   occur only in the finite-spacing structure.
2. Use $\log d_N$ for the tolerance in the `JointPage.lean`
   header, line 16, where the note already records the exact
   definition. Denote the finite-spacing lattice circle by
   $Y\in\mathbb N$, with length $Y/L_N$ in units of $\ell$.
   Only the limits through circles $jL_N$, $j\in\mathbb N$,
   $j\ge6$, are in the theorem.
3. Qualify the level-by-level explanation in the note, line 29,
   with $r(k)>0$ for finite energies. Zero entries contribute
   zero for all $t>3$ and correspond to absent or divergent levels.
4. State the geometry once with $\ell$ defined as the chosen
   unit and the two compact directions retained. A positive
   lower bound $1.3/\ell$ on this family does not give a positive
   lower bound as $\ell\to\infty$. The $\pi/\ell$ scale comes
   from the compact twist. Neither the all-directions limit nor an
   infinite-volume physical seed is a consequence of items 0–6.

The source pins of this review are `JointPage.lean`,
`PrintJoint.out.txt`, `JointMain.lean`, `JointLimit.lean`,
`LevelLimit.lean`, `JointImplies.lean` and `JointOperator.lean`
under `ledger/evidence/YM-R110ye/lean/`, as well as the numbered
statement in `notes/YM-R110ye-one-sequence.md`, all at `76a75868f`.
The registered result lists 240 compiled files and 260 successful
kernel-checker replays, with a false control refused.
The review's verdict concerns the formal statement and its wording.

## Proposed wording for the archived Lean header

The exact `JointPage.lean` file is pinned by `audit/files.txt` at
source commit `9824fd0a` with SHA-256
`026247add6104047b04b237393388b8603b51031783f42e681f73df989413932`.
The December 27 revision applies these clarifications to the Markdown
statement. The archived hash remains valid. If a new evidence edition
is prepared, use the following replacements for header lines 6–8 and 16.

> This page combines the finite-spacing results on one sequence of
> lattices. The spectra, string tensions and flux energies converge
> along a common subsequence as the spacing goes to zero.

> At every cutoff the coupling differs from $\beta(0)+\frac{11}{3\pi^2}\log d_N$
> by at most $10^{-6}\log d_N$, where $d_N$ is the refinement factor.
