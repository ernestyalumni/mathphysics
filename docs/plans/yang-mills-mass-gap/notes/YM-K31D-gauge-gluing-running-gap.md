# YM-K31D: gauge gluing and running-gap scaling

## Status and scope

**Rigorous abstract countermodels and a conditional semigroup theorem; no native Wilson or
continuum result.**

This packet gives an exact two-path `Z_2` example in which two zero-cost local modulo-gauge
comparisons cannot be glued, and separates fixed-lattice-unit gaps from running physical gaps.
It does not prove spatial gluing for SU(2), volume-uniform `R_T<1`, or a continuum semigroup.
The source inspected was `YM-GLUE5-static-domination.md`; its paper propositions retain their own
unreviewed status. No numerical measurement was performed.

## 1. Local modulo-gauge comparisons need not glue

Consider gauge group `Z_2={+1,-1}` with `(g.U)_{xy}=g_x U_{xy} g_y`. Let the union of two blocks
be the four-edge cycle

\[
 x-u-y-v-x.
\]

Block `A` is the upper path `xu,uy`; block `B` is the lower path `xv,vy`. Their overlap consists
of the disconnected vertices `x,y`.

Let `U=+1` on every edge. Let `V=+1` on `xu,uy,xv` and `V_{vy}=-1`.

* On `A`, `V=U`, so the identity gauge gives `d_A(U,V)=0`.
* On `B`, choose `g_B(x)=g_B(v)=1` and `g_B(y)=-1`. Then `g_B.U=V`, so `d_B(U,V)=0`.
* No global gauge satisfies `g.U=V` on the cycle: global gauge transformations preserve the
  product of the four edge signs, which is `+1` for `U` and `-1` for `V`. One mismatch remains,
  so `d_{A union B}(U,V)=1`.

Therefore

\[
 \boxed{0=d_A(U,V)+d_B(U,V)<d_{A\cup B}(U,V)=1.}
\]

Independent exact terminal comparisons can fail to produce even one global comparison.

### Compatibility criterion

Suppose `g_A.U=V` on `A` and `g_B.U=V` on `B`. A global gauge realizing both comparisons exists
**if and only if** there are local stabilizers

\[
 s_A\in\operatorname{Stab}(V|_A),\qquad s_B\in\operatorname{Stab}(V|_B)
\]

such that

\[
 (s_Ag_A)_x=(s_Bg_B)_x\qquad(x\in A\cap B).
\]

Indeed, the stabilized local gauges still realize the terminal configurations and can be pasted;
the converse follows by restricting a global gauge. Approximate comparisons require a coherent
gauge-selection lemma with an explicit global mismatch bound. Local costs alone do not supply it.

This supports the GLUE5 diagnosis of a gauge-support obstruction. Repairs using a global
Kantorovich distance or a restricted full-star gauge class must prove their own quantifiers;
they cannot be inferred from the countermodel.

## 2. Normalize lattice and physical gaps correctly

Let `T_{a,L}` be a self-adjoint lattice transfer contraction with vacuum projection `P_0`.
Define

\[
 r_{a,L}=\|T_{a,L}(I-P_0)\|,\qquad
 \gamma_{a,L}=-\log r_{a,L},\qquad M_{a,L}=a^{-1}\gamma_{a,L}.
\]

If the additive eigenvalue gap satisfies `1-r>=c>0`, then `gamma>=-log(1-c)>=c`. If the
exponential per-step gap is directly at least `c>0`, the same divergence conclusion follows:

\[
 M_{a_n,L}\ge \frac{c}{a_n}\longrightarrow+\infty\qquad(a_n\downarrow0).
\]

Likewise, a uniform contraction `||T^S(I-P_0)||<=rho<1` for one fixed `S` implies

\[
 r\le\rho^{1/S},\qquad M\ge\frac{-\log\rho}{aS}.
\]

Thus a uniform per-lattice-step or fixed-stride gap cannot tend to zero physically as `a` tends
to zero. It also does not prove a finite continuum mass gap; under a nontrivial continuum
approximation it forces the physical lower bound to diverge. A nontrivial finite-energy
continuum limit requires running lattice gaps of order `a`, not a fixed positive lattice gap.

Assigning arbitrary physical spacings to one fixed-beta theory illustrates the missing scale:
if `gamma=gamma_*` and `a_n=gamma_*/M_n`, then `a_n^{-1}gamma_*=M_n` by definition. This is only
a reindexing, not a continuum family; a running coupling and beta function must relate physical
spacing to the lattice theory.

## 3. Uniform block contraction with vanishing physical gap

A vanishing physical gap is compatible with uniform block contraction when the physical block
duration diverges. For

\[
 T_n=\begin{pmatrix}1-p_n&p_n\\p_n&1-p_n\end{pmatrix},
 \qquad p_n=\frac{p}{n^2},\quad p>0,
\]

on the uniform stationary measure, with all logarithm and transfer-contraction statements for
sufficiently large `n` (in particular `n^2>2p`), the nonconstant eigenvalue is
`lambda_n=1-2p/n^2`. Choose

\[
 a_n=\frac1n,\qquad S_n=n^2.
\]

Then

\[
 M_n=-a_n^{-1}\log\lambda_n
 =-n\log(1-2p/n^2)\sim\frac{2p}{n}\longrightarrow0,
\]

whereas

\[
 \lambda_n^{S_n}=(1-2p/n^2)^{n^2}\longrightarrow e^{-2p}.
\]

For every `rho_*>e^{-2p}` with `rho_*<1`, eventually
`||T_n^{S_n}(I-P_0)||<=rho_*`. The obstruction is precisely

\[
 \tau_n:=a_nS_n=n\longrightarrow+\infty.
\]

Uniform contraction alone is insufficient; the physical block duration must be controlled.

## 4. Conditional running-gap transfer theorem

The following abstraction records the missing hypotheses. It is not an assertion that Yang--Mills
satisfies them.

**Assumptions.** Let `a_n downarrow 0` and let `beta_n=beta(a_n)` be a specified running-coupling
schedule. For every `n` and volume `L` in an exhaustion, let `T_{n,L}` be a self-adjoint transfer
contraction with vacuum projection `P_{0,n,L}`. Assume all constants below are independent of
`L`, and assume one of two conditions:

1. **Direct running gap:** for some `m_0>0`,

   \[
   \|T_{n,L}(I-P_{0,n,L})\|\le e^{-a_nm_0}.
   \]

   Put `k_n(t)=floor(t/a_n)`.
2. **Controlled physical block contraction:** there are integers `S_n>=1` and constants
   `0<rho_*<1` and `tau_*>0` such that

   \[
   \|T_{n,L}^{S_n}(I-P_{0,n,L})\|\le\rho_*,
   \qquad \tau_n:=a_nS_n\le\tau_*,
   \qquad \tau_n\to0.
   \]

   Put `m_0=(-log rho_*)/tau_*` and `k_n(t)=floor(t/tau_n)S_n`.

First pass to infinite-volume operators using the same volume-uniform bounds. Suppose further
that a desired continuum Hilbert space carries a self-adjoint strongly continuous semigroup
`P(t)=e^{-tH}` with vacuum projection `P_vac`, so that `P(t)P_vac=P_vac`. Let
`E_n:H_n->H` be partial isometries with `E_n E_n^* -> I` strongly. Put
`Ptilde_{0,n}=E_nP_{0,n}E_n^*` and assume `Ptilde_{0,n}->P_vac` strongly. For every fixed
`t>=0`, assume `A_n(t):=E_nT_n^{k_n(t)}E_n^*->P(t)` strongly.

**Conclusion.** Either the continuum nonvacuum sector is trivial, or

\[
 \boxed{\sigma(H|_{\rm vac^\perp})\subseteq[m_0,\infty).}
\]

**Proof.** In the block case, the spectral-radius formula gives

\[
 -a_n^{-1}\log\|T_n(I-P_{0,n})\|
 \ge\frac{-\log\rho_*}{a_nS_n}\ge m_0.
\]

The direct case already has this bound. Taking lattice powers at physical time `t` yields

\[
 \|T_n^{k_n(t)}(I-P_{0,n})\|\le C e^{-m_0t},
\]

with `C=exp(m_0 sup_n a_n)` in the direct case and `C=rho_*^{-1}` in the block case; these
constants absorb the integer-floor loss. Since `T_n^kP_{0,n}=P_{0,n}`,

\[
 A_n(t)-\widetilde P_{0,n}
 =E_nT_n^{k_n(t)}(I-P_{0,n})E_n^*.
\]

The left side converges strongly to `P(t)-P_vac=P(t)(I-P_vac)`, while the right side has norm at
most `C e^{-m_0t}`. For every continuum vector `x`, taking limits of the vector norms therefore
gives `||P(t)(I-P_vac)x||<=C e^{-m_0t}||x||`. If `mu=inf sigma(H|vac^\perp)`, self-adjointness
gives `e^{-t mu}=||P(t)(I-P_vac)||<=C e^{-m_0t}`. Taking logarithms and `t->infinity` proves
`mu>=m_0`. QED.

If the input is only modulo-gauge Wasserstein contraction, an additional volume-uniform
conversion to one of the displayed transfer-operator bounds is indispensable. Without that
conversion or the continuum approximation hypotheses, only lattice metric mixing follows.

## 5. Truth-label audit of the finite six-face comparison

The separate `q=.137` calculation was not rederived in this lane. Even assuming its local
arithmetic and artifacts are correct, its maximal justified scope is a finite-volume,
fixed-schedule, local six-face terminal comparison. It is not:

* global spatial gluing—the `Z_2` example exhibits the missing compatibility;
* volume-uniform—one graph gives no supremum control over an exhaustion;
* a fixed physical temporal stride as coupling and spacing vary;
* an `L^2` transfer gap without an additional uniform equivalence;
* a continuum mass-gap statement without running and semigroup-approximation hypotheses.

Small-period corner certificates must not be recycled as the missing global hypotheses.

## Resume here

1. For spatial gluing, prove a coherent overlap-gauge lemma or work directly with a global
   distance/full-star gauge class; do not paste independent terminal gauges.
2. Prove a volume-uniform Wasserstein-to-`L^2` transfer lemma with explicit schedule constants.
3. Specify `beta(a)` and prove either `M_lat(a,L)>=a m_0` or the controlled-block constants
   `rho_*,S_a,tau_*` uniformly in volume.
4. Establish infinite-volume and continuum strong/resolvent approximation with vacuum control.
5. Until these inputs exist, report the six-face result only under its finite-scope label.
