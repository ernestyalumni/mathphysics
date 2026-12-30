# YM-SEED71qvzxpw. Local agreement and a large thermal multiplicity in finite gauge groups

## Question and result

Do the all-measurement conclusions of PU and PV, together with positivity and a local Wilson transfer, imply a small excited count? The PI suggested testing this inference on a finite abelian gauge theory with several flat sectors. Here are two noncommutative examples. The first has trivial center. The second is a subgroup of SU(2) using exactly the fundamental Wilson face price. The excess survives projection onto the sector invariant under all three spatial center flips.

Use a spatial cubic torus of side \(2m\) and an m-step return, with m even,
\[
      t\to\infty,\qquad
      0<c_0 t\le\log m\le (1/4-\delta)t
\]
for fixed positive \(c_0,\delta\) in a nonempty range. Use the finite gauge group G, a faithful two-dimensional representation R and face weight
\[
            w_t(g)=\exp[-t(1-\operatorname{Re}\operatorname{Tr}R(g)/2)] .
\]
Write \(S_m=\operatorname{Tr}(T/\|T\|)^m-1\) on the specified physical space, with unit top in the count. For the representations and projections below the limits are

| Gauge group | Representation | Space after site gauge invariance | Leading multiplicity r | Limit of \(S_m\) |
|---|---|---|---:|---:|
| \(S_3\) | Standard real plane | All | 21 | 20 |
| \(Q_8\) | Unit quaternions in SU(2) | All | 92 | 91 |
| \(Q_8\) | Same | Invariant under all center flips | 22 | 21 |

In every row the top r eigenvectors span a space whose arbitrary unit superpositions agree locally with the thermal state to \(O(e^{-c t})\) in trace norm. This holds for arbitrary link subsystems contained in a spatial cube of side at most m. The ordered probabilities of those r eigenvectors tend to \(1/r\). In particular the measured local agreement is compatible with a large multiplicity even when the class of measurements includes all operators of a cube comparable to the period.

**Conjectured** paper argument pending review. The finite proof is included below. For the comparison question see PU at b86f7c3f7, §§18–20, and PV at 7c268a157. The triangular elimination in §2 uses the spatial construction in SEED71qvzg §1. These models use a fixed finite link group. Neither one supplies a continuum field theory or a counterexample to the SU(2) mass gap.

## 1. Transfer and the flat subspace

Use product probability counting measure. Let \(E,F\) denote the sets of spatial edges and squares. On the gauge-invariant subspace the Wilson transfer, up to a scalar common to the entire spectrum, is
\[
   T=M D M,\qquad
   M(x)=\prod_{f\in F} w_t(U_f(x))^{1/2},
   \qquad D=\bigotimes_{e\in E}D_e ,
\]
where \(D_e\) is convolution with the mass function proportional to \(w_t\). In the full link Hilbert space include site gauge averaging. Indeed summing over temporal links is the site average in the crossing kernel. The class convolution commutes with it, as does M. Both representations have real character. Each coefficient of \(e^{t\operatorname{Tr}R/2}\) in its power series is a nonnegative multiple of the character of a tensor power. Characters are positive-definite by unitary matrix coefficients, so \(D_e\) is positive semidefinite. Its norm is one. Every one-step entry before or after gauge projection is strictly positive. In the center-invariant row include the additional commuting average of the spatial center flips. The positive top vector is invariant under those flips by uniqueness.

For \(S_3\) the nonidentity characters are zero on transpositions and \(-1\) on three-cycles. For \(Q_8=\{\pm1,\pm i,\pm j,\pm k\}\) the nonidentity prices are one or two. Hence every nonidentity group element has weight at most \(e^{-t}\), and
\[
       \|D_e-I\|\le 2(|G|-1)e^{-t},\qquad
       \|D-I\|\le 2|E|(|G|-1)e^{-t}.
\]
The first inequality follows by separating the identity atom, and the second by telescoping contractions.

Let P be multiplication by the indicator of flat spatial configurations, restricted to the chosen subspace. It commutes with all the specified averages. We obtain
\[
       0\preceq T\preceq M^2,\qquad
       \|T-P\|\le \epsilon= (1+2|E|(|G|-1))e^{-t}.                \tag{1}
\]
Indeed \(\|M^2-P\|\le e^{-t}\) and \(\|M\|\le1\). In particular \(m\epsilon\le C e^{-4\delta t}\). The norm bound alone would not control the sum over the much larger space of nonflat configurations.

## 2. Paying for every nonflat state

Write g for the order of G in this section. After fixing the tree of ordered coordinate paths from zero in the nonwrapping cube, each gauge orbit has a representative with tree edges identity. Raw configurations in this gauge can still overcount the orbits, which is harmless. Three wrap links and a list of **distinct** spatial square values determine that representative, as follows.

For a nonwrapping nontree edge in direction i, step back in the last later coordinate with positive base coordinate. On the resulting square both later-direction edges are tree edges and the parallel edge has smaller base sum. This recovers all ordinary chords by increasing base sum. For each wrapping direction choose a tree on the transverse coordinates and the wrap at its root. Use a square along each transverse tree step to recover the next wrap from the known previous wrap and two ordinary edges. All pivots are distinct by their directions and by the predecessor rule. A square is evaluated in the fixed tree frame with fixed base and orientation. The unknown edge occurs once, so its value is determined even for noncommuting products.

If a prescribed set of j faces is the exact set of nonidentity squares, all pivot values outside it are fixed to one. Hence there are at most \(g^{3+j}\) possible orbits with that set. On gauge-invariant functions each orbit gives one orthonormal indicator, and further symmetry restriction can only lower nonflat multiplicities. If r is the rank of P on the chosen space, eigenvalue order in (1) therefore yields
\[
     \operatorname{Tr}T^m\le\operatorname{Tr}(M^2)^m
       \le r+g^3\big[(1+g e^{-tm})^{|F|}-1\big].                  \tag{2}
\]
Here the trace on the right is on the chosen physical space. No operator monotonicity of the m-th power is used. The error in (2) is exponentially small even compared with \(e^{-t}\), since \(|F|=O(m^3)\).

By (1), the largest r eigenvalues of T are in \([1-\epsilon,1]\) and the others are at most \(\epsilon\). Thus \(\operatorname{Tr}T^m=r+O(e^{-ct})\), \(\|T\|^m=1+O(e^{-ct})\) and the sum of the remaining m-th powers is \(O(e^{-ct})\). This proves the claimed count once r is known.

## 3. Counting the flat classes

For a flat configuration the construction in §2 first sets every nonwrapping link to identity and then makes the wrap constant in each direction. A square crossing two wraps forces the two corresponding constants to commute. Conversely any commuting triple gives such a configuration. The remaining gauge action is simultaneous conjugation because the fixed tree is connected. Moving the wrap planes merely changes representatives. This also shows that three fundamental loops of the three directions based outside a small cube, with a common base there, read the class up to simultaneous conjugation.

For \(S_3\), a commuting triple containing a transposition lies in its order-two subgroup, which has trivial action by its own conjugations. Conjugation identifies the three choices of subgroup. This gives \(2^3-1=7\) nontrivial classes of that type. The order-three subgroup gives \((3^3-1)/2=13\), since inversion fixes only the trivial triple. Include the trivial triple to get 21. The center is trivial.

For \(Q_8\), eight central triples are fixed. Any noncentral triple lies in a unique one of the three cyclic order-four subgroups. Conjugation preserves that subgroup and acts by inversion or identity, with no inversion-fixed triple in its noncentral part. The total is \(8+3(4^3-2^3)/2=92\).

Multiplying the edges crossing one spatial cut by the central element \(-1\) preserves all plaquette products and commutes with the transfer. For flat triples this multiplies the corresponding entry by \(-1\). The three independent flips identify all central triples. In a noncentral triple they preserve the choice of the cyclic order-four subgroup and the nonempty subset of entries outside the center. Conversely they act transitively on the choices of signs of the entries with these fixed data. Thus there are \(1+3(2^3-1)=22\) orbits. The invariant vectors have one dimension per orbit of classes, giving the last rank in the table.

## 4. Equality of the flat reductions

Write \(|[x]\rangle\) for the normalized sum over the site-gauge orbit of the flat representative x, using an orthonormal raw configuration basis. Enlarge the local region to all edges with an endpoint strictly inside a rectangular cube, keeping its tangential shell in the exterior. We can do this for any patch in the question by leaving one more layer and taking m sufficiently large. Let A be this enlarged edge set, I the interior vertices and B the remaining vertices. The exterior graph on B is connected and has three coordinate loops winding around the torus at a common base. For example choose all three base coordinates strictly outside the cube intervals, and vary each separately. Every exterior vertex can connect to the shell or to this base while staying outside the interior.

Two distinct flat classes have disjoint sets of configurations on the exterior edges by the winding readings in §3. Thus the partial trace of an off-diagonal orbit matrix unit is zero. We verify explicitly that the diagonal reductions agree despite possible differences of stabilizer size.

Choose each representative with all links in the enlarged cube, including the shell, equal to one, placing wrap planes away from the cube. Let \(\mathcal G\) be the full site gauge group and \(H_x\) its stabilizer at x. An exterior gauge that fixes all exterior links is determined on B by its value at the base. This value must commute with the three wrap values, since it commutes with the winding readings. Conversely such a value extends as a constant gauge fixing x in the chosen representative. Connectivity gives uniqueness of the restriction. Thus the relative gauges fixing the exterior are exactly the products of a gauge h supported on I and an element of \(H_x\), uniquely so since an element of \(H_x\) that is one at the base is trivial. This is the cancellation of the class-dependent factor.

In fact the normalized orbit vector is
\[
        (|\mathcal G|\,|H_x|)^{-1/2}
                    \sum_{u\in\mathcal G}|u x\rangle .
\]
In its reduced density matrix only pairs of gauges with the same exterior survive. Set the second gauge equal to the first times a relative gauge as above. The stabilizer factor cancels exactly, giving
\[
       \operatorname{Tr}_{A^c}|[x]\rangle\langle[x]|
          =\frac1{|\mathcal G|}\sum_{u\in\mathcal G}
              \sum_{h\in G^{I}}
                    |(u x)_A\rangle\langle(u h x)_A| .             \tag{3}
\]
All x values on the right are identity links, so (3) is common to every class. The trace is one since only the identity h fixes the interior links with shell frames fixed. The off-diagonal statement now shows that **every** density matrix supported on the full flat space has the same local reduction, including arbitrary coherent superpositions in the center-invariant space. Tracing out additional edges preserves this equality.

## 5. Stability for the actual homogeneous powers

Let \(P_t\) project onto the top r eigenvectors in the chosen row. For a unit vector \(\psi\) there, write \(\psi=T v\) with \(\|v\|\le(1-\epsilon)^{-1}\) by (1). Then
\[
                \|(I-P)\psi\|\le\epsilon/(1-\epsilon).
\]
The trace-norm distance of its pure density matrix to the normalized projection on the flat space is at most \(2\epsilon/(1-\epsilon)\), using the two-vector formula. This bound survives the partial trace. By (2) the probability of the rest of the spectrum in \(T^m/\operatorname{Tr}T^m\) is \(O(e^{-ct})\). Hence every such superposition and the actual thermal law agree on A in trace norm up to \(O(e^{-ct})\), by (3), convexity and the triangle inequality. This includes all positive-probability cutoffs d fixed as \(t\to\infty\) when the cutoff subspace is nonempty.

The examples separate the logical inputs. They have positive local Wilson weights and exponentially accurate local agreement, including a nontrivial example in the center-invariant sector. An inference specific to connected SU(2) would have to use further information, for example quantitative control of the cost of changing global holonomies. Nothing here estimates that cost for SU(2).
