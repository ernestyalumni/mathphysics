# YM-G03d. The size of original-frame electric curvature at weak bare coupling

## Result

Let $L\ge3$ and $\beta\ge1$ on the isotropic periodic SU(2) Wilson lattice of side $L$. In the companion note's notation put $E=3L^3$, $M=2L^3+1$, $\alpha=1-3/M$, and
$$
 c_0=\frac{8}{3\pi^3},\quad C_1=\frac{\pi^{5/2}}{16},\quad
 B=20-10\log c_0+10\log C_1+15\log4,\quad
 \lambda=\frac{\beta}{B+3\log\beta/L^3}.
$$
With $b$ as specified in section 4 and $\beta_*=10^4$, one has $-h_0\ge b\lambda^\alpha$ for $\beta\ge\beta_*$ at every $L\ge3$. In particular the magnitude diverges uniformly with at least the power $52/55$ of $\beta/(B+3\log\beta/27)$. On every family with $L^3\ge\log\beta$ it satisfies
$$
 \frac{b e^{-3/2}}{B+3}\,\beta\le -h_0\le\beta
 \qquad(\beta\ge\beta_*).
$$
The negative curvature magnitude of the single ordinary link coboundary is at least $3(-h_0)$ by YM-G03c. These statements describe the microscopic face and link sources in their original independent color frames.

**Conjectured** under the program's ledger convention pending independent review. The positive compact transfer, heat interpolation and curvature identification come from the companion note. The proof below improves both the spatial trial and the gauge-projected heat bound.

## 1. Independent spatial plaquette traces

Under product Haar on a three-dimensional periodic spatial cube there is a fixed family $S$ of $k=2L^3-2=M-3$ elementary plaquettes whose scalar traces have product single-Haar law. The following coordinate argument also identifies the remaining three group variables on a gauge-fixed slice.

Regard the cube as $L$ copies of a transverse two-torus. Along each axial line gauge-fix its $L-1$ nonwrapping axial edges to identity, using the identity gauge transformation on each base vertex in this first step. The base-layer links remain Haar and their gauge rotations are available in the two-dimensional recursion. This leaves independent Haar on the transverse edges and on each wrapping axial edge $H_v$. To see this, condition on the nonwrapping axial edges and make the induced left and right translations on the remaining originally independent Haar links. The selected traces are invariant under this gauge change.

For each transverse edge $e=(v,y)$ denote its value on layer $i$ by $V_{i,e}$. Conditional on the base layer and $H$, the nonwrapping axial plaquettes have words $V_{i+1,e}V_{i,e}^{-1}$. Successively trading each $V_{i+1,e}$ for this word yields $2(L-1)L^2$ independent Haar words, independent also of the base and $H$. A wrapping axial plaquette has word
$$
 H_v V_{0,e}H_y^{-1}V_{L-1,e}^{-1}.
$$
Choose $e$ along a spanning tree of the transverse torus. Conditional on all base edges, nonwrapping words and the root $H$, these $L^2-1$ wrapping words are independent Haar. Traversing the tree from its root replaces each new vertex variable $H_y$ by its tree word through inversion and translation. Either orientation is allowed.

Finally choose $L^2-1$ plaquettes on the two-dimensional base. Apply the same argument there along another axis. There are $L(L-1)$ nonwrapping squares, $L-1$ wrapping squares over a spanning tree of the final transverse cycle, and no squares on that cycle. These base traces are independent Haar traces. The previous two groups of words had constant conditional Haar law for every base configuration. The total count is $2(L-1)L^2+2(L^2-1)=2L^3-2$. Only the trace law is asserted in the original vertex frames. A full tree gauge would leave $M$ variables, of which three are the residual winding variables in the recursive coordinates.

## 2. Spatial concentration

The eigenangle has probability density $2\sin^2\theta/\pi$. For $\beta\ge1$ the Haar probability of $\theta\le\beta^{-1/2}$ is at least $c_0\beta^{-3/2}$ by $\sin\theta\ge2\theta/\pi$ on $[0,\pi/2]$. Also
$$
 J_u=\int e^{-2u(1-\tau(U))}\,dU\le C_1u^{-3/2}\qquad(u>0).
$$
Indeed $1-\cos\theta\ge2\theta^2/\pi^2$ and $\sin^2\theta\le\theta^2$ reduce the last inequality to a Gaussian integral.

Let $G(\beta)$ be the three-dimensional spatial integral, $m_3=(\log G)'/E$, and $r=(\log z_1)'=I_2/I_1$. Gauge-fix a spanning tree to identity and restrict all $M$ remaining links to the angular ball. The angular distance of each plaquette from identity is at most $4\beta^{-1/2}$. For the upper bound at $\beta/2$, retain only the selected $k$ defects $1-\tau(U_p)$ and integrate using section 1. This gives
$$
 \log G(\beta)\ge\beta E-8E+M(\log c_0-\tfrac32\log\beta),\qquad
 \log G(\beta/2)\le\beta E/2+k[\log C_1-\tfrac32\log(\beta/4)] .
$$
The secant over $[\beta/2,\beta]$ is a lower bound on the derivative at $\beta$. Using $M/E,k/E\le1$, $M-k=3$ and $C_1>1$ gives
$$
 \beta(1-m_3)\le16-2\log c_0+2\log C_1+3\log4+3\log\beta/L^3 .
$$
For $z_1$ use the same pair of bounds with one link, one retained observable and angular cost $1/2$ in place of $8$. This gives $\beta(1-r)\le1-2\log c_0+2\log C_1+3\log4$. Consequently $\lambda(1-r^4m_3)\le1$, since $1-r^4m_3\le4(1-r)+(1-m_3)$.

## 3. Localized variational state

Let $\Phi=\exp[-\lambda\sum_{p\in S}(1-\tau(U_p))]$. Take the physical trial vector $\psi=K^{1/2}\Phi$. The positive contraction $K$ and the product Haar trace law imply $\|\psi\|^2\le\|\Phi\|^2=J_\lambda^k$. For any one elementary square, the full positive link transition $K$ multiplies its fundamental trace by $r^4$, since the four distinct link coefficients are fundamental. Jensen under this transition yields, even when different plaquettes share edges,
$$
 K\Phi(U)\ge\exp[-\lambda\sum_{p\in S}(1-r^4\tau(U_p))].
$$
Since $K^{1/2}\psi=K\Phi$, a second Jensen inequality under $W^2/G$ yields
$$
 \log\frac{\langle\psi,A\psi\rangle}{G\|\psi\|^2}
 \ge k[-2\lambda(1-r^4m_3)-\log J_\lambda]
 \ge k[\tfrac32\log\lambda-\log C_1-2].
$$
The probability kernel here is $K$ itself. Write $g_*=\alpha[(3/2)\log\lambda-\log C_1-2]$, where $\alpha=k/M$. The largest physical eigenvalue bound now gives $F(0)\ge L\log G+MLg_*$.

## 4. Projecting the heat kernel in every slab

In the companion note's physical heat trace $F(-t)$ insert the gauge projector in each of its $L$ slabs. This is exact because the unsourced transfer commutes with $P=P^2$. For fixed spatial links on its adjacent slices, one projected temporal kernel is an integral over vertex variables $a_v$, with one normalized positive convolution factor $k_{\beta,t}(a_v V_e a_y^{-1} U_e^{-1})$ per edge $e=(v,y)$. Bound the $M$ factors off a spanning tree by $H_t$. All remaining tree factors integrate to one by successive Haar integration at leaf vertices. This proves $F(-t)\le L\log G+ML\log H_t$.

For $0<t\le1$ one has
$$
 H_t=\sum_{d\ge1}d^2e^{-t(d^2-1)/3}
 \le e^{1/3}\int_0^\infty(x+1)^2e^{-tx^2/3}\,dx
 \le C_H t^{-3/2},
 \qquad C_H=e^{1/3}\left[\tfrac14\,3^{3/2}\sqrt\pi+3+\tfrac12\sqrt{3\pi}\right].
$$
The first inequality integrates over $[d-1,d]$ for each $d$. Whenever $g_*\ge1+\log C_H$, take $t=(eC_H)^{2/3}e^{-2g_*/3}\le1$, so $\log H_t\le g_*-1$. Then $-h_0=F'(0-)/(EL)\ge M/(Et)$ by the heat secant. One may take
$$
 b=\tfrac23(eC_H)^{-2/3}\exp[-\tfrac23(\log C_1+2)] .
$$
Here $M/E\ge2/3$, $52/55\le\alpha<1$, and $\beta/(B+3\log\beta/27)\to\infty$. A volume-independent sufficient threshold is any $\beta_*\ge1$ above which
$$
 (52/55)[(3/2)\log(\beta/(B+3\log\beta/27))-\log C_1-2]\ge1+\log C_H.
$$
In particular $B<80$, $1<C_1<e$ and $C_H<10$. For $\beta\ge10^4$ the scalar fraction $\beta/(B+3\log\beta/27)$ increases and exceeds $100$. Then $(52/55)[(3/2)\log100-3]>1+\log10$. For $L^3\ge\log\beta$, $\lambda^\alpha\ge[\beta/(B+3)]e^{-3/2}$, using $(1-\alpha)\log\beta\le3/2$ and $B+3>1$. The upper bound $-h_0\le\beta$ follows from $h_0=-\beta m+(\beta^2/3)\mathbb E|\operatorname{Im}P_p|^2$ and $m\le1$.

## Independent finite controls

The program in the G03d evidence directory implements the entire axial coordinate map and its inverse in the noncommutative permutation group $S_3$. For $L=3,4,5$ it checks both directions on independent tuples, verifies every selected word against the original face conjugated by the actual axial gauge transformation, and counts the $2L^3-2$ face coordinates, $L^3-1$ gauge coordinates and three roots. A separate integer sum over all $6^4$ gauge assignments on a four-vertex graph checks the integrated-tree heat bound. Replay with Python 3 using `python3 axial_control.py` in the evidence directory and compare with `axial-checks.txt`. The inequalities in this note use Haar SU(2); the finite-group checks verify coordinate ordering and constants.

The displayed constants are $B\simeq66.22038$ and $b\simeq0.01889628$. The coefficient in the linear estimate for $L^3\ge\log\beta$ exceeds $6.09\times10^{-5}$.

## Scope

The lower and upper bounds concern the local source in the finite-volume Wilson functional. They do not identify the coefficient of $\beta$ along growing boxes. The subsequent full-orientation paper extends this estimate to every original-frame direction. The source-scope note gives the resulting lattice-spacing-weighted example. A renormalized source family and decay of physical correlations require further arguments.
