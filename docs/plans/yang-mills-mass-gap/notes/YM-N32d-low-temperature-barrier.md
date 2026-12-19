# YM-N32d — Sharp finite-graph low-temperature power via the six uniform face fields

## Result

For the exact open Z2 four-dimensional unit cube and outgoing-link vertex updates of N32, the spectral gap of sum_v(I-P_v) is of order r=exp(-2 beta) as r goes to zero. This follows from the independently matched finite graph component count of N32cr, an explicit defect-five path out of each of its six defect-four minima, and elementary finite-state path and cut bounds. The dimension-two and dimension-three analogues have gap bounded below uniformly in r. This concerns the finite auxiliary block generator.

## 1. General bottleneck comparison

Use the positive probability pi(x)=r^d(x)/Z on a finite set of N states, with a unique defect-zero state o. The heat-bath updates are partitions of the state set into cosets C, each of size at most m, and their union makes the graph connected. There are B nonempty update partitions. Let G have an edge whenever two states belong to the same update coset. The conductance of this edge contributed by that update is

    c(x,y) = r^(d(x)+d(y)) / [Z sum_{z in C} r^d(z)].

Choose a minimum-defect state z_C of each coset and retain star edges (x,z_C) for x in C. On each star edge with height h=max(d(x),d(z_C))=d(x), the conductance is at least r^h/(m Z). A direct same-coset edge can be replaced by two star edges of heights no larger than max of its endpoint defects.

Define H_x as the minimum, over graph paths from x to o, of the maximum defect encountered. Put Gamma=max_x(H_x-d(x)). The star and full graphs have identical H_x by the replacement above. For any r in (0,1], choose a simple star path for x with height at most H_x and length less than N. Along each of its edges pi(x)/c >=0 and pi(x)/c <= m r^(-Gamma). The variance is bounded by sum_x pi(x)(f(x)-f(o))^2. Apply Cauchy--Schwarz along each path and sum through the edge Dirichlet form. There are at most N starting states, giving

    gap(r) >= r^Gamma / (m N^2).                                (1)

For an x attaining Gamma, take the component S containing x in the subgraph of states with defects strictly below H_x, when Gamma>0. It excludes o. Any original transition crossing this cut has maximum endpoint defect at least H_x, because if both were below H_x its endpoints would be connected by that edge. Its conductance is at most r^H_x/Z (the exponent d(a)+d(b)-min_C d is at least max(d(a),d(b))). At most B N m directed transitions are possible. Since pi(S)>=r^d(x)/Z, pi(S^c)>=1/Z and Z<=N, the indicator gives

    gap(r) <= B N^2 m r^Gamma.                                  (2)

If Gamma=0 use the trivial gap<=B. Thus the exact logarithmic low-temperature exponent is Gamma. This finite path comparison is self-contained and has the usual canonical-path and bottleneck-cut form.

For a weak inequality one may omit states with d(x)>=D from the path calculation at total probability <=N r^D. If Gamma_D is the maximum H_x-d(x) over states with d(x)<D, then

    Var(f) <= m N^2 r^(-Gamma_D) E(f) + N r^D osc(f)^2.          (3)

This shows exactly which energies must be removed to mask a bottleneck in this finite model. For local block oscillations, the global osc(f)^2 is at most B times their sum by successively changing every original outgoing-link block and using Cauchy--Schwarz.

## 2. The six minima and their paths

Use bit coordinates v=(v_1,...,v_4). For each unordered axis pair i,j, choose the configuration in which every positive i-link with base v_j=1 is negative and every other link is positive. Its negative plaquettes are exactly the four parallel ij faces. These six configurations have distinct plaquette syndromes, and hence distinct gauge orbits. Write d=4 for their energy.

At a vertex v, toggling s outgoing links toggles exactly 3s-2 binom(s,2)=s(4-s) plaquettes. Each outgoing link occurs in three plaquettes, and each pair of different outgoing directions shares exactly the one face based at v. No plaquette contains three outgoing links at that vertex. Among those toggled faces, at most one is an ij face: if both i and j outgoing links are toggled their common ij face cancels; if exactly one is toggled, there is exactly one incident ij face. Thus for s=1,2,3 the defect increase is at least s(4-s)-2>=1. The only case s=4 occurs at the all-zero vertex and is its entire star, a pure gauge move. The s=0 case is the identity. Each of the six fields is therefore a singleton closed minimum in the N32c graph by an exact geometric argument.

An explicit escape path uses the four negative i-links with v_j=1, indexed by the spectator-coordinate square. If S is the subset of these links that are currently negative, then the defect is |S| plus the edge boundary size of S in the spectator square. The ij negative faces contribute |S|; the two spectator orientations contribute precisely the pairs of neighboring i-links with opposite values. From the full four-element S, remove one link, then a neighboring link so the remaining two are adjacent, then either of the remaining links and finally the last. Each change is an allowed single-link toggle in an outgoing block. The successive defect values are

    4, 5, 4, 3, 0.

Thus every one of the six closed minima has H_x=5 and H_x-d(x)=1, because the first nontrivial move must increase d.

## 3. Global exponent using the independent graph result

N32cr lists exactly seven closed equality components in dimension four, the vacuum and six singleton minima already identified above. From any other equality component there is a downhill-marked state. Traverse its equal-defect minimum edges to that state and make a strictly decreasing block move. Repeat; the integer defect strictly decreases between such traversals, so the process reaches a closed component at no larger defect. From the vacuum stop. Otherwise use the explicit path above. All paths from a state of defect d have maximal defect <=d+1, because a non-vacuum terminal minimum has defect 4. One of those minima necessitates the extra unit. Hence Gamma=1.

With N=131072, B=15 and m=16, equations (1)--(2) give explicit, deliberately conservative bounds proportional to r. In the 2D and 3D controls N32cr reports only the vacuum closed component; the same descent argument reaches it without increasing defect. Hence Gamma=0 and the finite gap has a positive lower bound independent of r. In 4D all states with defect less than four descend without encountering a non-vacuum minimum, so Gamma_D=0 for D=4. Equation (3) gives a fixed weak constant with defect of order r^4. The six singleton indicators in N32cr show that an o(r^4) defect cannot suffice with a fixed constant. This sharp defect power is for this fixed finite geometry only.

## 4. Relevance to tensor variance testing

The positive finite-volume Gibbs weight and the exact non-Haar conditional projection have a slow rare-state mode in four dimensions even when the Haar spectrum is elementary. A finite trial built from face sums can miss the bottleneck, especially when the modes have very small Gibbs weight. The exact component verification demonstrates why an upper Ritz estimate cannot certify the physical weak variance estimate. For SU(2), physical-size blocks and continuum scaling, both the geometry and the low-energy landscape change. No conclusion about that gap follows from this discrete example.

## Literature boundary

The finite-state barrier principle is classical metastability theory. Bet, Jacquier and Nardi, *Effect of energy degeneracy on the transition time for a series of metastable states: application to Probabilistic Cellular Automata*, arXiv:2007.08342, Section 2.2, Theorem 2.3, gives a spectral gap estimate in terms of the maximal stability level for general reversible rare-transition dynamics. Its definitions and scale differ from the explicit finite heat-bath network here; the direct proof above supplies the needed normalization and constants. The specific unit four-cube trap classification and weak-defect scale are the program's finite calculation. Priority of this particular application has not been established.
