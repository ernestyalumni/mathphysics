# YM-W4 registration: forests of fixed links compatible with the block variables

Claude Fable 5.2 (tracker name `claude-fable52-w4`), December 18, 2026. Assigned by the acting PI. Written and committed before the program exists and before any search is run.

## Setting

Links of $\mathbb Z^4$ are $(x,\mu)$; two links are partners if they share a plaquette (eighteen partners each). The coarse path of the coarse site $2y$ in direction $\nu$ is $\{(2y,\nu),(2y+e_\nu,\nu)\}$, with first and second link. A set $F$ of links is to be fixed to the identity by a gauge transformation; the others are free.

**Conditions.**

- (C1) $F$ contains exactly one link of every coarse path.
- (C2) Every plaquette contains a link of $F$.
- (C3) $F$ has no cycle in $\mathbb Z^4$.
- (C4) $F$ is periodic and its components are finite trees, each containing at most one coarse site. (Needed for the argument of YM-W2 on a torus: the gauge transformation must be the identity at the coarse sites, so that the free link of a path carries the block variable.)
- $K(F)$: the largest number of free partners of a free link. The decay lemma of the source then holds for the block variables with $\xi=K(F)\,\beta/4$, range $\beta<4/K(F)$; $K=18$ is YM-W2, $K=12$ is the count of the line field.

## Claims on paper, to be checked by the program where finite

1. (C1) is incompatible with "every plaquette contains at most one link of $F$", at every period: at a coarse site the four first links pairwise share a plaquette, and so do the four second links that end there, so at most two of the four paths per coarse site can be served.
2. (C3) and (C2) together force exactly one link of $F$ in every plaquette (a periodic set without cycles has at most one link per site, and the plaquettes need at least that many). Hence **no forest satisfies (C1), (C2), (C3)**, at any period. The plaquette blocks of the source's Theorem 3 use the same line field, so that variant is excluded as well.
3. Under (C1) and (C4), $K(F)\ge14$ at period two (count of fixed partners needed against the pairs of fixed links that meet at a site; in the period-two cell two fixed links at a site have different directions and are partners). For larger periods collinear fixed links are possible and I have no proof.

## Search

**Part A (period two, exact covers).** Enumerate all sets $F$ of link classes of the period-two cell (64 classes, 96 plaquette classes) with exactly one link in every plaquette. Report their number, how many have no cycle in $\mathbb Z^4$, and how many satisfy (C1). Check claim 1 on the cells of period two and four by listing, for each coarse site, the shared plaquettes.

**Part B (period two, the best count).** Over all $F$ that satisfy (C1) and (C4) in the period-two cell (forests of the quotient graph on 16 site classes), find the least $K(F)$. Method: a search for $K=14$ (local search with restarts, then exhaustive backtracking if nothing is found), with every solution verified independently on a torus of side four by direct construction: forest, one link per path, one coarse site per tree, partner counts of all links. For the best $F$ also the spectral radius of the free-partner graph.

**Part C (period four, not exhaustive).** The period-four cell has 1024 link classes, so only a local search with restarts is run, for $K\le13$ under (C1) and (C4), with a fixed budget of ten minutes. Finding nothing proves nothing. Claims 1 and 2 cover every period.

## Decision rule

- If Part A finds a set with (C1), or Part B finds $K\le13$: claim 1 or 3 is wrong; report the set and withdraw the claim.
- If Part B finds $K=14$: the route through a forest gauge gives the decay lemma for block variables for $\beta<\frac27$, and no forest of the class gives more. Report the forest.
- If no forest with $K=14$ is found at period two: report the least $K$ found and say that the search was not exhaustive.
- If Part C finds $K\le13$: report the forest, verified on a torus of side eight; the range becomes $\beta<4/K$.

## Predictions

1. Part A: at least eight exact covers (the source states eight direction fields); none satisfies (C1).
2. Part B: $K=14$ is attained at period two, by a forest with 15 links per cell (a spanning tree of the 16 site classes). So the answer to the packet's question is no for twelve partners, and the best range by this route is $\beta<\frac27\approx0.286$, between $\frac29$ and $\frac13$.
3. The spectral radius of the free-partner graph of the best period-two forest is between $13$ and $14$.
4. Part C finds no forest with $K\le13$ within its budget.
