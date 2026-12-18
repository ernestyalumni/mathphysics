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

## Addendum (December 18, after the first run; committed before the programs below exist)

**What the first run gave** (commit `4065720c`, `forest-search-output.txt`). Part A as predicted: eight exact covers at period two, none with (C1). Part B: $K\le13$ excluded at period two by exhaustive backtracking; a forest with $K=15$ found and verified; $K\le14$ not decided (the backtracking stopped at its limit of 240 s, and local searches of about 90 s and 60 s found nothing). Part C: nothing below fifteen found at period four. Prediction 2 is therefore not confirmed.

Two departures from the text above, both in that run: the backtracking was run for $K=13,14,15$ in turn with a limit of 240 s each, and Part C searched $K\le14$ (300 s) as well as $K\le13$ (600 s).

### A1. Decide $K\le14$ at period two

The same question as Part B with a stronger exhaustive search: backtracking with propagation (a free link that can only just reach its number of fixed partners forces them; a link that closes a cycle is forced free; a link that could not be free is forced fixed; a bound on what the remaining tree links can supply), branching on the most constrained link, over all sixteen markings, limit 30 minutes. $K\le13$ and $K\le15$ are run first as controls against the first run. A check that the reflection of one direction is a symmetry of the partner structure that exchanges the two links of that path (so that the sixteen markings are equivalent) is added; all sixteen are searched anyway if time allows.

### A2. A second count, for the measure conditioned on all block variables

In the proof of the source's Lemma 117 (i) the sums are over the links of the set $V$ whose variables are integrated (`main.tex:9212–9225`). When the block variables are conditioned on, the marked links (the free link of every coarse path) are frozen and are not in $V$. Call a link *inert* if it is fixed or marked, and

$$K'(F)=\max_{e\ \text{not inert}}\#\{\text{partners of } e \text{ that are not inert}\}.$$

Then the lemma holds for the measure conditioned on all block variables with $\xi=K'(F)\beta/4$. Where the block variables of a region are integrated, $K(F)$ is the count there; A2 is about the fully conditioned measure only (the fibre measure of the source's Theorem 118).

**Claim on paper.** Under (C1) and (C4), $K'(F)\ge12$ at every period. (All path links are inert, $\tfrac12$ per site, and the eight at a coarse site form 24 pairs of partners; the forest has at most $\tfrac{15}{16}$ links per site; with seven inert partners required the count fails.)

**Search.** Period two: the exhaustive search of A1 with this count, for $K'\le11,12,13,\dots$ in turn until a forest is found, limit 15 minutes each, verified on a torus of side four by direct construction. Period four: local search with restarts for every value below the period-two result down to twelve, ten minutes each; not exhaustive. For reference the program also reports $K'$ for the gauge of Lemma 116 alone (no link fixed off the paths).

### Decision rule for the addendum

- A1: if a forest with $K\le14$ exists at period two, the range for statements with integrated block variables becomes $\beta<\frac27$ with it; if the search is complete without one, the least count at period two is fifteen, $\beta<\frac4{15}$. If the limit is reached, say so.
- A2: if $K'\le11$ is found, the claim is wrong and is withdrawn. If $K'=12$ is found at either period, the fully conditioned measure has the decay lemma for $\beta<\frac13$ with that forest. Otherwise report the least $K'$ found and the range $\beta<4/K'$; period four stays open.

### Predictions for the addendum

5. A1: no forest with $K\le14$ at period two; the search completes.
6. A2 at period two: $K'\le12$ is excluded and $K'=13$ is attained. (On paper a spanning tree would have to be a path from one arm of the star at the coarse site, which the two-coloring of the sixteen site classes forbids; not written out.)
7. A2 at period four: the local search does not find $K'=12$.
8. With no link fixed off the paths, $K'=18$.

## Addendum 2 (December 18; committed before its program exists)

**Known at this point** (`addendum-output.txt`, the run is still in its period-four part): at period two, under (C1) and (C4), $K\le14$ is excluded by a complete search, so the least $K$ is fifteen; $K'\le14$ is excluded as well and $K'=15$ is attained. Prediction 5 holds; prediction 6 fails ($K'=13$ is not attained).

**A correction to the program.** The test "no cycle in $\mathbb Z^4$" used in Part A accepted a component of the period cell with two or more independent cycles when their windings were linearly independent. That is wrong: such a component lifts to a graph with cycles (a commutator of two loops has winding zero). The correct condition is at most one independent cycle per component, with non-zero winding. The eight exact covers consist of straight lines, so the counts of Part A should not change; Part A is rerun with the corrected test.

**A wider class.** (C4) asks for finite trees because on a torus an infinite periodic tree closes up and its holonomy cannot be removed. The source's own line field consists of infinite straight lines and is used in boxes (`main.tex:2397`). In a box the requirement on $F$ is only:

- (C4') $F$ is periodic without cycles in $\mathbb Z^4$, and each tree contains at most one coarse site.

A tree may then be infinite if it contains no coarse site (a straight line through sites with an odd transverse coordinate, for instance). In the period cell: a component that contains a coarse site class is a tree; any other component has at most one independent cycle, with non-zero winding.

**Search.** Period two only, exhaustive, with the propagating search extended to (C4'): the least $K$ and the least $K'$, from the values excluded on paper upward ($K\le13$, $K'\le12$) until a set is found, limit 15 minutes each. Verification of a set found: (C1) on the cell; (C4') by an independent pass over the components of the cell (links, sites, winding of the cycle, coarse class); partner counts on the torus of side four.

**Decision rule.** Report the least counts in the wider class with their status (complete search, or limit reached). If they are smaller than fifteen, say that they apply to boxes only, where the block-variable statements of the source and of YM-W2 have not been written, and that the torus needs one free link on every closed line. $K\le12$ found would contradict Theorem 3' of the note; then the theorem is withdrawn.

**Predictions.**

9. Part A rerun: the same counts (eight covers, eight without cycles, none with (C1)).
10. Wider class, period two: $K=14$ is attained and $K\le13$ is excluded.
11. Wider class, period two: $K'\le12$ is excluded; $K'=14$ is attained.
