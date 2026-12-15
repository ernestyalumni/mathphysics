## Pre-run source notes

The independent C++ program uses two half paths and Laurent weight
coefficient differences. The independent reduction groups objects
on identical translated vertex sets by their **sum** of spin
multiplicities within each degree and flux. Grouping is safe
because exclusion depends only on those vertex sets. Translation
preserves the parity sectors of an even-degree edge configuration.

Source inspection before any numerical run exposed one mechanical
coordinate issue in the supplied Python reducer. Its forbidden-set
dictionary keyed each entry by the translated vertex set, while
storing the old rooted set in the value. The later triple
intersection test reads the value. Keep the translated vertex
set also in that value, with weight and translation class
unchanged. Otherwise every pair tested for disjointness there
would meet spuriously at zero. Both formulations, enumeration
parameters and thresholds remain as registered.
