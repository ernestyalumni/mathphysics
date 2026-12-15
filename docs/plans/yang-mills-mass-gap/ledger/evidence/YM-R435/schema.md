# R435 output schema

Each row is a whitespace-delimited UTF-8 line without a tagging header. Serialize integer residues in base ten with \(0\le r<p\). Standard output contains only rows. Send timing diagnostics to standard error. Iterate geometry `two-site` then `cube`, coupling `free` then `interacting`, sector integer 0 through 7, and primes in the registered order. Sector integer is \(b_x+2b_y+4b_z\). The per-sector fields use the integer scale, not probability-normalized traces.

Stage I row:
```
sector GEOMETRY COUPLING SECTOR PRIME DIMENSION Z1 Z2 Z2_P0 REJECT0 MARKED
```
The CPU reader may expose a second mode that outputs one exact integer row per geometry, coupling, and sector, with the same last six fields and the word `integer` in place of PRIME. The primary comparison requires the full modular schema above. Do not print any additional rows unless an explicit mutant or Stage II mode is activated.

Stage II sample row:
```
sample cube interacting SECTOR PRIME DIFFERENCE Z4_CONTRIBUTION Z4_P0_CONTRIBUTION
```
Use `DIFFERENCE` equal to the physical 24-bit mask, not a local coordinate index. In the already registered full one-prime pilot replace it by the word `all` and sum these contributions over the neutral subspace. Compare the sample separately from timings.

The CUDA implementation should batch independent transforms without assuming resident storage for the whole transfer matrix. Use exact unsigned modular arithmetic with checked overflow bounds. The CPU implementation uses Python or C++ big integers and builds all incidence data independently of the CUDA program. The Stage I run compares 352 sector rows. Both readers freeze before any execution.
