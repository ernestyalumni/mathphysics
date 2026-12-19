# N29A slice producer — interface and synthetic controls

This dependent implementation uses the tensor specification at f33a1b6ab.
It is written before the local gauge-intertwiner table or any case values
are read. The contraction code treats weights and vertex arrays as
nonnegative scalars and does not implement recoupling.

## Interface

The first input line is one of:

    MOD 1000000007 2
    MOD 1000000009 1
    REAL 0 2

The last integer is the number of x-directed slabs, one or two.
After the header, for each slab supply four x-edge state dimensions
(in cyclic vertex order), then four weight vectors in the same order.
For each of nx+1 planes supply the four cyclic yz-edge dimensions,
then for each of its four vertices a scalar count followed by that
many entries. Entries are row-major in the index order
(left_i,right_i,prev_i,next_i), with the missing left or right edge
dimension equal to one, prev dimension yz[(i+3)%4] and next
dimension yz[i]. The vertex count is the product of these dimensions.
The outgoing yz-edge weights are already included in these vertex
arrays. The final 1/4 for a normalized marked trace is applied by
the gauge-table custodian, not by this scalar-only reader.

For the originally registered J<=3, every unmarked state dimension
is at most four and every marked dimension is at most seven
(including the J+1 output label at lag zero). The reader requires
all dimensions in [1,7], the two registered primes in MOD mode,
canonical unsigned residues, and nonnegative finite FP64 entries
in REAL mode. It rejects all missing, extra or inconsistent records.

The CUDA reader forms each slice entry by splitting the four-cycle
in two length-two products and then sums over the two remaining
indices. It computes the x-edge products and the final joins on the
device, with a deterministic shared-memory reduction per CUDA block.
Only the last short array of partial sums is added on the host (in
uint64 modular arithmetic, or a long-double accumulator for FP64).
The host-only CPU reader instead enumerates the four ring states
directly, then for two slabs contracts the left boundary into the
middle before summing the right boundary. It shares the input parser
and elementary ring arithmetic with the CUDA reader. An independent
model-family table and arithmetic reader remains required for
physical results.

    c++ -O3 -std=c++17 n29_slice_cpu.cpp -o n29_slice_cpu
    nvcc -O3 -std=c++17 -arch=sm_86 n29_slice.cu -o n29_slice_gpu

Both executables accept a file argument, or stdin with no argument
or with "-" as the argument. They print one compact JSON receipt
with the unnormalized scalar value, dimensions and array bytes.
The GPU receipt includes the available device memory observed at
launch. Device arrays are limited to 500 MiB before any allocation.
No output is clipped or normalized by the producer.

## Synthetic controls fixed before build or launch

The controls below use no gauge tables. Use exact rational
arithmetic in the synthetic generator to supply the expected
results and both registered modular channels. Convert the same
nonnegative rational inputs to FP64. Require exact modular match
and relative FP64 agreement <=1e-10 (absolute <=1e-12 for
zero), independently of the other reader.

1. One cube, all dimensions one. Its four x-edge weights are
   2,3,5,7, its eight vertex scalars are 1,...,8. Expected
   value 210*40320 = 8467200.
2. Two cubes with x dimensions (2,1,2,1) and (1,2,1,2),
   yz dimensions (2,3,1,2), (3,1,2,3), and (1,2,3,2).
   Define x-edge weights at slab x and vertex i to be
   1+(x+i+1)s. At plane x and vertex i use the separable factor

       (2+x+i) [1+(x+i+1)l] [1+(2x+i+1)r]
                 [1+(i+1)prev] [1+(x+2)next].

   The expected sum is the product of all twelve constants
   times the independent sums for each of the eight x and
   twelve yz edges. In the x-edge sum multiply the outgoing
   factor from plane x, incoming factor from plane x+1, and
   that edge's explicit weight. In the yz-edge sum multiply
   the next factor at vertex i and the prev factor at (i+1)%4.
   This gives an exact integer independent of slice contraction,
   with deliberately unequal dimensions and incident factors.
3. A second asymmetric two-cube fixture with the same x dimensions
   and yz dimensions (2,2,1,1), (1,2,2,1), (2,1,2,1).
   Use half of each x weight in case 2. Use the nonseparable
   vertex factor [1+((l+2r+3prev+5next+11i+13x) mod 7)]/2.
   Compute the expected rational sum by enumerating all edge
   states on the whole graph, with no slice decomposition.
4. Set one entire vertex factor of case 3 to zero and require
   exact zero in all three arithmetic channels.
5. Malformed input controls reject the wrong prime, a signed
   negative modular residue, a dimension above seven, an
   incorrect vertex count, a truncated last tensor, a trailing
   token, and a nonfinite REAL entry.

Run the tiny host-only control before any CUDA source execution
if a low-priority CPU slot is authorized. Run the same CUDA
fixtures within the registered short GPU slot after N27S release.
Each control must report its actual outcomes. Any source fix
after a failed control receives a new pin before rerun.
No physical table or archived gauge values are needed for these
checks. The gauge producer is used only after the case/table
freeze and the required independent family review.
