# F11 direct root-to-leaf Bernstein replay

**Prospective source only.** Base independent verifier `2d8e0f387`. The change is an optional evaluator for certified P leaves. The original verifier checks the input seals and held-out gate, constructs the signed polynomial, parses all preorder splits, handles unresolved nodes, and verifies upper witnesses. The new evaluator consumes the root geometry and signed power tensor from that verifier. The root control tensor is formed independently by the F3 affine falling-factorial method on the first P leaf in each root. No primary root array or reported control minimum is an input.

## Why the leaf array is exact

In one factor let A_ij be the barycentric coordinate at root vertex j of descendant vertex i. Compute A directly from the final geometry. In the order of coordinate flips of the root simplex, write normalized rectangular coordinates y₁,…,y_d. The barycentric weights are (1−y₁, y₁−y₂, …, y_d). Check nonnegativity, unit sum and exact reconstruction of the point. This also handles a permuted root.

Let b_α be a normalized degree-eight Bernstein control in the root simplex. The polar form is symmetric and affine in each of its eight arguments. The control indexed by β in the descendant is that polar form evaluated on β_i copies of descendant vertex i. Expanding each argument by its root barycentric coordinates gives exactly

    b′_β = Σ_α b_α [z^α] ∏_i (Σ_j A_ij z_j)^β_i .

Repeated assignments of the eight arguments to the same root multi-index supply its multiplicity inside the ordinary product expansion. An additional multinomial prefactor would count those assignments twice. Each matrix row sums to one. If v is the common denominator of a factor's vertices, expanding with integer coefficients vA scales the row sum to v⁸. Apply the three factor matrices to the same original root tensor along its distinct axes. The positive output scale is the root scale times the product of the applied v⁸ factors. The native minimum, divided by this scale, is the actual minimum over all 66,825 controls.

The original integer tensor order is [tetrahedron, segment × triangle]. The FLINT kernel skips zero weights and uses addition for unit weights. It takes a distinct destination tensor per changed axis. Identical root factors need no operation. Each P leaf starts at the root tensor. Splits reconstruct only the geometry of the two children. Intermediate signed control tensors and primary midpoint recurrences are not shared across leaves. Only the current root tensor and a bounded cache of twelve univariate-factor or multivariate-factor weight matrices persist.

## Prospective synthetic dispatch

Use the existing one-thread FLINT 2.8 ABI, system C compiler and Python runtime of the independent verifier. Build the shared object from the frozen source into a new external build directory. Record its hash and the FLINT dependency. Use the same resolved FLINT library for the C kernel and ctypes adapter.

    cc -O2 -std=c11 -fPIC -shared f11_blossom.c -o BUILD/f11_blossom.so -lflint
    python3 -B f11_blossom_controls.py BUILD/f11_blossom.so

Use one niced CPU, 900 seconds and 1 GiB resident memory for these prospective controls, with the usual monitor and machine claim. The fixed rational fixture is the seven-term shared F11 degree-eight polynomial. On roots 0 and 7, compare the identity, each child of the same tetrahedral edge, a four-split descendant changing all three factors, and a triangle with one vertex placed at rational third weights. At every cell compare the complete 165 × 405 integer array to the original full affine evaluation by exact cross-multiplication, and compare the exact rational minimum. Also require rejection of a negative constant P leaf and an outside-root vertex, and acceptance at zero. Prediction is complete equality on 668,250 entries. A single mismatch, build failure, or resource limit leaves the optimized path unverified.

For a separately dispatched certificate replay, use the existing independent CLI with the extra argument `--blossom-library BUILD/f11_blossom.so`. Retain the registered chart and node/depth limits. The reference path remains the default. Test performance on identical synthetic trees with the same frozen tensor and exact decisions before using speed as a scheduling premise. Runtime depends on how many factors move and the support of their matrices. Root conversion still costs one full affine pass per root/target containing a P. A root with only one shallow certified cell has little amortization. No physical output or private input was accessed and no build, controls, or replay was executed for this freeze.
