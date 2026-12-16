# YM-R435. Exact noncollapsed Z2 trace and local compression control on CUDA

## Result

On the noncollapsed spatial \(2^3\) slice, both CUDA devices agreed with the independent exact CPU reader at all 352 Stage I rows. The original-basis and independently authored dual-basis full fourth-period CUDA calculations then matched at all 88 rows across eleven primes. There are 16,384 states per center sector. All sectors are present in the unprojected thermal sums.

For the interacting registered coupling, the exact normalized purity is about \(0.070403831605\). The single-patch electric cutoff gives \(0.170764571528\) after renormalizing the retained trace. It retains only \(0.216878890113\) of the second trace and \(0.114086968787\) of the fourth trace. A stability test that looked only at the retained ratio would therefore overstate purity by a factor greater than two. The registered sufficient thermal-rejection lower bound is about \(0.002518678897\), below the exact unprojected value.

## Labels

**Reproduced** for the finite-group integer transfer traces, local rejection controls, sample residues, full CRT reconstruction, and device agreement. Both implementations of the fourth trace were independently authored before either full run. **Inconclusive** for spatial tensor truncation in SU(2) or for continuum Yang–Mills.

## Evidence

The Stage I design was frozen at `d9806fe9`. The primary CUDA code is from `029ea904`, the independent integer reader from `7b4ec145`, and the exact reduction from `7d97d26c`. The CPU checked both bases and the collapsed R432 normalization. The GPU code rejected the dropped periodic plaquette. The reduction rejected a missing sector and a changed residue. The overlapping projector inequality, its commuting special case, and the exact raw insertion tests all passed in all 32 Stage I geometry, coupling, and sector records.

The fourth trace was first checked on the 24 preregistered difference and sector rows. Direct integer sums on the CPU took 293.1 s, and the GPU sample matched byte for byte. The single-prime full GPU pilot took 1.78 s with about 2.1 MiB of reported global device allocation and 64 KiB of dynamic shared memory per block. The pilot alone is a timing result. Under the separate design at `130cc8b1`, the complete exact result used primary source `dbfc72bc`, dual input emitter `388b981e`, independently authored dual CUDA source `ebd15abd`, and frozen decision reducer `2b00f88e`. Both full reductions match the earlier first-prime pilot. Dropped-sector, changed-residue, and omitted dual normalization mutants are rejected. Accumulating all eleven moduli on the desktop RTX 3060 in the original basis took 16.56 s wall time. The independent dual implementation on the laptop RTX 3070 took 6.47 s. These are run times of different kernels on different devices, with no implied speedup for one device relative to the other.

In the interacting finite-group control of this note, the original-state empty-patch rejection is \(0.651507241859\) and the plaquette multiplication expectation at period two is \(0.555985536037\). That rejection is a single-insertion probability in the original thermal state. The repeated projected trace loss is a different quantity. The phase-I and phase-II exact reductions reconstruct physical and compressed traces before forming either purity; normalizations do not rely on an iterative eigensolver. From the exact full purity below \(1-1/45\), this finite-group fixture fails the small \(1/45\) cost threshold. No consequence for an SU(2) box follows.

### Replay

From the evidence directory, use independent build/output roots and the registered resource procedure. Build `gauge_fwht.cu` and `dual_opus.cu` with CUDA C++17 and `-arch=sm_86`. Stage I runs `integer_opus.py integer`, `integer_opus.py stage1 --basis mixed`, and the default original CUDA command. Pass the two CPU data tables and each GPU Stage I table to `verify.py`. Stage II uses the original executable with `--stage-ii-sample` and `--stage-ii-full`, and `integer_opus.py sample` for the direct CPU sample. For the full set use `--full-fourth` in the original executable and pipe the binary output of `python3 -B emit_dual.py` to the dual executable. Pass their output tables, the single-prime pilot, and the Stage I integer table to `verify_fourth.py`. The two manifests in the evidence directory specify the relative output paths and their exact hashes. Both GPUs and the CPU are released.

## Not done / not checked

GAP: The projection removes a large part of the full trace and its sufficient certificate has a large gap. This comparison does not select an improved projection or furnish a physical Wilson-regulator contraction. A finite-group trace comparison cannot establish a continuum mass gap.
