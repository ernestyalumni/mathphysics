# F7b independent complete cap-two sparse map result

The independent reader and two-phase registration 6f7040ec9 and
primary source aaed148e3 with cap-two registration 0113d6421 were
frozen before execution or output comparison. Both independent
registered phases ran exactly once and exited zero.

| Phase | Elapsed s | Peak RSS KiB |
|---|---:|---:|
| Local, linear and direct controls | 1.34 | 22,840 |
| Full sparse map | 8.58 | 31,616 |

Each phase used a separate fresh monitor and recorded claim/release
on one niced desktop CPU, with 300 seconds and 512 MiB as registered.
No GPU, physical data or moment calculation was involved.

All 28 local value-map compositions and 196 complete local product
comparisons passed in both phases. The 72 nonzero exact local scalar
entries agreed byte-for-byte across the independent phases. All
99 linear invariant images were the corresponding Fourier basis
identity. The eight direct old raw-entry projection controls
covered all seven total colors, the fixed orientation-odd example,
nontrivial intermediate paths and highest singleton. Their complete
10,872 logical coefficients (216 nonzero, 10,656 zero) matched the
corresponding complete factorized-map columns. The eight direct
images also matched byte-for-byte with the subset of the separately
sealed full independent map. The odd-orientation coefficient was
-6 and the missing R+1 mutation was detected. The correct center
dual network factor was 1/3, whereas substituting embedding columns
gave 18 for the registered wrong-metric control.

The complete independent map has 630 center keys and 1,359 target
Fourier invariants. Input and nonzero coefficient counts by total
twice-color are

| R | Logical input columns | Nonzero coefficients |
|---|---:|---:|
| 0 | 9,801 | 65,910 |
| 2 | 41,616 | 241,931 |
| 4 | 33,489 | 238,027 |
| 6 | 9,801 | 107,162 |
| 8 | 1,296 | 23,294 |
| 10 | 64 | 2,267 |
| 12 | 1 | 99 |
| Total | 96,068 | 678,690 |

There are 84,312 nonempty input columns and 130,556,412 logical
entries, of which 129,877,722 are zero. The independent color-network
cache had 4,213 misses and 91,855 hits. The canonical complete
pair-to-Fourier CSV was 36,699,458 bytes.

Independent seals:

- local-reduced.csv (both phases):
  464a984a5efbe665f189b74982d04fb290df053f00323c27bfed0aa0cc987f47
- selected-direct.csv:
  b4c27980a7eb40bb43cc285ad2fa8f1c09eb75ec6c0a7870469aaae9b081fe34
- controls manifest:
  ffec034662cf585ddb5653e99fca163ff8529994f5b00a376d4916624cb8ee87
- pair-to-fourier.csv:
  848b7c729a86d126f9aa0f5010ded7e4928a12c87d856f0d72f36b77a00d7d89
- full map manifest:
  0b275209cb82dc3c7a5e80b6a2ae6075072baf6871de6253db22ffbc74cb5429

After these outputs sealed, the PI reported that both primary
canonical CSV digests (local reduced and full pair-to-Fourier)
matched exactly. The canonical key ordering, fraction format and
sparse-zero convention make this complete logical map agreement,
including every zero. The primary candidate-map implementation and
output were not examined by this independent reader before sealing.

The complete cap-two pure algebra capacity and exact representation
identity are verified within one model family. Physical cap-two
coefficient acquisition, CRT application, directed moment inequalities
and continuum conclusions require separate work.
