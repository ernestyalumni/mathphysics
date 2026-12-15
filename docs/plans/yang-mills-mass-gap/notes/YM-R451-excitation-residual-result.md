# YM-R451. Exact excitation-residual benchmarks

The primary electric-flow reader and the independent Opus tree-gauge configuration-space reader matched all 39 exact rows, including the R435 all-sector second trace at q=2. They were frozen as a8bcc96e and bc3ea0fe, reduced by 76b533ae under the design cfd84d77. The unrounded stream SHA-256 is 0e8a210ee5cc4a9b3dff07f1547cbcd06a9f7231e12826716fffee1f6c2f303e.

On the interacting periodic \(2^3\) spatial \(\mathbb Z_2\) slice, for four filters of the empty electric basis state, upper endpoints for the normalized excited trace at period two were:

| Electric denominator | From unfiltered Rayleigh \(b\) | From filtered Rayleigh \(\rho\) | From Schur residual and \(\rho\) |
|---:|---:|---:|---:|
| 2 | 5.073269367 | 5.070772476 | 5.070772479 |
| 4 | 0.066578520 | 0.066578520 | 0.066578520 |
| 15 | 0.000271811 | 0.000271811 | 0.000271811 |

The first column uses \(b=\langle v,Kv\rangle\) for the trial \(v=K^4e_0/\|K^4e_0\|\), before the additional Rayleigh refinement. At q=15 even the unfiltered trial certifies \(1/90\), and both q=2 and q=4 remain uncertified under this test. The q=15 and q=2 predictions pass. The positive Schur comparison has the registered strict advantage over the basic Rayleigh bound in the two-state fixture. When the full trace is exact, the improved Rayleigh subtraction is always at least as tight as the Schur residual. This inequality is checked for all 12 settings, with an explicit directed subtraction audit.

The desktop electric reader used 3.97 seconds and 34,800 KiB. The laptop configuration reader used 18.58 seconds and 185,428 KiB. Both were released. The estimates are finite interacting binary-gauge controls. Any physical Wilson application needs the complementary trace or residual estimate at growing spatial size.
