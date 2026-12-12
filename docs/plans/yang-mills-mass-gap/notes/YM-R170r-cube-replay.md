# YM-R170r | Independent cube replay and review of the finite grid argument

## Result

An Opus 5.5 session initiated a fresh offline Lean run on YM-R170, inspected the four new sources and the two baseline reconstructions, read the complete transcript and accepted the finite and frequent statements. The new transcript is byte-identical to the author's corrected release. The paper entropy argument of YM-R169 has separate conditional support from Opus, Kimi K3.1 Pro and a second Grok 4.7 reading after clarification.

## Labels

**kernel-checked** for the new Lean declarations of YM-R170 on its specified public input. **conjectured** for the finite entropy, grid and iteration arguments of YM-R169. No physical measurements or verification of a seed. Codex supplied the fixed executor, reconciled the reviews and checked the resulting files.

## Evidence

### 1. Replay record

The review was registered at 30e57c27. Input report 81459965 uses the corrected release manifest at a79f90d3 and the public October source at 3456e5e75cf8d4cd558955a5c7638fba2d68f464. The referee used the single-use executor to request fresh compilation, check its progress up to success, run validation and read transcript lines 1–136 and 137–272. A new read-only stage and the offline Lean 4.35.0 mathlib image with digest sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa were used. The recorded transcript has SHA-256 cbbcc1432fbe865c1a629fd78280400479ca22270cc7419b01308f39fb12f970. The reply has SHA-256 47cff594f82921de4153081f7b791cb23117024652ee21046e7b707848c2bf9a.

| Transcript lines | Component | Modules | Reports |
|---|---|---:|---:|
| 1 | Compiler identification | 0 | 0 |
| 2–130 | Through AxisProbe | 29 | 71 |
| 131–198 | YM-R165 and YM-R168 | 8 | 52 |
| 199–235 | YM-R157 | 5 | 27 |
| 236–271 | YM-R170 | 4 | 28 |
| 272 | Final count | 0 | 0 |

The verifier restored the closing lines of both old transcripts and matched their full digests. It checked the four added digests and all 28 new axiom reports, each naming exactly propext, Classical.choice and Quot.sound. Altering a shared digest, omitting the pressure-only ConvexAxis digest, omitting the signed-only Price digest, substituting a new axiom in jump_compare, removing the footer and adding a second footer were rejected separately.

The referee requested OnlyCubes, AllRectangles, CubeAction, Eventually, Realization, AxisReal, GraphTorus, PinGauge, Uniform, RawRate, Price, NativePressure, the driver, verifier and portions of Pressure, OneAxis and LimitBoxes. The record verifies the reads, compilation and validation. Opus used the supplied operation for checking hashes and mutations and lacked a second arbitrary command interface. The investigator prepared the stage, digests and checks. The original excluded run with development hashes was outside the referee's view. Warning rejection on the public transformed dependency modules differs from the strict warning rule on the new files.

The reviewer described a second run as outstanding within its own session. The program has two isolated builds at the corrected freeze, one directed by Codex and one directed by Opus. The latter is the separate-family run that was requested. A direct byte comparison of those two logs succeeded. Neither incorporates the earlier excluded build.

### 2. Statement audit

The two definitions of Six agree by reduction. The proof uses the original shifted Wilson action and product probability Haar, with the two-cube derivative equal to the mean total price on the larger cube minus sixteen times that on the smaller cube. The integral direction and zero value at zero coupling were checked. No pointwise derivative sign occurs in SignedCubes. The finite ratio test (2) in YM-R170 uses \(53/50\). Its logarithm is larger than \(1/20\), so the small integral is sufficient without being necessary at the same length.

The reviewer tried \(m=512\), \(u=614401\), the first odd side above \(1200m\). Then \(v=307200=600m\), \(D(2v)\le15\cdot100/(1699\cdot400)<1/440\), and \(16(101/100)^4/440<1/20\). No decrease of the absolute excess is required. The finite reference sign statements need the indicated side order, while the scaled comparison accepts any real reference. All rectangular conclusions use positive lengths and the original \(t\ge0\). The exponent in Tail is real.

The paper explanation of the Tail converse originally invoked the valid wider \(1/256\) criterion. AllRectangles.lean actually invokes six_of_cube using the stronger premise \(1/400\le1/320\). The source check confirms both thresholds in Uniform.lean. The author aligned the prose with the actual proof and repeated the positive side, coupling and Tail restrictions. No Lean change was needed. All multiplier changes occur before the frequency quantifier.

### 3. Separate finite-grid readings

YM-R169 uses 2304 simultaneous finite differences \(16\log Z(C_u)-\log Z(C_{2u})\le1/10\) at a common coupling. Opus and Kimi both found the finite-reference forward entropy drift and two phases of the iteration valid on the stated spectral inputs. They asked for more detail on the conversion of the fixed transverse representation and the growth bound used in the converse. The first Grok reading raised a stronger objection involving changing spectra, the sign of a finite-reference excess and odd widths.

The revised argument fixes a transverse triple for every use of a common time spectrum. The longer secant when changing several sides compares **pressures** across boxes. The entropy term using the original spectrum is evaluated back at its original transverse box. No common eigenvalues across different spatial triples are needed. Nonnegativity with a finite reference is used on the lower side of its size range. Beyond the reference a signed upper comparison suffices. YM-R170 proves those reference signs and the scaled monotonicity, and covers all odd widths in the converse with the stronger \(1/20\) bound. The second Grok reading accepted these clarifications conditionally.

The entropy lower bound, the discrete drift with \(10n^{-3/2}\) error and the iteration finding a width with \(K_n<1/17\) remain paper arguments. The final enlargement to \(100\cdot 2^{17}b\) uses the Wilson growth comparison. Separate frequent hits of the individual 2304 comparisons would not suffice.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R169 | Kimi K3.1 Pro | d04651348ab3cb4a07bb758726a1b711d66161a468320abf2a957420a067ec2f | 25fdef21777010bc48c7079658d2778f73854ae9095b461f73fbf3d861a57b47 |
| R169 | Opus 5.5 | d04651348ab3cb4a07bb758726a1b711d66161a468320abf2a957420a067ec2f | 8bb17681169388bb30a26d983714dec64b9afe9aff41ca33bb7a867782872d6a |
| R169a | Grok 4.7 | 644f3f3f6bc6150f544e0316e2423b6140acc8b5f7ce245db68bfb2db1cf24fc | ad4a90753801eec3753f3d403ccb4561e6f538f1c540393096fc535b1c6cbd43 |
| R169b | Grok 4.7 | 67b04abd2126eaca5a571e5c3b56da62d10b58929453693c1913b310ee905a26 | 6cee8c854511d4f81f4c4fc61cfff03f3fd257e905ab294cd3a0f6afe4012041 |

The reply hashes identify the independent text readings. They do not replace the proofs or the scope checks.

## Not done / not checked

GAP: the formal and paper tests still require an absolute, finite-size estimate on the physical trajectory. Pressure convergence at one fixed coupling does not provide it. The finite grid entropy proof has no Lean replay. Neither a continuum mass gap nor uniqueness is established here.

## Resume here

Retain the two-cube criterion as a finite alternative when evaluating possible physical input estimates. Check that a new estimate controls the extensive cancellation at one parameter and gives the required length before frequency.
