# Frozen two-cube release protocol

Use tasks/YM-R170.md and reference.md. The pressure build has 37 modules and 123 axiom reports. The signed build has 34 modules and 98 reports. They share the initial 29 modules and 71 reports, through AxisProbe. First compile the full YM-R168 baseline, then the five exclusive YM-R157 modules, then the four additions below, in order. Use a fresh read-only source stage from the same public pin and the same isolated offline Lean 4.35.0 mathlib image. No development objects may be reused.

| Module | SHA-256 | Reports |
| --- | --- | ---: |
| OnlyCubes | 9c89bbc2c2dd0c8b3e4290ac0c1a21f005f8069404e31a4217275383b12e2be6 | 8 |
| AllRectangles | a7c2610ba0a270c63e95ae97dec0eecbcb89e000c40de97e0cecd407959992ba | 8 |
| CubeAction | 5c8aecf3b0647a46826546c83396dcdfe6d5c6bb51d7b2ab8e780e020d652fc0 | 7 |
| Eventually | 536c89efebb02edf65f9952bae2dba5a9d96c1186f7d7f3f0619923fe6a38491 | 5 |

Require 46 modules and 178 axiom reports, 272 lines including the version and final count. The verifier restores both original transcripts, with closing lines, and checks both full digests. The raw line slices are zero based with excluded right endpoints. The shared data are [0,130), pressure-only [130,198) and signed-only [198,235). Check each added source hash and every new named axiom report. Require exactly propext, Classical.choice and Quot.sound for all new reports. Check end of file. Record the complete digest and compare independently obtained logs byte by byte.

Predict a pass and six separate rejections. Mutate the first source digest, remove the hash line exclusive to the pressure baseline (ConvexAxis), remove the hash line exclusive to the signed baseline (Price), insert a different axiom in the jump_compare report, drop the final line or append it once more. These checks address the transcript parser only. A clean run independent of the development session and a later execution directed by another family are both required.

The incremental development initially printed Ord.compare after a local theorem rename. Its intended target is jump_compare and the release requires that exact name. A reserved identifier in the reference definition and an incorrectly targeted multiplication rewrite led to compiler diagnostics and one failed dependent import. Using refEx and specifying the two factors fixed them. All four additions passed the subsequent incremental checks. No transcript from those checks is used for the release.

**Digest correction.** The first table and verifier at aab9f789 used the exact development bytes without their final line feeds. All four committed sources have the extra terminal line feed. The four SHA-256 values above and in verify.py are corrected to match those Git blobs. No Lean source, compilation command, axiom rule, transcript check or predicted result changes. Exclude the first run using the stale verifier. Require new author and separate family replays from this corrected freeze. No line stripping or normalization is permitted in the verifier.
