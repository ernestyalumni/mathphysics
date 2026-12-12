# Frozen two-cube release protocol

Use tasks/YM-R170.md and reference.md. The pressure build has 37 modules and 123 axiom reports. The signed build has 34 modules and 98 reports. They share the initial 29 modules and 71 reports, through AxisProbe. First compile the full YM-R168 baseline, then the five exclusive YM-R157 modules, then the four additions below, in order. Use a fresh read-only source stage from the same public pin and the same isolated offline Lean 4.35.0 mathlib image. No development objects may be reused.

| Module | SHA-256 | Reports |
| --- | --- | ---: |
| OnlyCubes | 40c980cd2fb684206d8b1fb881c7089f2ec35f840a69f5299a0598a8501fdc7a | 8 |
| AllRectangles | 23e34f16ac28fbb4c61bda4485bbfc850180a883b8ec3e8e64d8b240d94aba03 | 8 |
| CubeAction | de042663f3c4046305e10b74f436cc504930654cc1482b1e9edfc529b3ee7ace | 7 |
| Eventually | 39e427df89acc0d3e4f74dadfe24cb112c04ea7c11a1df94ef4a087488afd595 | 5 |

Require 46 modules and 178 axiom reports, 272 lines including the version and final count. The verifier restores both original transcripts, with closing lines, and checks both full digests. The raw line slices are zero based with excluded right endpoints. The shared data are [0,130), pressure-only [130,198) and signed-only [198,235). Check each added source hash and every new named axiom report. Require exactly propext, Classical.choice and Quot.sound for all new reports. Check end of file. Record the complete digest and compare independently obtained logs byte by byte.

Predict a pass and six separate rejections. Mutate the first source digest, remove the hash line exclusive to the pressure baseline (ConvexAxis), remove the hash line exclusive to the signed baseline (Price), insert a different axiom in the jump_compare report, drop the final line or append it once more. These checks address the transcript parser only. A clean run independent of the development session and a later execution directed by another family are both required.

The incremental development initially printed Ord.compare after a local theorem rename. Its intended target is jump_compare and the release requires that exact name. A reserved identifier in the reference definition and an incorrectly targeted multiplication rewrite led to compiler diagnostics and one failed dependent import. Using refEx and specifying the two factors fixed them. All four additions passed the subsequent incremental checks. No transcript from those checks is used for the release.
