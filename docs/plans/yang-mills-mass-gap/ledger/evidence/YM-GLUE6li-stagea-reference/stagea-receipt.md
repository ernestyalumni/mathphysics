# Independent GLUE6li Stage A repaired producer receipt

Source 60ec402320ef92e056ed40aef34bc3ba7cca1939 (SHA256 f7f44fae4b13220f9dbc02a2564e14de9b68330c114ace9e961f1a0e28ba4942) was unchanged from the prospective independent freeze. The geometry/control receipt is ded63707664c786aff88e18e945bbedc7d21d482. Independent inspection of 39d4f67e1 verified that the only executable repair from producer 2cfb93c0c was the registered pin-header insertion before the existing synthetic writer. The initial failed attempt's output remained unopened by this reader.

After the repaired outputs sealed and PI dispatch, one CPU replayed the frozen independent reader on the three Stage A cases. All exited zero. Exact geometry, source, binary, wrapper, geometry source, dependency, manifest and raw seals, metadata, pin keys, checkpoint keys, quaternion norms, producer flags and registered wall caps passed in every case.

Producer manifest hashes:

- zero a76a07a8941fc3fc0440f108720fd45867b1a5f47300abe5374e73c1c0b82670
- benchmark e8a960560d923059bba6332c12b37a0d32ded4a0e3236ed7ff58e2b3ee4c4412
- outer 16807c96216297513ce31940010ee587bdafdcc8e1b8b4c2c11b30a1fb2dcd4e

Independent report hashes:

- zero 9de83f0b7b52a8a1ff7af5ba637fb186ce6162e5b97096278991a893df01d21d
- benchmark 07bf8409bd6bfe84f00472d892fcd6ba8b9d1f49b91f419e71caf897d652b66a
- outer 1f2f837b17039cfb743b3432ff89e9d1641c3182d19abe63c0c2423c10ed1903

The zero and benchmark cases each have exactly 5104 complete pin rows and 128 paired endpoint rows. Zero coupling gave exact numeric equality of the raw marked D and framed F_z at all 128 entries, including both starts and both checkpoints. Every paired difference and mean variance was zero. The all-free equality is an additional checked producer flag; the independent raw endpoint schema reads only D.

For zero coupling at sweep 200, the pooled 64-pair Haar diagnostic for either row has means (-0.0367053,-0.0482679,0.0777042,0.0494669), corresponding SEs (0.0615621,0.0650157,0.0591157,0.0645629), and second moment diagonal (0.2401103,0.2686337,0.2262022,0.2650538). Full second-moment and covariance matrices and each start/sweep group are in the sealed independent report. These are descriptive checks against Haar mean zero and second moment I/4, with exact pair equality as the registered numerical identity gate. The synthetic benchmark pooled final paired mean covariance trace relative to the sum of individual row-mean covariance traces was 0.821750234. It is a timing/variance diagnostic.

The benchmark wall clock was 0.731035138014704 s and the outer ten-round timing probe was 0.4174437429755926 s (plaquette 0.6286299539297137, save_case=-1). The zero probe was 0.42752553592436016 s. The independent calculation of the prescribed timing projection is

    2*(108*0.4174437429755926+8*0.731035138014704)
      = 101.86441069096327 s < 240 s.

All source and comparison checks passed, and the registered timing gate passed. Each independent replay took at most 0.32 s and at most 20880 KiB peak RSS. CPU claim and release recorded. No GPU or stationary-field acquisition by the independent reader.

Combined independent Stage A gate receipt SHA256 **fc7936d40bf9d3f24bbc256ffbac8e19dcfdcbba07eae8439fdde4a2e490621b**. Its ten-file private manifest SHA256 ddefa2e355b837ee9d90bbb3a06e2ab04ec507f3e7ffc4e6db8480694d02ec95, all entries verified. This receipt certifies the prospective Stage A controls and timing only. Stage B and its separate reader/dispatch requirements remain as registered. No stationary samples or Stage B raw values were accessed.
