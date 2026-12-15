# C3D verification input correction

The first reduction at df93e68b stopped at the C2 input digest
check. The embedded C2 producer digest used cb5a where the
manifest at 4ac059ee contains cb5e. Both archived C2 outputs
match that manifest. Restore the digest from the committed
C2 manifest before replaying the arithmetic on the two identical
device files. Preserve the first exception. This changes no
input data, numerical expression, threshold or prediction.
