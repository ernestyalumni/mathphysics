# R490 exact soft-momentum jet results

The desktop primary coefficient-inverse implementation
and the Mac whole-ring implementation agree byte for byte
on 60 sorted core rows and 30 stretch rows. Every harmonic
response, exact inverse, phase adjoint, classical and
dimension-two disk gate passed. The canonical SHA-256
digests are

- Core c1224c9d166f202438930f3e94805bdfa6411bdfc14c1e597017fec749207213
- Stretch 29247e0e327fde71d341dae0fa6559369fd1d7c85e009ebaded081b00ad89dec

The arithmetic solves the soft derivative on finite
quadrature meshes. Finite mesh constants, including the
nonzero four-dimensional toron term at mesh side two,
are retained in the JET records. The matched modular
data at mesh sides four and eight do not by themselves
specify rational coefficients or certify their sign.
