# YM-N41C0t — Additional sufficient cap-two row allocation

This paper supplement to C0s fixes a third signed test allocation before any cap-two full pair acquisition. It assumes exactly the same true central laws, uniform finite cutoff mean and norm error of C0s, and the separate directed rounding charges. The finite inequalities are open.

| Component | Finite cutoff upper | Full-spin upper |
| --- | ---: | ---: |
| e^0 | .04 | .042 |
| e | .06 | .062 |
| u | .07 | .071 |
| w^0 | .04 | .042 |
| w | .24 | .245 |

All decimals in this note denote exact rationals. With L=.56, h=.002078, m=.000424, directed upper square roots .2, .244949, .264576, .2, .489898 of the second column satisfy C0s (1) with the indicated strict third-column bounds (use t=m for u). In particular, M_K >= .559576, and with a uniform 2e-14 raw rounding charge the rounded mean minus this charge exceeds .559575.

For the mixed color term use the endpoint maxima from C0s of x²+(E−x)²/3 on [0,min(E0,E)] and its counterpart for w. The square roots of those maxima are strictly below .044 and .142. The axis square roots satisfy sqrt(e^0)<.205 and sqrt(u w^0)<.055. Consequently for unequal corners with the same uniform bounds the joint relative variance is strictly below

    v = (2(.260)^2+(.186)^2)/(.929)^2 = 169796/863041 < 5/24.

The exact row-diameter consequence of N38k satisfies

    v/(1−3v+v²) < .44 < .5.

All of these checks are rational comparisons and follow from squaring the asserted root bounds. Thus a uniform finite cap-two certificate for these five ratios would give q=.44 for the joined row at the specified isotropic benchmark. This is an additional prospective allocation. It establishes neither those finite signs nor a spatial gluing or running-scale bound.
