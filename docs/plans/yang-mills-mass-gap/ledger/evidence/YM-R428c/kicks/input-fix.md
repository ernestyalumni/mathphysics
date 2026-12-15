## Input type correction

The first implementation at 99e21c56 stopped on the first
additional R98 grid point. Python integer division constructed
a float for the reciprocal of 64 times the integer ceiling.
The directed outward routine refused that type. Construct
that reciprocal as a Fraction and assert every grid member
is rational before calculation. Discard the incomplete first
producer file from comparison and keep it in the run log.
No change to the independent implementation, acceptance
rule, test inputs or predictions.
