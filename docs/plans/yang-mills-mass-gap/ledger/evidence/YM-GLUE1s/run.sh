#!/bin/sh
# usage: run.sh CERTIFY MOMENTS   (from this directory; one process at a time, at most two threads, nice 19)
C=$1; M=$2; n="nice -n 19"
{
$n $C selftest
$n $C green 11949 5000 16384 16384
$n $C green 229 100 16384 16384
echo "--- negative control: below the root of J = 1/4 (2.28641)"
$n $C green 228 100 16384 16384
echo "--- inequality (1), rate (1/2) log 3"
$n $C check cells-eps2-1-3.txt 1 3 32768 16384
echo "--- inequality (1), exp(-2 theta0) = .345"
$n $C check cells-eps2-345-1000.txt 345 1000 32768 16384
echo "--- negative control: the first list at exp(-2 theta0) = .36"
$n $C check cells-eps2-1-3.txt 36 100 32768 16384
echo "--- negative control: one cell removed"
sed '$d' cells-eps2-1-3.txt > /tmp/ym_glue1s_short.txt
$n $C check /tmp/ym_glue1s_short.txt 1 3 16384 8192
echo "--- point values for comparison with the brute-force quadrature"
$n $C point 550 550 375 400 125 32768 16384
$n $C point 0 0 1000 0 0 32768 16384
$n $C point 800 300 500 500 100 32768 16384
$n $C point 650 650 300 400 300 32768 16384
} > output-certify.txt
$n $M dual > output-dual.txt
$n $M exact > output-exact.txt
{
$n $M mc 4 4 2.3898 200 1000 2 11
$n $M mc 6 6 2.3898 300 600 2 12
$n $M mc 8 8 2.3898 300 400 2 13
$n $M mc 5 5 2.3898 300 600 2 14
$n $M mc 3 4 2.3898 200 1000 2 15
$n $M mc 6 6 1.2 200 600 2 16
$n $M mc 6 6 6.0 300 600 2 17
} > output-mc.txt
