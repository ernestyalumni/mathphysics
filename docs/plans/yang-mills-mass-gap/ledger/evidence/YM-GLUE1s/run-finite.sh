#!/bin/sh
# usage: run-finite.sh CERTIFY MOMENTS   (from this directory; at most two threads, nice 19)
nice -n 19 $1 volumes cells-eps2-1-3-fine.txt 1 3 16384 4096 > output-volumes.txt
nice -n 19 $2 finite cells-eps2-1-3-fine.txt >> output-volumes.txt
