#!/bin/sh
# usage: run-finer.sh CERTIFY MOMENTS   (from this directory; at most two threads, nice 19)
nice -n 19 $1 volumes cells-eps2-1-3-finer.txt 1 3 16384 4096 > output-volumes-finer.txt
nice -n 19 $2 finite cells-eps2-1-3-finer.txt >> output-volumes-finer.txt
