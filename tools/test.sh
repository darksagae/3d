#!/bin/bash
# tools/test.sh FILM "scene frames" ... : small test pictures joined in /tmp/m.jpg
F=$1; shift; mkdir -p /tmp/t; rm -f /tmp/t/*
for a in "$@"; do set -- $a; python3 "$(dirname "$0")/scene.py" $F $1 $2 /tmp/t/$1_%03d.jpg ${SPP:-7} ${W:-300} ${H:-533} 2>&1 | grep -E "Error|line [0-9]+, in <mod|TIME" | sed 's/TIME/./' | tr '\n' ' '; echo $1; done
python3 -c "
import cv2,glob,numpy as np
L=[cv2.imread(f) for f in sorted(glob.glob('/tmp/t/*.jpg'))]; n=${N:-7}
L+=[L[0]*0]*((-len(L))%n); cv2.imwrite('/tmp/m.jpg',np.vstack([np.hstack(L[i:i+n]) for i in range(0,len(L),n)]))"
