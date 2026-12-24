#!/bin/bash
# films/03/test.sh "MODE frames" ... : small test pictures of the heart scenes, joined in /tmp/m.jpg
cd "$(dirname "$0")"; rm -rf /tmp/th; mkdir -p /tmp/th; k=0
for a in "$@"; do set -- $a; k=$((k+1)); MODE=$1 python3 heart.py ${SHOT:-chambers} $2 /tmp/th/$k-$1_%03d.png ${SPP:-6} ${W:-270} ${H:-480} 2>&1 | grep -E "Error|line [0-9]+, in|TIME" | tr '\n' ' '; echo; done
python3 -c "
import cv2,glob,numpy as np
L=[]
for f in sorted(glob.glob('/tmp/th/*.png')): q=cv2.imread(f,-1).astype(float); a=q[...,3:]/255; L.append((q[...,:3]*a+np.array([20,14,32])*(1-a)).astype(np.uint8))
n=${N:-6}; L+=[L[0]*0]*((-len(L))%n); cv2.imwrite('/tmp/m.jpg',np.vstack([np.hstack(L[i:i+n]) for i in range(0,len(L),n)]))"
