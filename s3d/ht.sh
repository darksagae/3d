# ht.sh "shot frame".. ; composites on dark background
rm -f /tmp/ht_*.png; i=10; cd /home/claude/s3d
for a in "$@"; do set -- $a; python3 heartfilm.py $1 $2 /tmp/ht_$i"_%d.png" ${S:-6} ${Z:-480} 2>&1 | grep -E "TIME|Err|line"; i=$((i+1)); done
python3 -c "
import cv2,glob,numpy as np
o=[]
for f in sorted(glob.glob('/tmp/ht_*.png')): q=cv2.imread(f,-1).astype(np.float32); a=q[...,3:]/255; o.append(q[...,:3]*a+np.array([22,14,30.])*(1-a))
cv2.imwrite('/tmp/m.jpg',np.hstack(o))"
