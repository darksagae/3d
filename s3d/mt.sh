# mt.sh "scene frame" ... -> /tmp/m.jpg contact sheet
rm -f /tmp/mt_*.jpg; i=10; cd /home/claude/s3d
for a in "$@"; do set -- $a; python3 mol.py $1 $2 /tmp/mt_$i"_%d.jpg" ${S:-8} 360 2>&1 | grep -E "TIME|Err|line"; i=$((i+1)); done
python3 -c "
import cv2,glob,numpy as np
cv2.imwrite('/tmp/m.jpg',np.hstack([cv2.imread(f) for f in sorted(glob.glob('/tmp/mt_*.jpg'))]))"
