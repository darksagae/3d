import sys; sys.argv=['comp.py','none']; exec(open('/home/claude/real/hf/compw.py').read().split("if __name__=='__main__':")[0])

from collections import Counter
bad=0
for (t0,t1,sh,nm,*_) in LAB:
    if t1<=t0: continue
    for w in (0,1):
        t=(t0+t1)/2; W,H=(1920,1080) if w else (1080,1920); im=compose(t,w).astype(int); b=frame(t,w)[0].astype(int); d=np.abs(im-b).max(2); e=max(d[:,:6].max(),d[:,-6:].max(),d[:6].max(),d[-6:].max()); bad+=e>60
        if e>60: print('EDGE',nm,w,e)
        if nm=='Chordae tendineae' and w: cv2.imwrite('/tmp/c.jpg',im.astype(np.uint8))
print('labels touching the edge:',bad)