"""python3 tools/pack.py FRAMES_DIR OUT_DIR : shrink finished frames (png/jpg, transparency kept) to webp and pack them in parts under 45 MB for git."""
import sys,os,glob,io,tarfile,cv2
src,out=sys.argv[1:3]; os.makedirs(out,exist_ok=True); name=os.path.basename(os.path.normpath(src)); k=0; size=0; t=None; n=0
for f in sorted(glob.glob(src+'/*.png')+glob.glob(src+'/*.jpg')):
    if 'tmp' in os.path.basename(f): continue
    im=cv2.imread(f,cv2.IMREAD_UNCHANGED)
    if im is None: print('BAD FRAME',f); sys.exit(1)
    b=cv2.imencode('.webp',im,[cv2.IMWRITE_WEBP_QUALITY,95])[1].tobytes()
    if t is None or size+len(b)>45e6:
        if t: t.close()
        t=tarfile.open(f'{out}/{name}_{k:02d}.tar','w'); k+=1; size=0
    i=tarfile.TarInfo(os.path.splitext(os.path.basename(f))[0]+'.webp'); i.size=len(b); t.addfile(i,io.BytesIO(b)); size+=len(b)+1024; n+=1
if t: t.close()
print(f'PACKED {n} frames in {k} part(s)')
