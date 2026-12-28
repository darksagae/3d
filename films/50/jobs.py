"""python3 films/NN/jobs.py : writes jobs.txt (step 2, film settings) from CLIPS. python3 films/NN/jobs.py review [CLIP..] : small contact sheets in review/"""
import os,sys,subprocess,glob
H=os.path.dirname(os.path.abspath(__file__)); N=os.path.basename(H); R=os.path.dirname(os.path.dirname(H)); ns={}; exec(open(H+'/clips.py').read(),ns); C=ns['CLIPS']; M=ns['MORE']
if len(sys.argv)<2 or sys.argv[1]=='more':
    MR=len(sys.argv)>1; C=M if MR else C
    o=[f'cd "$(git rev-parse --show-toplevel)" && mkdir -p films/{N}/render/{d} && {e+" " if e else ""}python3 tools/scene.py {N} {s} {",".join(map(str,range(0,c,2)))} films/{N}/render/{d}/f%04d.jpg 24 720 1280' for d,(s,e,c) in C.items()]
    open(H+('/jobs_more.txt' if MR else '/jobs.txt'),'w').write('\n'.join(o)+'\n'); print(len(o),'clips',sum(len(range(0,c,2)) for _,_,c in C.values()),'pictures')
else:
    C={**C,**M}
    import cv2,numpy as np; os.makedirs(H+'/review',exist_ok=True)
    for d in sys.argv[2:] or C:
        s,e,c=C[d]; fr=[int(q) for q in np.linspace(0,c-1,8)]; T=f'/tmp/rv/{N}/{d}'; subprocess.run(['rm','-rf',T]); env=dict(os.environ); env.update([e.split('=')] if e else [])
        subprocess.run(['python3',R+'/tools/scene.py',N,s,','.join(map(str,fr)),T+'/f%04d.jpg','16','300','533'],env=env,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL); L=[cv2.imread(f) for f in sorted(glob.glob(T+'/f*.jpg'))]
        assert len(L)==8,d; im=np.vstack([np.hstack(L[:4]),np.hstack(L[4:])]); cv2.imwrite(f'{H}/review/{d}.jpg',im,[1,88]); print(d,fr,os.path.getsize(f'{H}/review/{d}.jpg')//1024,'KB',flush=True)
