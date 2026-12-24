"""python3 tools/film.py FILM test t1,t2,.. | full     joins frames + voice + labels + captions + music (needs films/FILM/edit.py, voice/, d.json)"""
import sys,os,math,subprocess,io,tarfile,re,json,glob,numpy as np,cv2,cairo; from collections import OrderedDict
sys.path.insert(0,'/home/claude/series'); import engine as E
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); FILM=sys.argv[1]; H=f'{ROOT}/films/{FILM}/'; ns={}; exec(open(H+'script.py').read(),ns); L=ns['L']; exec(open(H+'edit.py').read(),ns); SEG,LABELS,CLIPS,TITLE,SUB,CREDIT,SRC=[ns[k] for k in('SEG','LABELS','CLIPS','TITLE','SUB','CREDIT','SRC')]
SR=44100; W,HH=1080,1920; FPS=24; A=[np.load(H+f'voice/{i:02d}.npy') for i in range(len(L))]; GAP=ns.get('GAP',{}); brk={s[0] for s in SEG}; tl=[]; t=1.4
for i,(s,v,tx) in enumerate(L):
    d=len(A[i])/SR; t+=.45 if i in brk and i else 0; tl.append(dict(start=t,dur=d,text=tx,spk=v,x=A[i],sr=SR)); t+=d+GAP.get(i,.6)
TOT=t+2.2; B=lambda i:0 if i==0 else (TOT if i>=len(L) else tl[i]['start']-.3 if i==int(i) else tl[int(i)]['start']+(i-int(i))*tl[int(i)]['dur']); T=[(B(s[0]),B(s[1]),*s[2:]) for s in SEG]; XF=.55
FR={}
def load(clip):   # frames from the packs the agents pushed; later sources win
    d={}
    for br,name in SRC[clip]:
        if br=='dir':   # square transparent frames on this machine (heart film), with the added artery on top
            for p in sorted(glob.glob(name+'/f*.png')):
                k=int(re.search(r'f(\d+)',p)[1]); q=cv2.imread(p,-1).astype(np.float32); a=q[...,3:]/255; q=q[...,:3]*a; lf=os.path.join(os.path.dirname(name),'lad',os.path.basename(name),os.path.basename(p))
                if os.path.exists(lf): l=cv2.imread(lf,-1).astype(np.float32); b=l[...,3:]/255; q=l[...,:3]*b+q*(1-b); a=b+a*(1-b)
                q=cv2.medianBlur(np.clip(q,0,255).astype(np.uint8),3); s_,ty=(720/q.shape[1]*1.12,.455) if 'ext' in name else (720/q.shape[1]*1.5,.46); M=np.float32([[s_,0,360-q.shape[1]*s_/2],[0,s_,1280*ty-q.shape[0]*s_/2]]); q=cv2.warpAffine(q,M,(720,1280),flags=cv2.INTER_AREA).astype(np.float32); a=cv2.warpAffine(a[...,0],M,(720,1280))[...,None]
                if 'cor' in name: e=np.clip((q.shape[0]*0+a*1),0,1); a=e
                q=np.clip(q+np.array([20,14,32],np.float32)*(1-a),0,255).astype(np.uint8); d[k]=cv2.imencode('.jpg',q,[1,95])[1].tobytes()
            continue
        for p in subprocess.run(['git','-C',ROOT,'ls-tree','-r','--name-only',br],capture_output=True,text=True).stdout.split('\n'):
            if re.fullmatch(rf'films/\d+/frames_packed/{name}_\d+\.tar',p) and (p.split('/')[1]==FILM or name in ns.get('OTHER',())):
                t_=tarfile.open(fileobj=io.BytesIO(subprocess.run(['git','-C',ROOT,'show',f'{br}:{p}'],capture_output=True).stdout))
                for m in t_.getmembers():
                    if m.isfile(): d[int(re.search(r'(\d+)\.',m.name)[1])]=t_.extractfile(m).read()
    return d
C=OrderedDict()
def lru(k,fn,n=90):
    if k in C: C.move_to_end(k); return C[k]
    v=fn(); C[k]=v
    while len(C)>n: C.popitem(last=False)
    return v
def pic(c,k):
    if c not in FR:
        FR[c]=load(c)
        for _ in range(80):   # a scene that an agent is still sending: look again every 30 s
            if FR[c]: break
            import time; time.sleep(30); subprocess.run(['git','-C',ROOT,'fetch','-q']); FR[c]=load(c)
        for o in [q for q in FR if q!=c][:-3]: del FR[o]
    def f():
        im=cv2.imdecode(np.frombuffer(FR[c][k],np.uint8),-1)
        if im.shape[2]==4: a=im[...,3:].astype(np.float32)/255; im=(im[...,:3]*a+np.array([20,14,32],np.float32)*(1-a)).astype(np.uint8)
        return im
    return lru((c,k),f)
dis=cv2.DISOpticalFlow_create(cv2.DISOPTICAL_FLOW_PRESET_MEDIUM); X_,Y_=np.meshgrid(np.arange(720,dtype=np.float32),np.arange(1280,dtype=np.float32))
def flow(c,a,b):
    def f(): g=[cv2.cvtColor(cv2.resize(pic(c,k),(360,640),interpolation=cv2.INTER_AREA),cv2.COLOR_BGR2GRAY) for k in (a,b)]; return [cv2.resize(x,(720,1280))*2 for x in (dis.calc(g[0],g[1],None),dis.calc(g[1],g[0],None))]
    return lru(('fl',c,a,b),f)
def at(c,f,loop):
    K=list(CLIPS[c][2]); st=K[1]-K[0]; n=K[-1]+st
    if loop: f%=n
    else: f=min(max(f,K[0]),K[-1])
    i=min(int((f-K[0])//st),len(K)-1); a=K[i]; u=(f-a)/st; b=K[0] if (i+1>=len(K) and loop) else K[min(i+1,len(K)-1)]
    if a==b or u<.04: return pic(c,a)
    if u>.96: return pic(c,b)
    p,q=flow(c,a,b); return cv2.addWeighted(cv2.remap(pic(c,a),X_-p[...,0]*u,Y_-p[...,1]*u,cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE),1-u,cv2.remap(pic(c,b),X_-q[...,0]*(1-u),Y_-q[...,1]*(1-u),cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE),u,0)
def lt(x): i=min(int(x+1e-9),len(L)-1); return tl[i]['start']+(x-i)*tl[i]['dur']/.95*1. if x-i>0 else (tl[i]['start']-.2)
def sframe(e,t):
    if e[3] in('lmap','beat'): k=e[4] if e[3]=='lmap' else e[4][1]; return float(np.interp(t,[lt(q[0]) for q in k],[q[1] for q in k]))
    if e[3]=='lr': v,a,n=e[4]; return a+((t-e[0])*v)%n
    t0,t1,c,m,x=e[:5]; return (t-t0)*x if m=='loop' else float(np.interp((t-t0)/(t1-t0),[q[0] for q in x],[q[1] for q in x]))
def shot(e,t):
    f=sframe(e,t)
    if e[3]=='beat':   # heart keeps beating while the injury (f) moves on: mix the two rendered beats around it
        ph=((t-e[0])*e[4][0])%40; j=math.floor((f-ph)/40); f1,f2=[min(4,max(0,q))*40+ph for q in (j,j+1)]; u=min(max((f-(j*40+ph))/40,0),1); n=199.; im=cv2.addWeighted(at(e[2],min(f1,n),False),1-u,at(e[2],min(f2,n),False),u,0); f=min(f1,n)*(1-u)+min(f2,n)*u if 0 else (min(f1,n) if u<.5 else min(f2,n))
    elif e[3]=='lr': v,a,n=e[4]; st=CLIPS[e[2]][2][1]-CLIPS[e[2]][2][0]; im=at(e[2],f,False) if f<=a+n-st else (lambda w:cv2.addWeighted(at(e[2],a+n-st,False),1-w,at(e[2],a,False),w,0))((f-(a+n-st))/st)
    else: im=at(e[2],f,e[3]=='loop')
    im=im; z=e[5] if len(e)>5 else ((1.0,.5,.5),(1.05,.5,.5)); u=(t-e[0])/(e[1]-e[0]); u=u*u*(3-2*u); k,x,y=[a+(b-a)*u for a,b in zip(*z)]; s=1.5*k; tx=min(0,max(W-720*s,W/2-x*720*s)); ty=min(0,max(HH-1280*s,HH/2-y*1280*s)); return cv2.warpAffine(im,np.float32([[s,0,tx],[0,s,ty]]),(W,HH),flags=cv2.INTER_CUBIC),(s,tx,ty,f)
_y,_x=np.mgrid[0:HH,0:W].astype(np.float32); VG=np.clip(1.06-.42*(((_x-W/2)/(W*.75))**2+((_y-HH*.46)/(HH*.62))**2),0.35,1)[...,None]; BOT=np.clip((_y-1440)/240,0,1)[...,None]*.55; VG=(np.minimum(VG,1)*(1-BOT)*256).astype(np.uint16)
ANC={c:json.load(open(H+f'anch_{c}.json')) for c in CLIPS if os.path.exists(H+f'anch_{c}.json')}
def pill(c,s,x,y,sz,al,a,col=(1,.97,.94)):
    E.font(c,sz,True); w=c.text_extents(s).x_advance; bx=x-w/2 if al=='c' else x if al=='l' else x-w; E.rrect(c,bx-15,y-sz*.95,w+30,sz*1.42,13); c.set_source_rgba(.05,.02,.03,.62*a); c.fill(); E.text(c,bx,y+sz*.12,s,sz,col,True,'l',a); return bx,w
CAP=[]
for e in tl:   # captions: short pieces in step with the voice
    P=[]
    for q in re.split(r'(?<=[.!?])\s+',e['text']):
        cl=re.split(r'(?<=,)\s+',q); o=['']
        for x in cl:
            if o[-1] and len(o[-1])+len(x)>66: o.append(x)
            else: o[-1]=(o[-1]+' '+x).strip()
        for x in o:
            w=x.split(); n=-(-len(x)//74); k=-(-len(w)//n); P+=[' '.join(w[z:z+k]) for z in range(0,len(w),k)]
    n=sum(len(p)+6 for p in P); a=e['start']
    for p in P: b=a+e['dur']*(len(p)+6)/n; CAP.append((a,b,p,e['spk'])); a=b
def wrap(c,s,sz,mx):
    E.font(c,sz,True); o=['']
    for w in s.split():
        if c.text_extents((o[-1]+' '+w).strip()).x_advance>mx: o.append(w)
        else: o[-1]=(o[-1]+' '+w).strip()
    return o
def ov(sf,t,i,g):
    c=cairo.Context(sf); s,tx,ty,f=g; e=T[i]
    if t<6.5: a=min(1,t/.8,(6.5-t)/.8); E.text(c,64,170,TITLE,66,E.WHITE,True,'l',a); E.text(c,64,228,SUB,34,(1,.82,.78),False,'l',a)
    for (ln,p0,p1,clip,name,_ex,side,yy) in LABELS:
        if clip!=e[2]: continue
        d=tl[ln]; t0,t1=d['start']+p0*d['dur'],d['start']+p1*d['dur']
        if not (t0<=t<=t1 and e[0]<=t<e[1]): continue
        an=ANC[clip]; fr=np.array(an['frames'],float); uv=np.array(an['uv'][name]); f_=f
        if e[3]=='loop': n=fr[-1]+fr[1]-fr[0]; f_=f%n; fr=np.r_[fr,n]; uv=np.vstack([uv,uv[:1]])
        u,v=[np.interp(f_,fr,uv[:,k]) for k in (0,1)]; ax_,ay=tx+u*720*s,ty+v*1280*s; a=max(0,min(1,(t-t0)/.35,(t1-t)/.35)); y=yy*HH; sz=38; E.font(c,sz,True); w=c.text_extents(name).x_advance; x=44 if side=='l' else W-44 if side=='r' else W/2; al={'l':'l','r':'r','c':'c'}[side]; cx=x+w/2 if al=='l' else x-w/2 if al=='r' else x
        if not (0<ax_<W and 0<ay<1560): a=0
        ey=y+18 if ay>y else y-50; c.set_source_rgba(1,.95,.9,.9*a); c.set_line_width(3.2); c.move_to(min(max(ax_,cx-w/2),cx+w/2) if abs(ay-y)>90 else cx,ey); c.line_to(ax_,ay); c.stroke(); c.arc(ax_,ay,8,0,6.3); c.fill(); pill(c,name,x,y,sz,al,a)
    for a0,b0,q,sp in CAP:
        if a0<=t<b0+.12:
            Ls=wrap(c,q,46,940); y=1640-(len(Ls)-1)*30
            for l in Ls: E.text(c,W/2+2,y+2,l,46,(0,0,0),True,'c',.8); E.text(c,W/2,y,l,46,(1,.96,.86) if sp=='F' else (.86,.95,1),True,'c',1); y+=62
            break
    if t>TOT-5.5: a=min(1,(t-TOT+5.5)/.6,(TOT-t)/.9); [E.text(c,W/2,1800+30*j,l,23,(.88,.76,.74),False,'c',a) for j,l in enumerate(CREDIT)]
def compose(t):
    i=max(j for j in range(len(T)) if t>=T[j][0]); im,g=shot(T[i],t); a=(t-T[i][0])/XF
    if i and a<1: im=cv2.addWeighted(im,a,shot(T[i-1],T[i][0]-1e-3)[0],1-a,0)
    im=((im.astype(np.uint16)*VG)>>8).astype(np.uint8); s=cairo.ImageSurface(cairo.FORMAT_RGB24,W,HH); buf=np.ndarray((HH,W,4),np.uint8,s.get_data()); buf[...,:3]=im; s.mark_dirty(); E.W=W; ov(s,t,i,g); s.flush(); o=buf[...,:3].copy(); k=min(1,t/.7,(TOT-t)/1.2); return o if k>=1 else (o*max(k,0)).astype(np.uint8)
if __name__=='__main__':
    print('TOTAL',round(TOT/60,2),'min',[(e[2],round(e[0],1)) for e in T],flush=True)
    if sys.argv[2]=='test':
        q=[float(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else [tl[l[0]]['start']+tl[l[0]]['dur']*(l[1]+l[2])/2 for l in LABELS]; R=[]
        for x in q:
            try: R.append(cv2.resize(compose(x),(288,512),interpolation=cv2.INTER_AREA))
            except KeyError as er: print('missing picture at',round(x,1),er); R.append(np.zeros((512,288,3),np.uint8))
        n=8; R+=[R[0]*0]*((-len(R))%n); cv2.imwrite('/tmp/t.jpg',np.vstack([np.hstack(R[i:i+n]) for i in range(0,len(R),n)])); sys.exit()
    o=H+'out/'; os.makedirs(o,exist_ok=True); E.mix_audio(tl,TOT+.3,o+'a.wav'); N=sys.argv[3]; F=subprocess.Popen(f'ffmpeg -y -v error -f rawvideo -pix_fmt bgr24 -s {W}x{HH} -r {FPS} -i - -i {o}a.wav -map 0:v -map 1:a -c:v libx264 -preset veryfast -crf 22 -pix_fmt yuv420p -c:a aac -b:a 160k -t {TOT:.2f} -movflags +faststart'.split()+[o+N+'.tmp.mp4'],stdin=subprocess.PIPE)
    for n in range(int(TOT*FPS)):
        F.stdin.write(compose(n/FPS).tobytes())
        if n%720==0: print(n//FPS,'s',flush=True)
    F.stdin.close(); assert F.wait()==0; os.rename(o+N+'.tmp.mp4',o+N+'.mp4'); fm=lambda s:'%02d:%02d:%02d,%03d'%(s//3600,s%3600//60,s%60,(s-int(s))*1000); open(o+N+'.srt','w').write('\n'.join(f'{k+1}\n{fm(a)} --> {fm(b)}\n{q}\n' for k,(a,b,q,_) in enumerate(CAP))); print('DONE',flush=True)
