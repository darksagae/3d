"""Heart film compositor. python3 comp.py test t1,t2.. | full"""
import sys,os,subprocess,glob,math,numpy as np,cv2,cairo
from collections import OrderedDict
sys.path.insert(0,'/home/claude/series'); sys.path.insert(0,'/home/claude/real/hf'); import engine as E; from say import L
P='/home/claude/real/hf/'; SR=44100
A=[np.load(P+f'{i:02d}.npy') for i in range(len(L))]
GAP={5:2.6,24:.9,29:1.4,34:.9}; tl=[]; t=1.2
for i,(s,v,tx) in enumerate(L):
    d=len(A[i])/SR
    if i and L[i-1][0]!=s: t+=.35
    tl.append(dict(start=t,dur=d,text=tx,spk=v,x=A[i],sr=SR)); t+=d+GAP.get(i,.6)
TOT=t+2.0; st=lambda i:tl[i]['start']; en=lambda i:tl[i]['start']+tl[i]['dur']; B=lambda i:st(i)-.3
# timeline: (t0,t1,shot,mode,args)  loop: beats per second; map: time->frame knots
T=[(0,B(3),'ext','loop',1.2),(B(3),B(5)+.2,'orbit','map',[(B(3),0),(B(5)+.2,238)]),(B(5)+.2,B(6),'open','map',[(B(5)+.5,0),(B(6),48)]),
(B(6),B(10),'four','loop',.55),(B(10),B(14),'right','loop',.42),(B(14),B(16),'glass','loop',.6),(B(16),B(19),'left','loop',.42),(B(19),B(22),'aov','loop',.6),
(B(22),B(23),'cor','map',[(B(22),0),(B(23),118)]),(B(23),B(24),'left','loop',.6),(B(24),B(25),'cor','map',[(B(24),118),(B(25),0)]),
(B(25),B(30),'cond','map',[(st(25)+3,0),(en(25),5),(st(26),6),(en(26),14),(st(27)+1,16),(en(27),22),(st(28),23),(st(28)+3,28),(st(28)+6.5,34),(en(28),44),(st(29),45),(en(29),71)]),
(B(30),B(32),'fourflow','phase',[(st(30),-.35),(st(31),.0),(st(31)+4,.19),(st(31)+6.5,.235),(en(31),.255)]),(B(32),B(33),'glass','phase',[(B(32),.255),(st(32)+3.5,.275),(en(32),.52)]),
(B(33),B(34),'fourflow','phase',[(B(33),.52),(st(33)+5,.61),(en(33),.98)]),(B(34),B(35),'glass','loop',.6),(B(35),st(35)+5.8,'four','loop',1.2),(st(35)+5.8,TOT,'glass','loop',1.2)]
XF=.5
def dims(s): return cv2.imread(P+f'{s}/f0000.png',-1).shape[:2]
C=OrderedDict()
def lru(k,fn,n=70):
    if k in C: C.move_to_end(k); return C[k]
    v=fn(); C[k]=v
    while len(C)>n: C.popitem(last=False)
    return v
def rgba0(): return lru(('cond',0),lambda:rgba('cond',0)) if ('cond',0) in C else rgba('cond',0)
def rgba(s,k):
    def ld():
        q=cv2.imread(P+f'{s}/f{k:04d}.png',-1); a=q[...,3:].astype(np.uint16); q[...,:3]=(q[...,:3]*a//255).astype(np.uint8)
        lf=P+f'lad/{s}/f{k:04d}.png'
        if os.path.exists(lf):
            l=cv2.imread(lf,-1).astype(np.uint16); la_=l[...,3:]; l[...,:3]=l[...,:3]*la_//255; q=(l+q.astype(np.uint16)*(255-la_)//255).clip(0,255).astype(np.uint8)
        if s in('cond','glass','glass4','ext','orbit'): q=cv2.medianBlur(q,3)
        if s in('cond','glass','glass4'): q=cv2.addWeighted(q,.45,cv2.bilateralFilter(q[...,:3].copy(),5,38,3) if 0 else cv2.medianBlur(q,5),.55,0)
        if s=='cond' and k>0:
            z=rgba0(); d=np.clip(q[...,:3].astype(np.float32)-z[...,:3]-6,0,255); g__=d.max(2); d=np.stack([g__*.22,g__*.66,g__],-1); d=cv2.GaussianBlur(cv2.resize(d,(216,216),interpolation=cv2.INTER_AREA),(0,0),3); d=cv2.resize(d,(864,864)); q[...,:3]=np.clip(q[...,:3]+d*1.25,0,255).astype(np.uint8)
        return q
    return lru((s,k),ld)
dis=cv2.DISOpticalFlow_create(cv2.DISOPTICAL_FLOW_PRESET_MEDIUM); FK={'orbit':2,'cor':2}; FN={'orbit':240,'cor':118,'open':48,'cond':71}
def at(s,f,cyc):
    st_=FK.get(s,1); f=round(f*4)/4
    if s=='glass' and abs(f-round(f))>.1 and os.path.exists(P+f'glass4/f{int(round(f*4)):04d}.png'): return rgba('glass4',int(round(f*4)))
    a=int(f//st_)*st_; b=a+st_; u=(f-a)/st_
    if cyc: n=cyc; a%=n; b%=n
    else: b=min(b,FN[s]-(st_ if s=='orbit' else 0)); a=min(a,b)
    if u<.05 or a==b: return rgba(s,a)
    if u>.95: return rgba(s,b)
    def mk():
        I,J=rgba(s,a),rgba(s,b); g=[cv2.cvtColor(cv2.resize(x[...,:3],None,fx=.5,fy=.5,interpolation=cv2.INTER_AREA),cv2.COLOR_BGR2GRAY) for x in (I,J)]; h,w=I.shape[:2]; p,q=[cv2.resize(x,(w,h))*2 for x in (dis.calc(g[0],g[1],None),dis.calc(g[1],g[0],None))]; X,Y=np.meshgrid(np.arange(w,dtype=np.float32),np.arange(h,dtype=np.float32))
        return cv2.addWeighted(cv2.remap(I,X-p[...,0]*u,Y-p[...,1]*u,cv2.INTER_LINEAR),1-u,cv2.remap(J,X-q[...,0]*(1-u),Y-q[...,1]*(1-u),cv2.INTER_LINEAR),u,0)
    return lru((s,a,b,u),mk)
def src(e,t):
    global LF
    t0,t1,s,m,x=e
    if m=='loop': LF=((t-t0)*x*40)%40
    else: LF=float(np.interp(t,[q[0] for q in x],[q[1] for q in x])); LF=(LF%1)*40 if m=='phase' else LF
    if m=='loop': return at(s,((t-t0)*x*40)%40,40),((t-t0)*x)%1
    f=float(np.interp(t,[q[0] for q in x],[q[1] for q in x]))
    if m=='phase': return at(s,(f%1)*40,40),f%1
    return at(s,f,0),(f%20)/20 if s=='orbit' else None
FE={}
def feather(s,h,w):
    if (h,w) not in FE:
        r=lambda n,k:np.clip(np.minimum(np.arange(n)+.5,n-np.arange(n)-.5)/k,0,1); sm=lambda x:x*x*(3-2*x); FE[(h,w)]=(sm(r(h,150))[:,None]*sm(r(w,60))[None]).astype(np.float32)
    return FE[(h,w)]
CLOSE={'right','left','cor','aov','open'}
def bgd(W,H):
    y,x=np.mgrid[0:H,0:W].astype(np.float32); r=np.sqrt(((x-W/2)/(W*.75))**2+((y-H*.47)/(H*.62))**2); k=np.clip(1-r,0,1)[...,None]**1.3; b=np.array([9,6,10],np.float32)+k*np.array([44,25,44],np.float32); b+=np.random.default_rng(1).normal(0,.8,b.shape); return b
BG={0:bgd(1080,1920),1:bgd(1920,1080)}; GEO={}
def geo(s,w): # scale + centre of the square inside the canvas
    if w: return {'open':1.25,'right':1.5,'left':1.5,'cor':1.75,'aov':1.3}.get(s,1.25),960,540
    return {'open':1.36,'glass':1.34,'ext':1.34,'orbit':1.34,'cond':1.34}.get(s,1.27 if s in CLOSE else 1.36),540,915
def shot(e,t,w):
    im,ph=src(e,t); s=e[2]; h,wd=im.shape[:2]; k,cx,cy=geo(s,w); u=(t-e[0])/(e[1]-e[0]); k*=1+.05*u if s not in('orbit','open') else 1; W,H=(1920,1080) if w else (1080,1920)
    if s in CLOSE: 
        f=feather(s,h,wd)[...,None]; im=(im*f).astype(np.uint8)
    M=np.float32([[k,0,cx-k*wd/2],[0,k,cy-k*h/2]]); o=cv2.warpAffine(im,M,(W,H),flags=cv2.INTER_CUBIC); return o,(k,cx,cy,ph,LF)
def frame(t,w):
    i=max(j for j in range(len(T)) if t>=T[j][0]); o,g=shot(T[i],t,w); a=(t-T[i][0])/XF
    if i and a<1 and T[i][2]!='open' and not (T[i][2]=='four' and T[i-1][2]=='open' and 0): p,_=shot(T[i-1],T[i][0]-1e-3,w); o=cv2.addWeighted(o,a,p,1-a,0)
    al=o[...,3:].astype(np.float32)/255; return np.clip(o[...,:3]+BG[w]*(1-al),0,255).astype(np.uint8),i,g
import json; ANC={os.path.basename(f)[5:-5]:json.load(open(f)) for f in glob.glob(P+'anch_*.json')}; m_loop=lambda e:e[3] in('loop','phase')
exec(open(P+'labels.py').read())
g_=lambda p,c,w,h:h*math.exp(-((p-c)/w)**2)
ecg=lambda p:(lambda p:g_(p,.06,.028,.14)-g_(p,.172,.008,.12)+g_(p,.19,.010,1)-g_(p,.210,.010,.26)+g_(p,.46,.05,.26))(p%1)
def ecgstrip(c,x0,y0,w,ph,a,amp=110):
    c.set_line_width(4.5); c.set_source_rgba(.47,.95,.62,.95*a); n=int(w); k=.0
    for x in range(0,n,2):
        p=x/n
        if p>ph: break
        y=y0-amp*ecg(p); c.line_to(x0+x,y) if x else c.move_to(x0,y)
    c.stroke(); E.glow(c,x0+ph*w,y0-amp*ecg(ph),9,(.7,1,.8),a)
    for nm,p,dy in (('P',.06,-34),('QRS',.19,-126),('T',.46,-48)):
        if ph>p: E.text(c,x0+p*w,y0+dy,nm,30,(.8,1,.86),True,'c',a)
def txt(c,s,x,y,sz,al,a,col=(1,.97,.94)):
    E.font(c,sz,True); w=c.text_extents(s).x_advance; bx=x-w/2 if al=='c' else x if al=='l' else x-w; E.rrect(c,bx-14,y-sz*.95,w+28,sz*1.42,12); c.set_source_rgba(.05,.02,.03,.55*a); c.fill(); E.text(c,bx,y+sz*.12,s,sz,col,True,'l',a); return bx,w
def ov(surf,t,w,i,g):
    c=cairo.Context(surf); W,H=surf.get_width(),surf.get_height(); k,cx,cy,ph,LFR=g; s=T[i][2]; X=lambda u:cx+(u-.5)*864*k; Y=lambda v:cy+(v-.5)*864*k
    if t<7: a=min(1,t/.8,(7-t)/.8); E.text(c,70 if not w else 90,150,'The heart: one beat',62,E.WHITE,True,'l',a); E.text(c,70 if not w else 90,206,'built on real human anatomy',34,(1,.82,.78),False,'l',a)
    for (t0,t1,sh,name,u,v,side,ty) in LAB:
        if sh!=s or not t0<=t<=t1: continue
        an=ANC[sh][name]; fr=np.array(an['frames'],float); uv=np.array(an['uv'])
        if m_loop(T[i]): fr=np.r_[fr,40.]; uv=np.vstack([uv,uv[:1]])
        assert sh in('cond','ext','glass','aov') or fr[0]-.01<=LFR<=fr[-1]+.01,(sh,name,t,LFR)
        u,v=np.interp(LFR,fr,uv[:,0]),np.interp(LFR,fr,uv[:,1])
        a=max(0,min(1,(t-t0)/.35,(t1-t)/.35)); ax_,ay=X(u),Y(v); sz=36
        if w: lx=cx-864*k/2*.98 if side=='l' else cx+864*k/2*.98; lx=max(330,lx) if side=='l' else min(1590,lx); tx=lx; al='r' if side=='l' else 'l'
        else: tx=34 if side=='l' else W-34; al='l' if side=='l' else 'r'
        if w and side=='r': E.font(c,sz,True); tx=min(tx,W-40-c.text_extents(name).x_advance)
        y=Y(ty) if not w else min(1000,max(80,Y(ty)-(60 if ty>.9 else 0))); E.font(c,sz,True); wd=c.text_extents(name).x_advance; ex=(tx+wd/2) if al=='l' else (tx-wd/2); ey=y+(16 if ay>y else -46)
        if w: ex,ey=(tx+16 if al=='r' else tx-16),y-12
        elif abs(ay-y)<50: ex=(tx+wd+16 if al=='l' else tx-wd-16) if not w else (tx-(16 if al=='l' else -16)); ey=y-12
        c.set_source_rgba(1,.95,.9,.85*a); c.set_line_width(3); c.move_to(ex,ey); c.line_to(ax_,ay); c.stroke(); c.arc(ax_,ay,7,0,6.3); c.fill(); txt(c,name,tx,y,sz,al,a)
    if s=='cond' or B(30)<=t<B(35):
        if s=='cond': f=float(np.interp(t,[q[0] for q in T[i][4]],[q[1] for q in T[i][4]])); ms=float(np.interp(f,[0,5,9,14,22,30,36,48,60,71],[-40,0,40,95,135,158,185,235,420,820])); p=max(0,ms)/833
        else: p=ph or 0
        a=min(1,(t-T[i][0])/.5) if s=='cond' else 1; ecgstrip(c,(90 if not w else 1430),(1740 if not w else 900),(900 if not w else 440),p,a)
    for t0,t1,m in PHASES:
        if t0<=t<=t1: a=max(0,min(1,(t-t0)/.35,(t1-t)/.35)); txt(c,m,W/2 if not w else 1600,1565 if not w else 700,42 if not w else 34,'c',a,E.YEL)
    if t>TOT-6: a=min(1,(t-TOT+6)/.6,(TOT-t)/1.); E.text(c,W/2,H-54,'Heart anatomy: BodyParts3D © DBCLS, CC BY-SA 2.1 JP (modified and animated)',22 if not w else 24,(.85,.72,.7),False,'c',a)
def compose(t,w):
    im,i,g=frame(t,w); h,wd=im.shape[:2]; s=cairo.ImageSurface(cairo.FORMAT_RGB24,wd,h); buf=np.ndarray((h,wd,4),np.uint8,s.get_data()); buf[...,:3]=im; s.mark_dirty(); E.W=wd; ov(s,t,w,i,g); s.flush(); o=buf[...,:3].copy(); k=min(1,t/.7,(TOT-t)/1.2); return o if k>=1 else (o*max(k,0)).astype(np.uint8)
def sounds():
    n=int((TOT+.5)*SR); x=np.zeros(n,np.float32)
    def thump(t0,f,d,g):
        m=int(.35*SR); q=np.arange(m)/SR; y=(np.sin(2*np.pi*f*q*(1-.5*q))+.5*np.sin(2*np.pi*f*1.9*q))*np.exp(-q/d)*np.clip(q/.006,0,1)*g; a=int(t0*SR)
        if 0<a<n-m: x[a:a+m]+=y.astype(np.float32)
    for (t0,t1,s,m,v) in (T[0],T[-2],T[-1]):
        k=0
        while True:
            z=[t0+(k+p)/v for p in (.235,.55)]
            if z[0]>t1-.2: break
            gg=.22 if (t0==0 and z[0]>st(0)) or t0>0 else .5; thump(z[0],52,.07,gg); 
            if z[1]<t1: thump(z[1],70,.05,gg*.75)
            k+=1
    thump(st(31)+6.6,52,.09,.5); thump(st(33)+2.6,70,.06,.42); return x
if __name__=='__main__':
    print('TOTAL',round(TOT,1),[(e[2],round(e[0],1)) for e in T],flush=True)
    if sys.argv[1]=='test':
        R=[]; W_=[]
        for q in sys.argv[2].split(','): R.append(cv2.resize(compose(float(q),0),(360,640),interpolation=cv2.INTER_AREA)); W_.append(cv2.resize(compose(float(q),1),(640,360),interpolation=cv2.INTER_AREA))
        cv2.imwrite('/tmp/t.jpg',np.hstack(R)); cv2.imwrite('/tmp/tw.jpg',np.hstack(W_[:4])); sys.exit()
    from scipy.io import wavfile
    o=P+'out/'; os.makedirs(o,exist_ok=True); E.mix_audio(tl,TOT+.3,o+'a.wav'); r,a=wavfile.read(o+'a.wav'); a=a.astype(np.float32)/(32768 if a.dtype==np.int16 else 1); x=sounds()[:len(a)]; a[:len(x)]+=x[:,None] if a.ndim>1 else x; a*=min(1,.97/np.abs(a).max()); wavfile.write(o+'a.wav',r,(a*32767).astype(np.int16)); N='The heart - one beat, full 3D film'
    F=[subprocess.Popen(f'ffmpeg -y -v error -f rawvideo -pix_fmt bgr24 -s {s} -r 24 -i - -i {o}a.wav -map 0:v -map 1:a -c:v libx264 -preset veryfast -crf 21 -pix_fmt yuv420p -c:a aac -b:a 160k -t {TOT:.2f} -movflags +faststart'.split()+[o+N+x],stdin=subprocess.PIPE) for s,x in (('1080x1920',' (9x16).mp4'),('1920x1080',' (16x9).mp4'))]
    for n in range(int(TOT*24)):
        for q,w in zip(F,(0,1)): q.stdin.write(compose(n/24,w).tobytes())
        if n%480==0: print(n//24,'s',flush=True)
    for q in F: q.stdin.close(); print('ffmpeg',q.wait())
    import re; fm=lambda s:'%02d:%02d:%02d,%03d'%(s//3600,s%3600//60,s%60,(s-int(s))*1000); k=0
    with open(o+N+' (English).srt','w') as g:
        for e in tl:
            pc=re.split(r'(?<=[.!?])\s+',e['text']); n=sum(map(len,pc)); a=e['start']
            for q in pc: b=a+e['dur']*len(q)/n; k+=1; g.write(f'{k}\n{fm(a)} --> {fm(b)}\n{q}\n\n'); a=b
    print('DONE')
