# the real liver. Pill hormones flow in; 0-60 most pass; carbamazepine arrives, the enzymes multiply, the hormones are cut to pieces. 0-179
exec(open(HERE+'/lib.py').read()); q=R3(6); D=organ('gut')['liv']; V,F=D; C0=(V.min(0)+V.max(0))/2; K=1/34.; O_=(V-C0)*K
Bz=empty(); lv=cmesh('liv',O_,F,np.tile(A_([.50,.17,.11]),(len(V),1))*(1+.08*nz(V,.08,3))[:,None],vmat('lv',rough=.36,bump=.16,ns=6,coat=.5,mott=.18)); lv.parent=Bz; Bz.location=(0,1.2,2.0)
Bil(x=(-4.0,4.05),y=(-.9,2.2),top=-1.55,th=.62,h=.20,r=.10)   # inner membrane of the liver cell with its enzymes
e1,e2=F_('cyp',(.76,.34,.16),coat=.35),F_('cyh',(.92,.62,.18),coat=.4); me=beads([[0,0,.34],[-.24,0,.20],[.24,.02,.22],[0,-.05,.62],[-.20,.05,.55],[.22,.05,.56],[0,0,-.02],[0,0,-.30]],[.27,.24,.24,.22,.20,.20,.16,.12],e1)
EN=[(inst(me),x,y,0 if i<3 else 34+4*(i-3)) for i,(x,y) in enumerate(((-2.0,-.7),(.1,-.75),(2.1,-.7),(-1.0,-.35),(1.1,-.4),(-2.6,.4),(.2,.5),(2.8,.45),(-1.5,1.2),(1.6,1.2)))]
import json as _j
MOLS['estradiol']=EE=dict(el=[],p=[],b=[]); hx=lambda cx,cy,r=1.4,a0=30:[[cx+r*math.cos(math.radians(a0+60*i)),0,cy+r*math.sin(math.radians(a0+60*i))] for i in range(6)]
P=hx(-3.64,0)+hx(-1.21,0)+hx(0,2.1)+[[2.4,0,2.8],[3.3,0,1.6],[2.4,0,.7]]; keep=[]
for p in P:
    if all(np.linalg.norm(A_(p)-A_(k))>.6 for k in keep): keep.append(p)
keep+=[[-6.1,0,-1.4]]; EE['p']=keep; EE['el']=['C']*(len(keep)-1)+['O']; EE['b']=[[i,j] for i in range(len(keep)) for j in range(i) if np.linalg.norm(A_(keep[i])-A_(keep[j]))<1.75]
hm=molecule('estradiol',(.36,.72,.80),.085); pc=blob(F_('pcs',(.36,.72,.80),coat=.3),3,.085,3); cb=molecule('carbamazepine',(.66,.40,.84),.10)
HO=[]
for i in range(26): HO.append((inst(hm),[inst(pc) for _ in range(3)],-30+8*i,q.uniform(-.5,.5),q.uniform(0,6,3),i))
CB=[(inst(cb),i,q.uniform(0,6,3)) for i in range(7)]; view=std((.3,-13.2,1.2),(0,0,.15),fs=2.8)
def frame(f):
    a=.35*math.sin(2*np.pi*f/180); Bz.rotation_euler=(0,0,a)
    for o,x,y,t in EN: k=1. if t==0 else ss(f,t+24,t+52); put(o,(x,y,-1.45-1.6*(1-k)),(0,.10*math.sin(f*.12+x),0),s=max(ss(k,0,.35),.01),hide=k<.004)
    for o,pp,t,j,h,i in HO:
        u=(f-t)/64.; cut=(i%6==0) if t+32<74 else (i%6!=0); en=EN[(i%3) if t+32<88 else (i%5)]; tx=(en[1],en[2]-.35,-.62)
        if cut: p=_PI([0,.5,1],A_([[-4.4,-1.2,-.2+j],[tx[0]-.6,tx[1],-.1+.4*j],list(tx)]))(np.clip(u*2,0,1)); w=ss(u,.5,.66); put(o,p,h*(1-ss(u,.35,.5))+A_([.02,.02,.01])*f,s=max(1-w,.01),hide=w>.98 or u<0)
        else: p=_PI([0,.5,1],A_([[-4.4,-1.2,-.2+j],[0,-1.3,.0+.5*j],[4.6,-1.2,-.1+j]]))(np.clip(u,0,1)); w=0; put(o,p,h+A_([.02,.02,.01])*f,s=1,hide=u<0 or u>1)
        for n,b in enumerate(pp): v=(u-.5)/.5; put(b,A_(tx)+A_([(n-1)*.35*min(v*4,1)+3.9*max(v,0)**1.6*(1 if tx[0]>-1 else 1),-.2*n,.25*(n%2)+.5*max(v,0)]),s=ss(u,.5,.66)*(1-ss(v,1.0,1.3))+1e-3,hide=not(cut and 0<=v<=1.35))
    for o,i,h in CB: a_=ss(f,16+4*i,60+4*i); put(o,A_([-4.6+(1.9+.95*i)*a_,-1.0+.25*(i%3),-2.75-.35*(i%4)])+.12*A_([math.sin(f*.05+i),0,math.cos(f*.04+i)]),h+A_([.02,.015,.01])*f)
