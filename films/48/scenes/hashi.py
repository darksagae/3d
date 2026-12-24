# the gland as tissue. 0-20 healthy; 20-200 lymphocytes come in, gather in groups, follicles shrink and lose cells one by one, survivors turn pink and large, scar fills the space
exec(open(HERE+'/lib.py').read()); r=R3(9)
FC=[(-1.75,3.55,1.12),(.85,3.75,1.3),(3.15,2.6,1.1),(-2.75,1.35,1.05),(-.25,1.25,1.2),(2.2,.35,1.1),(-1.75,-1.0,1.15),(.65,-1.35,1.1),(3.2,-1.9,1.),(-3.6,-2.6,1.),(-.85,-3.3,1.1),(1.7,-3.5,1.1),(-3.6,4.9,1.),(-.4,5.9,1.),(2.6,5.1,1.1)]
def bg(x,z,d): q=np.column_stack([x,z]); n=nz(q,1.4,3); return np.tile(A_([.60,.26,.26]),(len(x),1))*(1+.10*n)[:,None]
X,Z=np.linspace(-5,5,300),np.linspace(-7.5,7.5,440); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); c0=bg(q[:,0],q[:,1],0); wv=q[:,1]*3.4+1.5*np.sin(q[:,0]*.9)+.9*nz(q,.9,4); fb=.5+.5*np.sin(wv*2.2+.5*nz(q,3,5)); c1=mix((.86,.62,.62),(.95,.82,.78),fb); BG=cmesh('bg',np.column_stack([q[:,0],.55+0*q[:,0],q[:,1]]),grid(300,440),c0,vmat('bgm',rough=.55,bump=.25,ns=3))
FO=[Fol((x,0,z),R,15,seed=30+i,l=4,dep=.5,cut=-.3,ph=.3*i,tag=f'h{i%2}',cy=(.93,.64,.60)) for i,(x,z,R) in enumerate(FC)]
PK=F_('fch0'); PQ=F_('fch1'); base=A_([.93,.64,.60]); hot=A_([.98,.46,.42])
inp=[(n.color_ramp.elements[j],g) for m in (PK,PQ) for n in m.node_tree.nodes if n.type=='VALTORGB' for j,g in ((0,.82),(1,1.))]
DEAD={4:46,6:70,1:84,7:104,3:120,2:132,8:128,9:112,10:96}   # when each follicle starts to die; the others only shrink
cap=F_('cap',(.72,.12,.10),coat=.4)
for p in ([(-4.6,2.5),(-2.9,2.5),(-1.55,2.35),(-.4,2.62),(1.3,2.25),(2.2,1.6),(3.6,1.35),(4.8,1.5)],[(-4.6,-.2),(-3.0,.12),(-1.6,.28),(-.5,-.15),(.7,-.05),(1.1,-.2),(1.9,-1.05),(2.1,-2.2),(3.2,-3.1),(4.8,-3.2)]): p=A_(p); u=np.linspace(0,1,90); from scipy.interpolate import CubicSpline as CS; w=CS(np.linspace(0,1,len(p)),p)(u); tube(np.column_stack([w[:,0],.12+0*u,w[:,1]]),.10,cap,10)
LS=[lymphocyte(.19,60+i,l=3,col=(.42,.50,.74)) for i in range(4)]; ME=[[(o.data,) for o,_ in c.M] for c in LS]; [hide(c.e,True) for c in LS]
def lyc(i): e=empty(); [inst(m[0],par=e) for m in ME[i%4]]; return e
G1,G2=A_([-.45,.95]),A_([1.7,-1.75]); P=[]; q_=R3(3)
for g,R,n in ((G1,1.32,58),(G2,1.12,44),(A_([-2.3,2.35]),.72,18)):
    k=0
    for _ in range(9000):
        if k>=n: break
        a=q_.uniform(0,6.28); d=R*q_.uniform(0,1)**.5; p=g+[d*math.cos(a),d*math.sin(a)]
        if all(np.hypot(*(p-w))>.335 for w in P): P.append(p); k+=1
for _ in range(400):
    p=A_([q_.uniform(-3.2,3.2),q_.uniform(-3.6,5.)])
    if len(P)<150 and all(np.hypot(*(p-w))>.42 for w in P): P.append(p)
LY=[]
for i,p in enumerate(P): s=A_([-5.2 if p[0]<q_.uniform(-1.5,1.5) else 5.2,q_.uniform(-3.,5.4)]); LY.append((lyc(i),p,s,18+q_.uniform(0,1)**.8*112,q_.uniform(0,6,3)))
view=std((.5,-13.0,1.3),(0,0,.45),fs=3.)
def frame(f):
    s=ss(f,40,195); setc(BG,c0*(1-s)+c1*s)
    for el,g in inp: el.color=(*((base*(1-s)+hot*s)*g),1)
    for i,F in enumerate(FO):
        t0=DEAD.get(i); R=F.R
        if t0 is None: u=ss(f,60,190); F.set(R*(.27+.14*u),0,ks=1-.22*u); continue
        o=np.argsort(F.jit[:,2]); k=np.ones(F.n); last={4:0,6:0,1:4,7:0,3:5,2:6,8:4,9:3,10:0}[i]
        for j,m in enumerate(o[:F.n-last] if last else o): k[m]=1-ss(f,t0+j*3.4,t0+j*3.4+16)
        u=ss(f,t0,t0+58); F.set(R*(.27+.10*u),.0,k=k,ks=1-(.72 if last==0 else .42)*u); z=ss(f,t0+34,t0+66) if last==0 else 0; V=F.P; V.scale=(1,1,1); V.hide_render=z>.98
        if z>0: Vx=A_([v.co[:] for v in V.data.vertices]); setv(V,(Vx-F.c)*(1-z)+F.c)
    for i,(e,p,s_,t0,ph) in enumerate(LY): u=ss(f,t0,t0+48); w=A_([s_[0]*(1-u)+p[0]*u,s_[1]*(1-u)+p[1]*u+.5*math.sin(np.pi*u)*math.sin(ph[0])]); put(e,(w[0]+.02*math.sin(f*.15+ph[1]),-.62-.15*math.sin(ph[2]),w[1]+.02*math.cos(f*.13+ph[0])),(0,ph[0]+f*.02*(1-u),0)); hide(e,f<t0)
