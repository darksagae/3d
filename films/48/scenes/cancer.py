# no MODE (0..200): papillary cancer. fronds grow, cells crowd with big pale grooved nuclei (0-110); from 110 cells leave into a lymph channel. MODE=foll (0..200): follicular cancer. small follicles press on the capsule, break it (50-95), enter a vein (95-130), clumps are carried off
exec(open(HERE+'/lib.py').read()); r=R3(7); from scipy.interpolate import CubicSpline as CS; FL=os.environ.get('MODE')=='foll'
mem,cyt=F_('cm',(.66,.32,.38),bump=.3),F_('ccy',(.95,.70,.66),rough=.55,bump=.2,coat=.1); v,f_=ico(4); q=np.sign(v)*np.abs(v)**.55; q/=np.abs(q).max(0)
def blk(w,h,cut=-.42): V=q*A_([w,1,h]); V[:,1]=np.maximum(q[:,1]*min(w,h)*1.1,cut*min(w,h)); return data(V,f_,cyt),data(V*A_([1.06,1,1.05])+A_([0,.035,0]),f_,mem)
if not FL:
    nv=v*A_([.155,.11,.195]); gro=np.exp(-((v[:,0]+.25*np.sin(v[:,2]*2.2))/.10)**2)*(v[:,1]<0)*(np.abs(v[:,2])<.82); nv=nv*(1-.16*gro)[:,None]; nc=mix((.86,.80,.90),(.42,.26,.50),np.clip(gro*1.1+(np.linalg.norm(v[:,[0,2]],axis=1)>.93)*.75,0,1)); no=cmesh('pn',nv,f_,nc,vmat('pnm',rough=.35,bump=.05,coat=.3)); ND=no.data; no.hide_render=True; B1,B2=blk(.185,.30)
    FR_=[([(-1.0,-2.6),(-1.5,-.9),(-1.25,.7),(-1.95,2.3),(-1.7,3.7)],0,.0),([(-1.36,.35),(-2.2,.75),(-3.1,.55),(-3.9,1.0)],34,.0),([(.55,-2.6),(.35,-1.0),(.75,.5),(.30,2.2),(.65,4.3)],6,.0),([(.66,.1),(1.5,.55),(1.95,1.5),(2.3,2.6),(2.2,4.4)],30,.0),([(2.35,-2.6),(2.5,-1.3),(3.05,-.3),(3.0,.9),(3.6,1.9)],16,.0)]
    CE=[]; TB=[]
    for n,(p,t0,_) in enumerate(FR_):
        p=A_(p,float); c=CS(np.linspace(0,1,len(p)),p)(np.linspace(0,1,400)); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(c,axis=0),axis=1))]; L=s[-1]; g=lambda x,c=c,s=s:A_([np.interp(x,s,c[:,0]),np.interp(x,s,c[:,1])]); w=np.linspace(0,L,60); P3=np.column_stack([np.interp(w,s,c[:,0]),.10+0*w,np.interp(w,s,c[:,1])]); TB.append((P3,w,L,t0+0.,obj(np.zeros((60*21,3)),grid(60,21),F_('cor',(.94,.66,.60),bump=.3,coat=.25)),obj(np.zeros((60*21,3)),grid(60,21),F_('cap',(.74,.10,.09),coat=.45))))
        side=[(x,sd) for x in np.arange(.12,L,.335) for sd in (-1,1)]+[(L+.0,0)]
        for x,sd in side:
            t=g(min(x+.05,L))-g(max(x-.05,0)); t/=np.linalg.norm(t); nn=A_([-t[1],t[0]])*sd if sd else t; b=g(min(x,L)); rt=.17*(1-.45*x/L); p0=b+nn*((rt+.24 if sd else .10)+r.uniform(-.03,.05)); 
            if n in(1,3) and x<.45: continue
            CE.append((n,x,L,t0,p0,b,math.atan2(nn[0],nn[1]),[inst(B1),inst(B2),inst(ND)],r.uniform(-1,1,4)))
    T=Tube(x=(-6,6),z=-3.0,y=-.35,wall=.08,m=F_('lyi',(.72,.80,.52),bump=.25,coat=.3),m2=F_('lyo',(.86,.88,.70),bump=.25)); LC=[(lymphocyte(.17,50+i,l=3),i/7.,r.uniform(-1,1)) for i in range(7)]
    MV=[(empty(),r.uniform(),r.uniform(-1,1,3),x0,z0) for x0,z0 in [(-1.55,-1.0),(.02,-1.25),(2.2,-1.45),(-.85,-1.6),(.75,-1.7)]*3]; [[inst(m,par=e) for m in (B1,B2)]+[inst(ND,(0,-.19,0),par=e)] for e,*_ in MV]
    ti=lambda x,z,d:paint(np.tile(A_([.70,.38,.38]),(len(x),1))*(1+.10*nz(np.column_stack([x,z]),1.6,5))[:,None],np.abs(np.sin(z*3.1+.9*np.sin(x*.9)))<.13,(.86,.62,.58)); section((-6,6),lambda x,y:-2.05+.12*np.sin(x*1.4+.4),-8,ti,y=.3,nx=420,nz_=240,back=2.5,topcol=(.78,.46,.44))
    view=std((.5,-13.0,1.5),(0,0,.45),fs=2.8)
    def ring(P,rad): T_=np.gradient(P,axis=0); T_/=np.linalg.norm(T_,axis=1)[:,None]+1e-9; N=np.column_stack([-T_[:,2],0*T_[:,0],T_[:,0]]); a=np.linspace(0,2*np.pi,21); return (P[:,None]+rad[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+np.sin(a)[None,:,None]*A_([0,1,0]))).reshape(-1,3)
    def frame(f):
        T.set(lambda x:.52+.03*np.sin(x*1.2)); G=lambda t0,L:L*(.30+.70*ss(f,t0-20,t0+88)) if t0<20 else L*ss(f,t0,t0+80)
        for P3,w,L,t0,o1,o2 in TB:
            g=max(G(t0,L),.02); u=np.linspace(0,g,60); P=np.column_stack([np.interp(u,w,P3[:,k]) for k in range(3)]); setv(o1,ring(P,(.17*(1-.45*u/L))*np.sqrt(np.clip(1-(u/g)**10,.001,1)))); setv(o2,ring(P+A_([0,-.13,0]),.055*np.sqrt(np.clip(1-(u/g)**6,.001,1)))); hide(o1,g<.1); hide(o2,g<.1)
        for n,x,L,t0,p0,b,a,O,j in CE:
            g=G(t0,L); k=ss(g,x-.05,x+.35) if x<L else ss(g,L-.12,L); w=.03*math.sin(f*.08+j[0]*3); p=b*(1-k)+p0*k; h=k<.03
            for i,o in enumerate(O): put(o,(p[0]+w*.5,(-.0 if i<2 else -.17)-.04*j[1],p[1]),(0,a+.10*j[2],0),s=max(k,1e-3)*(1+.05*j[3]),hide=h)
        for c,u,w in LC: x=(u*12+f*.030)%12-6; c.at((x,-.10,-3.0+.22*w),(0,f*.03+u*9,0))
        for e,u,w,x0,z0 in MV: t0=104+u*70; k=ss(f,t0,t0+30); x=x0+.6*w[0]*k+max(0,f-t0-22)*.045; put(e,(x,-.62-.1*w[1],z0*(1-k)+(-3.0+.22*w[2])*k),(0,w[0]*3+f*.03*k,0),s=max(1e-3,.92*ss(f,t0-4,t0+6))); hide(e,f<t0-4)
else:
    CZ=lambda x:-.30+.10*np.sin(x*.9)-.03*x**2*.6; GX=.25
    bgc=lambda x,z,d:mix((.72,.40,.40),(.88,.60,.56),.5+.5*np.sin(z*3+.9*np.sin(x)+.5*nz(np.column_stack([x,z]),1.5,2))); section((-6,6),lambda x,y:0*x+8,-8,bgc,y=.7,nx=420,nz_=420,back=1.5)
    N_=[Fol((x,.25,z),R,13,seed=70+i,l=4,dep=.45,cut=-.3,ph=i) for i,(x,z,R) in enumerate(((-3.0,-4.3,1.0),(-.6,-4.6,1.05),(1.9,-4.4,1.1),(4.1,-4.4,1.)))]; [n.set(.30) for n in N_]
    U=np.linspace(0,1,120)
    def capm(x0,x1,lr): x=x0+(x1-x0)*U; en=np.sqrt(np.clip(1-((U if lr<0 else 1-U))**14,.002,1)); a=np.linspace(0,2*np.pi,21); th=.20*en*(1+.10*np.sin(x*4)); P=np.column_stack([x,0*x,CZ(x)]); return (P[:,None]+th[:,None,None]*(np.cos(a)[None,:,None]*A_([0,0,1])+1.6*np.sin(a)[None,:,None]*A_([0,1,0]))).reshape(-1,3)
    cp=F_('caps',(.95,.88,.80),bump=.45,nscale=6,rough=.5); CPS=[obj(np.zeros((120*21,3)),grid(120,21),cp) for _ in (0,1)]
    MF=[]; P=[]
    for _ in range(9000):
        p=A_([r.uniform(-4.2,4.2),r.uniform(.1,6.9)])
        if p[1]<CZ(p[0])+.62 or any(np.hypot(*(p-w))<.80 for w in P): continue
        P.append(p)
    me=[Fol((0,0,0),.41,9,seed=90+i,l=3,dep=.30,cut=-.10,ph=i,cy=(.90,.56,.62),tag='t') for i in range(4)]; DT=[]
    for m in me:
        m.set(.21); bpy.context.view_layer.update(); D=[]
        for o in [x for pr in m.O for x in pr]+[m.P]: D.append((o.data,(0,0,0),(0,0,0),(1,1,1))); o.hide_render=True
        for o in m.N: D.append((o.data,tuple(o.location),tuple(o.rotation_euler),tuple(o.scale))); o.hide_render=True
        DT.append(D)
    def mk(i): e=empty(); [inst(d,p,ro,s,par=e) for d,p,ro,s in DT[i%4]]; return e
    TU=[(mk(i),p,r.uniform(0,6)) for i,p in enumerate(P)]; near=sorted(range(len(P)),key=lambda i:np.hypot(P[i][0]-GX,(P[i][1]+.2)*1.0)); TG=[(mk(i+1),A_([GX+.3*r.uniform(-1,1),1.0]),t,r.uniform(-1,1,3)) for i,t in enumerate((46,58,70,82,94,106,118,130,142,154,166,178,190))]
    T=Tube(x=(-6.5,6.5),z=-2.15,y=-.25,wall=.12,m=F_('vei',(.52,.20,.30),bump=.3),m2=F_('veo',(.60,.40,.52),bump=.3),n=2,Rc=.36,seed=3,sp=2.1,q=.6)
    view=std((.5,-13.0,1.3),(0,0,.35),fs=3.)
    def frame(f):
        T.set(lambda x:.88+.04*np.sin(x*1.2),f,T=50); g=ss(f,44,92); b=-.45+1.07*g; bul=.28*ss(f,10,60)
        for o,(x0,x1,lr) in zip(CPS,((-6.,GX-b,-1),(GX+b,6.,1))): V=capm(x0,x1+ (0),lr); V[:,2]-=bul*np.exp(-((V[:,0]-GX)/.9)**2); setv(o,V)
        for e,p,ph in TU: d=np.hypot(p[0]-GX,p[1]); put(e,(p[0]*(1+.0),-.05,p[1]-(.30*ss(f,10,70))*np.exp(-(d/1.6)**2)+.02*math.sin(f*.08+ph)),(0,ph,0),s=1+.07*ss(f,0,90))
        for i,(e,p,t0,w) in enumerate(TG):
            k=ss(f,t0-26,t0+22); m=i<4; e_=A_([GX+(.42*(i%2)-.21 if m else .5*w[0]),(-.62-.62*(i//2)) if m else -2.15+.30*w[2]]); x=p[0]*(1-k)+e_[0]*k; z=p[1]*(1-k)+e_[1]*k; dr=0 if m else max(0,f-t0-6)**1.25*.045; put(e,(x+dr,-.55-.06*i%.3,z),(0,w[1]*3+dr*.8,0),s=.86); hide(e,f<t0-26)
