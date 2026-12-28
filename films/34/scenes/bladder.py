# the bladder cut open, seen from the front. 0..119 loop: waves in the ureters send small jets of urine in. 120..220: it fills, the wall stretches and presses the slanting tunnels shut
exec(open(HERE+'/lib.py').read()); r=R3(3); C=A_([0,0,.45]); W0,H0=1.75,1.45; TH=.34; ns=200; th=np.linspace(np.radians(-90),np.radians(270),ns); nd=26; dp=np.linspace(0,1,nd)
wm=F_('inn',(.90,.50,.44),bump=.35,nscale=4,coat=.55); mm=vmat('mus',rough=.45,bump=.4,ns=7,coat=.25); om=F_('outb',(.72,.30,.25),bump=.3)
def outl(k,t=0.):   # front outline; k 0 half full, 1 full; t extra thickness
    w,h=W0*(1+.42*k),H0*(1+.40*k); s=np.sin(th); x=np.cos(th)*w*(1-.32*np.exp(-((s+1)/.42)**2)); z=s*h*np.where(s<0,1.08,1.); n=np.column_stack([np.cos(th)/w,np.sin(th)/h]); n/=np.linalg.norm(n,axis=1)[:,None]; return np.column_stack([x,z])+n*t
def lift(k): return A_([0,0,.42*k])   # the neck stays in place while the dome rises
fold=.055*np.sin(th*17)+.03*np.sin(th*29+1)
def shell(k): 
    P=outl(k)+0; P=P*(1+(fold*(1-.85*k)))[:,None]; a=dp*np.pi/2; return (np.stack([P[None,:,0]*np.cos(a)[:,None],np.sin(a)[:,None]*(1.45+.35*k)*np.ones(ns)[None],P[None,:,1]*np.cos(a)[:,None]],-1).reshape(-1,3)+C+lift(k)),P
IN_=obj(np.zeros((nd*ns,3)),grid(nd,ns),wm); g2=grid(12,ns); u=np.linspace(0,1,12)
q=np.column_stack([np.repeat(u,ns),np.tile(th,12)]); n1=nz(np.column_stack([np.cos(q[:,1])*2,np.sin(q[:,1])*2,q[:,0]*1.5]),4,3,20); c=np.tile(A_([.78,.32,.27]),(len(q),1))*(1+.10*n1)[:,None]; c*=(1+.12*np.sin(q[:,1]*150+4*np.sin(q[:,0]*9)))[:,None]; c=paint(c,q[:,0]<.13,(.94,.62,.54)); c=paint(c,q[:,0]>.95,(.92,.76,.60)); WL=cmesh('wall',np.zeros((12*ns,3)),g2,np.clip(c,0,1),mm)
def wall(k): th_=TH*(1-.45*k); A,B=outl(k)*(1+(fold*(1-.85*k)))[:,None],outl(k,th_); P=A[None]*(1-u[:,None,None])+B[None]*u[:,None,None]; y=-.10*np.sin(np.pi*u); return np.stack([P[...,0],np.repeat(y[:,None],ns,1),P[...,1]],-1).reshape(-1,3)+C+lift(k)
v,f=ico(5); OB=obj(np.zeros((len(v),3)),f,om)
def ob(k): P=v*A_([W0*(1+.42*k)+TH*.9,1.75+.35*k,H0*(1+.40*k)+TH*.9]); P[:,0]*=1-.32*np.exp(-((v[:,2]+1)/.42)**2); P[:,1]=np.maximum(P[:,1],.02); return P+C+lift(k)
# urine: a gold pool with a flat top
ug=glow('urin',(.96,.58,.08),.22); us=see('uris',(.93,.55,.10),.72,rough=.08,coat=1.); PF=obj(np.zeros((40*60,3)),grid(40,60),us); PT=obj(np.zeros((40*24,3)),grid(40,24),us)
def pool(k,lev,f):
    P=outl(k)*(1+(fold*(1-.85*k)))[:,None]*.985; zl=P[:,1].min()+(P[:,1].max()-P[:,1].min())*lev; zz=np.linspace(P[:,1].min()+.01,zl,40); L=P[np.cos(th)<0]; R=P[np.cos(th)>=0]; L=L[np.argsort(L[:,1])]; R=R[np.argsort(R[:,1])]; xl,xr=np.interp(zz,L[:,1],L[:,0]),np.interp(zz,R[:,1],R[:,0]); s=np.linspace(0,1,60); X=xl[:,None]*(1-s)+xr[:,None]*s; F=np.stack([X,np.full(X.shape,-.02),np.repeat(zz[:,None],60,1)],-1); setv(PF,F.reshape(-1,3)+C+lift(k)); s=np.linspace(0,1,40); y=np.linspace(-.02,1.,24)**1; ha=(xr[-1]-xl[-1])/2; mx=(xr[-1]+xl[-1])/2
    a=np.linspace(-1,1,40); Y=np.clip(y,0,1)[None]*np.sqrt(np.clip(1-a**2,0,1))[:,None]*(1.40+.35*k); Xg=np.repeat((mx+a*ha)[:,None],24,1); Z=zl+.018*np.sin(Xg*5+2*np.pi*f/40.)*np.cos(Y*4); setv(PT,np.stack([Xg,Y-.02,Z],-1).reshape(-1,3)+C+lift(k)); return zl
# ureters: come down behind, run slantwise through the wall, open near the floor
um=F_('urt',(.90,.60,.50),bump=.3,coat=.35); UT={s:obj(np.zeros((160*15,3)),grid(160,15),um) for s in (-1,1)}; UI={s:obj(np.zeros((160*15,3)),grid(160,15),um) for s in (-1,1)}
def upath(s,k):
    w=W0*(1+.42*k); th_=TH*(1-.45*k); A=outl(k); wp=lambda d,e:(lambda i:[s*abs(A[i,0]+(outl(k,1.)[i,0]-A[i,0])*e*th_),-.17,A[i,1]+(outl(k,1.)[i,1]-A[i,1])*e*th_+C[2]+.42*k])(int((d+90)/360*(ns-1))); L_=lift(k); return arcl(curve([[s*(2.35+.5*k),1.1,7.2],[s*(2.55+.55*k),1.0,4.2],[s*(2.75+.62*k),.75,2.0+.2*k],[s*(w+TH+.24),.30,1.05+.42*k],wp(3,.85),wp(-14,.5),wp(-30,.22),wp(-41,-.35)],240),160)
ang=np.linspace(0,2*np.pi,15)
def tub(P,R):
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); return (P[:,None]+R[:,None,None]*(np.cos(ang)[None,:,None]*N[:,None]+np.sin(ang)[None,:,None]*B[:,None])).reshape(-1,3)
pr=F_('pros',(.78,.42,.36),bump=.35,nscale=5); 
for s in (-1,1): inst(tubedr(curve([[s*.44,0,-1.16],[s*.40,0,-1.5],[s*.24,0,-1.9],[s*.22,0,-2.6],[s*.22,0,-3.4]],50)+[0,.05,0],np.linspace(.20,.24,50),F_('neck',(.76,.32,.27),bump=.35),14))
sp_=F_('sph',(.62,.14,.12),bump=.4,nscale=9); [inst(ball(sp_,3,(.26,.30,.13),b=.05,seed=i),(s*.42,.0,-2.05-.24*i)) for s in (-1,1) for i in range(3)]; inst(ball(F_('plug',(.86,.48,.42),bump=.3),3,(.24,.2,.5)),(0,.22,-2.2))
dm=ball(glow('gold2',(1.,.62,.05),1.6),3); BO=[(inst(dm),s,j) for s in (-1,1) for j in range(3)]; JT=[(inst(dm),s,j,i,r.normal(0,1,3)) for s in (-1,1) for j in range(2) for i in range(16)]; TW=60.
view=std((.4,-13.4,2.0),(0,0,.25),fs=30)
def frame(f):
    k=ss(f,125,205); V,P=shell(k); setv(IN_,V); setv(WL,wall(k)); setv(OB,ob(k)); lev=.40+.36*k; zl=pool(k,lev,f)+C[2]+lift(k)[2]
    sh=ss(f,165,205)
    for s in (-1,1):
        Q=upath(s,k); t=np.linspace(0,1,160); ph=.0 if s<0 else .5; R=np.full(160,.155)
        for j in range(3): c_=((f/TW+ph+j)/3.)%1*1.12-.04; R+=.10*np.exp(-((t-c_)/.028)**2)*(t<.80) -.035*np.exp(-((t-c_+.055)/.03)**2)
        R*=1-.55*sh*sm((t-.70)/.08); setv(UT[s],tub(Q,R))
        for o,s_,j in BO:
            if s_!=s: continue
            c_=((f/TW+ph+j)/3.)%1*1.12-.04; put(o,on(Q,min(max(c_,0),1))+A_([0,-.19,0]),s=A_([.10,.10,.17])*((1-sm((c_-.86)/.07))*(1-sh*sm((c_-.66)/.06))+1e-3),hide=c_<0)
        M=Q[-1]
        for o,s_,j,i,v_ in JT:
            if s_!=s: continue
            tj=(f/TW+ph)-(.83*0)-1.0*0; e=((tj+j)%2)*TW-6-i*1.1; a=e/34.; p=M+A_([-s*1.5*a,-.10-.05*v_[1],1.0*a-1.1*a*a])+v_*A_([.05,.05,.07])*a*1.5; put(o,p,s=.085*sm(a/.08)*(1-sm((a-.72)/.28))+1e-4,hide=a<=0 or a>=1 or sh>.35)
