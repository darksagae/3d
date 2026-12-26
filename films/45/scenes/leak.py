# a capillary, opened. Blue three-lobed albumin holds water inside; yellow bilirubin rides on it. Water leaves on the left, most comes back on the right, the rest goes into the pale lymph vessel. loop 0..119
# MODE=low: 0-60 albumin becomes scarce, 40-160 water stays outside and the tissue swells. MODE=infl: 0-50 gaps open, 30-160 albumin and white cells pass out with the water
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE',''); r=R3(5); view=std((.35,-13.6,1.3),(0,0,-.55),fs=2.8); ZV=1.45; RV=1.28
TB=Tube(x=(-7.5,7.5),z=ZV,y=0,wall=.13); TB.set(lambda x:RV+0*x); RB_=LoopRed(6,(-6,6),(.15,.6),(ZV-.62,ZV+.62),.50,120,4)
X=np.linspace(-7.5,7.5,200); gapx=[-2.55,-.85,.85,2.55]; en=F_('env',(.86,.42,.34),bump=.3,nscale=4,coat=.25); nu=ball(F_('enn',(.42,.14,.24),bump=.3),4,(1,.6,.36))
# lower lining: separate flat cells with clefts between them, seen from the front
EN=[]; xs=[-7.6]+gapx+[7.6]
for a,b in zip(xs[:-1],xs[1:]): u=np.linspace(-1,1,60); e=empty(((a+b)/2,-.02,ZV-RV-.075)); inst(tubedr(np.column_stack([u*((b-a)/2-.05),0*u,.02*np.sin(u*5)]),.10*np.sqrt(np.clip(1-np.abs(u)**14,0,1))+.012+.10*np.exp(-(u/.22)**2)*(abs((a+b)/2)<3),en,12),par=e); (inst(nu,(0,-.05,.06),s=.30,par=e) if abs((a+b)/2)<3 else 0); EN.append((e,(b-a)))
alm=albumin(.36); br=bilir(.36); wt=water(.050); N=46; PA=spread(N,((-4.6,4.6),(-1.0,-.35),(ZV-RV+.32,ZV+RV-.22)),.50,7); AL=[(inst(alm),p,r.uniform(0,6,3),r.uniform(),inst(br) if i%6==0 and MD=='' else None,i) for i,p in enumerate(PA)]
ig=igg(.20); PG=spread(9,((-4.4,4.4),(-1.05,-.6),(ZV-RV+.3,ZV+RV-.3)),1.0,12); IG=[(inst(ig),p,r.uniform(0,6,3)) for p in PG]
W0=[(inst(wt),r.uniform(-4.4,-.2) if i%4 else r.uniform(-1.2,.6),r.uniform(),r.uniform(0,6,3),i%4==0,r.uniform(-.55,.55)) for i in range(150)]
WT=[(inst(wt),A_([r.uniform(-4.2,4.2),r.uniform(-1.3,1.2),r.uniform(-5.0,-.35)]),r.uniform(),r.uniform(0,6,3)) for i in range(330 if MD else 60)]
# tissue
cm=F_('co',(.88,.70,.60),rough=.5,nscale=5,mottled=.15,coat=.1); CO=[]
for i in range(34): t=np.linspace(-7,7,60); z=r.uniform(-4.2,-.55); y=r.uniform(-.4,2.6); CO.append((tube(np.column_stack([t,y+.2*np.sin(t*r.uniform(.5,1)+i),.17*np.sin(t*r.uniform(.5,1.2)+i*2)]),r.uniform(.022,.06),cm,7),z))
bg=F_('tis',(.44,.15,.14),rough=.75,bump=.35,nscale=1.6,mottled=.35,coat=0.); obj(np.vstack([np.column_stack([X,0*X+4.4,0*X+9]),np.column_stack([X,0*X+4.4,0*X-13])]),A_([[i,i+200,i+201,i+1] for i in range(199)]),bg)
fb=[]
for i,(x,z) in enumerate(((-2.7,-1.75),(2.3,-3.35),(-.6,-2.9))): c=Cell(.72,20+i,mem=F_('fbm',(.72,.50,.44),bump=.3),cyt=F_('fbc',(.92,.72,.62),rough=.55,bump=.3),nuc=((.0,.0,.36,.30,.2),),gran=((MI(),9,.05,.08),),squash=(1.75,.8,.72),l=4); fb.append((c,x,z))
LY=Tube(x=(-7.5,7.5),z=-4.95,y=.2,wall=.07,m=F_('lyi',(.96,.92,.76),bump=.25,coat=.3),m2=F_('lyw',(.90,.86,.64),bump=.25,coat=.35)); 
NE=[(neutrophil(.52,40+i) if i%2 else lymphocyte(.44,40+i),gapx[(1,2,0)[i]],t0) for i,t0 in enumerate((30,56,84))] if MD=='infl' else []
def frame(f):
    lo=ss(f,4,62) if MD=='low' else 0; inf=ss(f,6,52) if MD=='infl' else 0; sw=ss(f,36,160)*(1. if MD=='low' else .55 if MD=='infl' else 0); w=2*np.pi*f/120; RB_.go(f); LY.set(lambda x:.52+.05*np.sin(x*1.3+(w if not MD else 0))+.25*sw)
    LY_z=-4.95-1.15*sw; [setattr(o,'location',(0,0,-1.15*sw)) for o in (LY.i,LY.o,*LY.r)]
    for e,L in EN: e.scale=(1-(.62/L)*inf,1,1+.5*inf)
    for o,z in CO: o.location=(0,0,z*(1+.36*sw)-.10*sw)
    for i,(c,x,z) in enumerate(fb): c.at((x*(1+.10*sw),-.75,z*(1+.33*sw)),(0,(.3,-.25,.15)[i]+.04*math.sin(w+i),0))
    for o,p,rt,u,b,i in AL:
        x=(p[0]+4.6+9.2*(f/120.))%9.2-4.6; gone=0; q=A_([x,p[1]+.05*math.sin(w+rt[0]),p[2]+.10*math.sin(w+rt[1])]); s=min(1,6*(4.6-abs(x))+.01)
        if MD=='low': gone=ss(lo,u*.8,u*.8+.18) if i%5 else 0
        if MD=='infl' and i%3==0:   # slips out through a gap
            t0=36+100*u; k=ss(f,t0,t0+30); gx=gapx[i%4]; x0=(p[0]+4.6+9.2*(min(f,t0)/120.))%9.2-4.6; q0=A_([x0,p[1],p[2]]); out=A_([gx+1.5*math.sin(rt[0]*2),-1.05,-1.1-2.6*u]); q1=A_([gx,-.95,ZV-RV-.05]); 
            if f>=t0: q=(1-k)**2*q0+2*k*(1-k)*A_([gx,-.95,ZV-RV+.25])*1.+k*k*out if k<1 else out+.10*A_([math.sin(f*.05+rt[1]),0,math.cos(f*.04+rt[2])]); s=1
        put(o,q,rt+A_([0,w,0]),s=max(s*(1-gone),1e-3),hide=gone>.98)
        if b: put(b,q+A_([.02,-.16,.02]),(0,.6*math.sin(w+rt[2]),0),s=s*(1-gone)+1e-3)
    for o,p,rt in IG: x=(p[0]+4.4+8.8*(f/120.))%8.8-4.4; put(o,(x,p[1],p[2]+.1*math.sin(w+rt[0])),rt+A_([0,w,0]),s=min(1,6*(4.4-abs(x))+.01))
    for o,x0,u,rt,ly,j in W0:   # leaves on the left, returns on the right
        k=(f/120.+u)%1; ga=gapx[0] if x0<-1.7 else gapx[1]; gb=gapx[2] if x0<-2 else gapx[3]; rtn=(not ly) and not (MD=='low' and lo>.3+.6*u) and not (MD=='infl' and inf>.3+.6*u)
        a=A_([ga-1.0+.5*j,-.75,ZV-.1+j]); g1=A_([ga+.05*j,-.62,ZV-RV-.08]); g2=A_([gb+.05*j,-.62,ZV-RV-.08]); mid=A_([(ga+gb)/2+j,-.8,-1.55-1.5*abs(j)-.8*rt[0]/6]); en_=A_([gb+.9+.4*j,-.75,ZV+j]) if rtn else A_([gb+j,-.45,LY_z+.1*j]); W=[a,g1,mid,g2,en_] if rtn else [a,g1,mid,A_([(mid[0]+en_[0])/2,-.75,(mid[2]+en_[2])/2]),en_]
        kk=k*4; m=min(int(kk),3); t=sm(kk-m) if m in(0,3) else kk-m; p=W[m]*(1-t)+W[m+1]*t; put(o,p,rt+A_([0,w,w]),s=min(1,12*k,12*(1-k))+1e-3)
    for o,p,u,rt in WT: v=1 if not MD else ss(sw,u*.85,u*.85+.12); v=1 if u<.18 else v; put(o,p*A_([1,1,1+.30*sw])+.08*A_([math.sin(w+rt[0]),0,math.cos(w+rt[1])]),rt+A_([0,w,0]),s=v*1.05+1e-3,hide=v<=.02)
    for c,gx,t0 in NE:
        a=ss(f,t0,t0+34); b=ss(f,t0+30,t0+66); p0=A_([gx-2.6,-.75,ZV-RV+.62]); p1=A_([gx,-.80,ZV-RV+.42]); p2=A_([gx+.45,-1.0,-1.3-.012*t0]); p=(p0*(1-a)+p1*a)*(1-b)+p2*b; sq=.45*math.sin(np.pi*b); c.deform(lambda V:V*A_([1-sq,1,1+sq*1.1])); c.at(p,(0,2.*a+1.*b,0),sc=ss(f,t0-8,t0+4)+1e-3); hide(c.e,f<t0-8)
