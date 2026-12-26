# the wall of the rod in section, outside above, inside below: wax, sugar net, inner net, skin, then the gene and its reading machine.
# 0..59 loop: wax is built. 60..110 isoniazid stops the wax, 100..150 ethambutol breaks the net below it, 140..185 rifampicin jams the reading machine, 180..225 pyrazinamide enters and sours the inside, 220..290 the wall opens and the rod dies
exec(open(HERE+'/lib.py').read()); r=R3(4)
X=np.linspace(-8,8,160); Z=np.linspace(-12,10,300); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); n1=nz(q,.8,3,20); z_=q[:,1]+.12*n1; w1=sm((z_-1.9)/.8+.5); c=A_([.26,.12,.11])*w1[:,None]+A_([.30,.10,.16])*(1-w1)[:,None]; BC=np.clip(c*(1+.10*n1)[:,None],0,1); BG=cmesh('bed',np.column_stack([q[:,0],5.2+0*n1,q[:,1]]),grid(160,300)[:,::-1],BC,vmat('bed',rough=.9,bump=.35,ns=1.6,coat=0,mott=.25))
M=Mem(y=(-1.3,3.2),h=.18,r=.092,col=(.86,.54,.40)); ME=[(o,A_([x,y,z]),rr) for o,x,y,z,rr in M.o]
# nets: inner (grey blue) and sugar net (green)
def net(z,dx,m,rad,ph): 
    O=[]; 
    for y in np.arange(-1.25,3.0,.42):
        for x0 in np.arange(-5.4,5.4,dx): P=np.array([[x0,y,z+.03*math.sin(x0*3+ph)],[x0+dx/2,y+.03,z+.05*math.sin(x0*5+ph)+.05],[x0+dx,y,z+.03*math.sin((x0+dx)*3+ph)]]); O.append((inst(tubed(curve(P,8)-A_([x0+dx/2,y,z]),rad,m,7)),A_([x0+dx/2,y,z]),r.uniform(0,1),r.normal(0,1,3)))
    return O
def links(z0,z1,dx,m,rad,off=0): 
    O=[]
    for y in np.arange(-1.25,1.6,.42):
        for x0 in np.arange(-5.4,5.4,dx): O.append((inst(tubed(np.array([[0,0,(z0-z1)/2],[.03,0,0],[0,0,(z1-z0)/2]]),rad,m,6)),A_([x0+off,y,(z0+z1)/2]),r.uniform(0,1),r.normal(0,1,3)))
    return O
pg,ag=F_('pg',(.50,.60,.80),bump=.2,coat=.3),F_('ag',(.40,.70,.36),bump=.2,coat=.3); N1=net(.42,.62,pg,.050,0)+links(.10,.42,.62,pg,.036); N2=net(1.02,.70,ag,.060,2.)+links(.45,1.02,.70,ag,.040,.2)
# wax: pairs of long tails that stand on the sugar net
wm=F_('wax',(.96,.80,.34),bump=.1,rough=.28,coat=.7,mottled=.06); hd=F_('waxh',(.86,.58,.16),coat=.5); t=np.linspace(0,1,16); T1=[tubedr(np.column_stack([.035*np.sin(t*7+k)+s*.055,.03*np.cos(t*6+k),t*1.30]),np.linspace(.050,.038,16),wm,7) for k in range(4) for s in (1,-1)]; HB=ball(hd,2,(.10,.08,.07)); WX=[]
for j,y in enumerate(np.arange(-1.3,3.0,.30)):
    for x0 in np.arange(-5.3,5.35,.30): e=empty((x0+(j%2)*.15,y,1.10)); k=int(r.integers(4))*2; inst(T1[k],par=e); inst(T1[k+1],par=e); inst(HB,par=e); WX.append((e,A_([x0+(j%2)*.15,y,1.10]),r.uniform(),r.normal(0,1,3)))
# builder enzyme for wax (inside), units on the way, gene and reading machine
bl=F_('inh',(.62,.44,.72),bump=.3,coat=.35); EN=[inst(beads([[-.26,0,0],[.22,.04,.05],[0,.05,-.28],[.02,0,.26],[-.30,.05,-.28]],[.25,.24,.23,.2,.2],bl),(x,-.95,-1.15)) for x in (-2.5,-.2,2.2)]; EX=(-2.5,-.2,2.2)
un=tubedr(np.column_stack([.03*np.sin(t*7),0*t,(t-.5)*.62]),.048,wm,7); UN=[(inst(un),i%3,(i//3)/4.+(i%3)*.08,r.normal(0,1,3)) for i in range(12)]
DZ=-3.15; dna(L=14,r=.36,turns=8,fn=lambda P:P+np.column_stack([0*P[:,0],-.3+0*P[:,0],DZ+.12*np.sin(P[:,0]*.8)])); pm=F_('pol',(.30,.54,.66),bump=.3,coat=.35); PO=inst(beads([[-.34,0,.10],[.32,.02,.14],[-.24,.04,-.34],[.26,.04,-.32],[0,.10,.46],[.0,.1,-.5],[.52,.1,-.1]],[.36,.35,.32,.32,.30,.26,.24],pm)); rn=glow('rna',(1.,.70,.22),.35); RN=obj(np.zeros((60*8,3)),grid(60,8),rn); b8=np.linspace(0,2*np.pi,8)
def cen(me): V=A_([v_.co for v_ in me.vertices]); me.vertices.foreach_set('co',(V-(V.max(0)+V.min(0))/2).astype(np.float32).ravel()); return me
dg=lambda n,c,s,k:cen(blob(glow(n,c,.12),6,s,k)); INH,EMB,RIF,PZA=dg('inhd',(.95,.12,.45),.15,3),dg('emb',(.16,.40,.95),.15,4),dg('rif',(.98,.42,.06),.24,5),dg('pza',(.12,.74,.60),.14,6)
DI=[(inst(INH),i%3,r.normal(0,1,3)) for i in range(9)]; DE=[(inst(EMB),r.uniform(-3.4,3.4),r.normal(0,1,3)) for i in range(10)]; DR_=[(inst(RIF),r.normal(0,1,3)) for i in range(4)]; DP=[(inst(PZA),r.uniform(-3.3,3.3),r.uniform(-4.6,-1.4),r.normal(0,1,3)) for i in range(14)]; hp=ball(glow('acid',(1.,.45,.30),.6),2,(.045,)*3); AC=[(inst(hp),r.uniform(-4,4),r.uniform(-5.2,-.8),r.uniform(192,232),r.uniform(0,6.28)) for _ in range(90)]
view=std((.6,-12.6,2.5),(0,0,.0),fs=25.)
def frame(f):
    cy=2*np.pi*f/60.; w=ss(f,70,150); nt=ss(f,112,170); st=ss(f,150,164); ac=ss(f,188,236); di=ss(f,222,286)
    for i,(e,p,u,v) in enumerate(WX): k=ss(f,72+u*88,104+u*88) if u<.86 else ss(f,225+u*20,262+u*20); put(e,p+A_([.02*math.sin(cy+p[0]*2)+v[0]*.5*k,-.5*k*abs(v[1]),v[2]*.2*k+6.4*k*k]),(v[0]*1.1*k,.05*math.sin(cy+p[0]*3+p[1])+v[1]*1.2*k,0),s=1.); hide(e,k>=.995)
    for O,t0,am in ((N2,112,1.),(N1,226,.8)):
        for o,p,u,v in O: k=ss(f,t0+u*44,t0+34+u*44)*(1. if (u<.80 or t0>200) else 0.); k=k if u<.9 else 0.; put(o,p+A_([v[0]*.8,-.6*abs(v[1]),3.4*k*(1 if t0<200 else (1 if v[2]>0 else -.6))])*k,v*k*1.6,s=1-.65*k,hide=k>=.995)
    for o,p,rr in ME: g=di*1.05*math.exp(-((p[0]-.35)/1.15)**2); s=1 if p[0]>.35 else -1; o.location=(p[0]+s*g+.25*di*s*(abs(p[0]-.35)<4),p[1],p[2]+.03*math.sin(cy+p[0]*2)-.35*g*(1+.0*rr[0]))
    for j,o in enumerate(EN): a=1-ss(f,84+j*6,96+j*6); o.rotation_euler=(0,.14*math.sin(2*np.pi*f/30.+j)*a,0); o.location=(EX[j],-.95,-1.15-.5*di)
    for o,j,u,v in UN:   # new wax units go from the enzyme up through the wall
        n=f/60.*1.+u; k=n%1; born=f-k*60; ok=born<88+j*6; p=[np.interp(k,[0,.12,.55,1.],[a_,b_,c_,d_]) for a_,b_,c_,d_ in zip((EX[j]-.1,-1.25,-1.5),(EX[j],-1.35,-.75),(EX[j]+.35*v[0],-1.48,.55),(EX[j]+.7*v[0],-1.48,1.75))]; put(o,p,(0,.5*math.sin(k*5+v[1])*(1-k),0),s=max(min(k*8,(1-k)*8,1),1e-3),hide=not ok)
    for n_,(o,j,v) in enumerate(DI): t1=88+j*6+(0 if n_<3 else 12+n_*3); u=ss(f,t1-46,t1); s0=A_([EX[j]+1.2*v[0],-1.6,7.2]); e=A_([EX[j]+.02,-1.32,-1.10]) if n_<3 else A_([EX[j]+1.1*v[0],-1.5,-1.9-.5*abs(v[1])]); put(o,s0*(1-u)+e*u+A_([.2*math.sin(u*7+v[2])*(1-u),0,-.5*di]),(u*4,v[1]*3*(1-u),0),s=1.05,hide=f<t1-46)
    for n_,(o,x,v) in enumerate(DE): t1=112+n_*4; u=ss(f,t1-44,t1); put(o,A_([x+v[0],-1.6,7.2])*(1-u)+A_([x,-1.52,1.02+.12*v[1]])*u+A_([0,0,-6.5*0*di]),(u*3+v[0],u*2,0),s=1.,hide=f<t1-44 or f>300)
    ps=min(f,152); stp=1-ss(f,146,156); PX=-.6+.0*ps; jit=.05*math.sin(2*np.pi*f/15.)*stp; put(PO,(PX+jit,-.55,DZ+.05-.4*di)); L=1.35+.35*math.sin(cy)*stp
    tt=np.linspace(0,1,60); C=np.column_stack([PX+.25+tt*1.6,-1.0-.15*np.sin(tt*5),DZ+.45+tt*L+.12*np.sin(tt*16-2*cy*stp*1.-(0))]); setv(RN,(C[:,None]+.052*np.stack([0*b8+.0*b8,np.cos(b8),np.sin(b8)],-1)[None]).reshape(-1,3)+A_([0,0,-.4*di])); 
    for n_,(o,v) in enumerate(DR_): t1=150+n_*9; u=ss(f,t1-46,t1); e=A_([PX+.12,-1.10,DZ+.12-.4*di]) if n_==0 else A_([1.6*v[0]+(1.2 if v[0]>0 else -1.2),-1.5,-2.1+.4*v[1]]); put(o,A_([PX+1.1*v[0],-1.6,7.4])*(1-u)+e*u+A_([.2*math.sin(u*6),0,0])*(1-u),(3*(1-u),2*(1-u),0),s=1.,hide=f<t1-46)
    for n_,(o,x,z,v) in enumerate(DP): t1=190+n_*2.4; u=ss(f,t1-46,t1); put(o,A_([x+v[0],-1.6,7.3])*(1-u)+A_([x,-1.45,z])*u,(u*3,u*2+v[1],0),s=1.,hide=f<t1-46)
    for o,x,z,t0,ph in AC: g=ss(f,t0,t0+16); k=di*(abs(x)<2.6)*.0; put(o,(x+.08*math.sin(cy*2+ph),-1.35,z+.08*math.cos(cy*2+ph)),s=max(g,1e-3),hide=g<=0)
    if ac>0: setc(BG,paint(BC,(1-w1)*ac*.55,(.56,.20,.10))); BG.data.update()
