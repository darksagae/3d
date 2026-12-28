# an egg leaves its vein and crosses the wall. MODE=gut: S. mansoni, bowel (egg out of the vein 20-60, crowd 40-110, up 60-170, breaks through 170-190, stool 190-219)
# MODE=bladder: S. haematobium: the first egg goes through (10-90) and it bleeds; other eggs stay, turn to chalk and scar (90-160); after years a tumour grows (170-239)
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','gut'); GT=MD=='gut'; r=R3(8); TOP=2.0; VZ=-3.75; PX_=1.5; xs=np.linspace(-4.3,4.3,470); zs=np.linspace(0,1,430)
def tumr(x,y=0*0.): return np.exp(-((np.asarray(x)+1.75)/1.0)**4)*np.exp(-((np.asarray(y)-.2)/1.3)**2)
def top0(x,y): q=np.stack([np.ravel(x),np.ravel(y)],-1); return (TOP+(.05*np.sin(q[:,0]*1.1+1)+.04*nz(q,1.4,2) if GT else .10*np.sin(q[:,0]*1.3+.4*q[:,1])+.05*nz(q,1.2,2))).reshape(np.shape(x))
X,Zq=np.meshgrid(xs,zs,indexing='ij'); T0=top0(X,0*X); Z=-7.2+(T0+7.2)*Zq; P2=np.column_stack([X.ravel(),Z.ravel()]); D=(T0-Z).ravel(); x_=P2[:,0]; n1=nz(P2,2.2,5)
Yb=-1.0-.03*nz(P2,2.6,6)
def gutcol():
    c=np.tile(A_([.82,.50,.45]),(len(P2),1))*(1+.08*n1+.05*np.sin(P2[:,1]*9+3*np.sin(x_*2)))[:,None]; q=(nz(P2,9,11)>1.15); c=paint(c,q*.6,(.42,.18,.34)); u=((x_+PX_/2)%PX_)-PX_/2; kz=TOP-1.95; dz=np.minimum(P2[:,1]-kz,0); d=np.hypot(u,dz); s=np.where(P2[:,1]>kz,P2[:,1]*1.0,kz+np.arctan2(u,-dz+1e-6)*.30); y=Yb.copy()
    ep=(d<.46); ep2=(D<.40)&~ep; w=np.where(ep,(d-.12)/.34,(D/.40)); a=np.where(ep,s*5.2+np.floor(x_/PX_+.5)*.3+np.sign(u)*.25,x_*5.2); fr=(a%1)-.5; E=ep|ep2; c=paint(c,E,(.90,.64,.58)); c=paint(c,E*(np.abs(fr)>.44),(.66,.36,.36)); gob=(np.floor(a)%3==1); c=paint(c,E*gob*(np.hypot(fr/.36,(w-.36)/.30)<1),(.80,.84,.92)); c=paint(c,E*(np.hypot(fr/.24,(w-.80)/.13)<1),(.40,.16,.38)); c=paint(c,(ep*(w>.955))|(ep2*(w>.955)),(.72,.42,.40)); lum=d<.125; c=paint(c,lum*1.,(.55,.26,.24)); y=np.where(lum,y+.55*np.sqrt(np.clip(1-(d/.125)**2,0,1)),y); y=np.where(E&~lum,y-.05*np.cos(fr*np.pi),y)
    mm=np.abs(P2[:,1]+.62+.06*np.sin(x_*2))<.16; c=paint(c,mm*1.,mix((.70,.24,.22),(.84,.38,.32),.5+.5*np.sin(P2[:,1]*70))); return c,y
def bladcol():
    c=np.tile(A_([.84,.54,.48]),(len(P2),1))*(1+.08*n1+.05*np.sin(P2[:,1]*8+3*np.sin(x_*1.7)))[:,None]; jn=1.05+.06*np.sin(x_*3.3); y=Yb.copy(); ep=D<jn; row=np.floor(D/.235); a=x_*(3.4)+.5*(row%2); fr=(a%1)-.5; fz=(D/.235)%1-.5; c=paint(c,ep,(.88,.62,.60)); c=paint(c,ep*(np.maximum(np.abs(fr),np.abs(fz))>.45),(.66,.38,.40)); c=paint(c,ep*(np.hypot(fr/.24,fz/.24)<1),(.44,.20,.42)); um=D<.24; a2=x_*1.6; f2=(a2%1)-.5; c=paint(c,um*1.,(.93,.72,.62)); c=paint(c,um*(np.abs(f2)>.47),(.66,.38,.40)); c=paint(c,um*(np.hypot(f2/.14,(D-.13)/.055)<1),(.44,.20,.42)); c=paint(c,np.abs(D-jn)<.025,(.66,.36,.34)); y=np.where(ep,y-.04*np.cos(fr*np.pi)*np.cos(fz*np.pi),y); b=P2[:,1]; mu=((b<-4.9))|((np.abs(b+1.35+.10*np.sin(x_*1.4))<.42)); fl=.5+.5*np.sin(b*30+1.2*np.sin(x_*1.5)); return paint(c,mu*1.,mix((.60,.16,.15),(.78,.30,.26),fl)),y
C0,Y0=(gutcol if GT else bladcol)(); hole=np.abs(P2[:,1]-VZ)<.86; G=grid(470,430); SM_=vmat('gwm',rough=.42,bump=.20,ns=10,coat=.35,mott=.05); FC=cmesh('gw',np.column_stack([x_,Y0,P2[:,1]]),G[~hole[G].any(1)],C0,SM_)
xt=np.linspace(-6,6,150); yt=np.linspace(-1.0,6.5,80); Xt,Yt=np.meshgrid(xt,yt,indexing='ij'); Zt=top0(Xt,Yt); qt=np.column_stack([Xt.ravel(),Yt.ravel()]); ct=np.tile(A_([.86,.52,.47]) if GT else A_([.88,.58,.52]),(len(qt),1))*(1+.08*nz(qt,2,4))[:,None]
if GT: cx=(np.round(qt[:,0]/PX_))*PX_; cy=np.round((qt[:,1]+1)/1.5)*1.5-1; dc=np.hypot(qt[:,0]-cx,(qt[:,1]-cy)); Zt=Zt-(.30*np.exp(-(dc/.16)**2)).reshape(Zt.shape); ct=paint(ct,np.exp(-(dc/.15)**2),(.46,.18,.17))
TM=cmesh('gt',np.column_stack([qt,Zt.ravel()]),grid(150,80)[:,::-1],ct,SM_)
TB=Tube((-7,7),z=VZ,y=-1.0,wall=.10,n=24,Rc=.25,sp=1.35,q=.84,seed=4)
SPN='side' if GT else 'end'; EG,_,_=egg(.40,.165,SPN); RTX=(.75 if GT else .55); KP=sp([(-1.2 if GT else -.9,VZ-.25),(RTX-.6,VZ+.15),(RTX-.05,VZ+.95),(RTX,-1.6),(RTX+.05,0.),(RTX,1.35),(RTX+.05,2.35),(RTX+.9,3.0),(RTX+3.4,3.2)],300); LEN=np.r_[0,np.cumsum(np.linalg.norm(np.diff(KP,axis=0),axis=1))]
def at(d): i=np.interp(d,LEN,np.arange(300)); return A_([np.interp(i,np.arange(300),KP[:,j]) for j in (0,1)])
em=eggmesh(.36,.15,SPN,3); STAY=[] 
if not GT:
    for k,(x,z) in enumerate(((-2.6,.35),(-1.9,-.25),(-1.2,.30),(1.75,-.2),(2.6,.30),(-2.9,-.55),(-.6,-.35),(2.2,-.62),(-1.55,.62),(3.1,-.35))): STAY.append((inst(em,(x,-1.05,z),(r.uniform(-.3,.3),r.uniform(0,3),0)),x,z,r.uniform()))
else:
    for x in (-2.9,-2.1,2.6): inst(em,(x,-1.25,VZ-.35+.2*math.sin(x*3)),(.2,x,0),.95)
CR=[]; NCR=22 if GT else 12
for k in range(NCR): a=2*np.pi*k/NCR+r.uniform(-.1,.1); CR.append((macrophage(.27,k%4+3,l=3) if k%3==0 else (eos(.21,k+2) if k%3==1 else lymphocyte(.19,k%4+2,l=3)),a,.62+.24*(k%2)+.05*r.uniform(),r.uniform(),r.normal(0,1,3)))
rb=rbcd(.15); BL=[(inst(rb),r.uniform(),r.normal(0,1,3),r.uniform(0,6,3)) for _ in range(60)]
TU=None
if not GT:
    tv,tf=ico(5); tv=tv[:]; tc=np.tile(A_([.82,.40,.38]),(len(tv),1))*(1+.16*nz(tv,3.2,4)+.10*nz(tv,8,5))[:,None]; tc=paint(tc,np.clip(nz(tv,4,8)-.6,0,1),(.45,.04,.05)); TU=cmesh('tum',tv*(1+.16*nz(tv,3.2,4)+.06*nz(tv,8,5))[:,None],tf,tc,vmat('tumm',rough=.35,bump=.4,ns=8,coat=.5,mott=.12)); TU.location=(-1.75,-.7,TOP-.25)
    tcells=[(inst(ball(F_('tcl',(.70,.36,.44),bump=.3,coat=.3),3,b=.08,fr=2)),r.uniform(-1,1),r.uniform(),r.uniform(.10,.17)) for _ in range(46)]; tn=ball(F_('tcn',(.32,.10,.30)),2)
    for o,*_ in tcells: inst(tn,(.12,-.72,.05),s=(.62,.45,.62),par=o)
view=std((2.0,-14.2,2.6),(0,0,-.75),fs=4.5,lens=44)
fluid=None
def frame(f):
    if GT: d=.05+.9*ss(f,4,34)+.75*ss(f,28,62)+4.35*np.interp(f,[58,172],[0,1])+1.0*ss(f,170,190)+3.2*ss(f,192,219)
    else: d=.05+1.6*ss(f,2,26)+4.4*np.interp(f,[20,78],[0,1])+1.0*ss(f,76,92)+3.4*ss(f,94,120)
    p=at(d); th=(1.35 if d<6.2 else 1.35-1.2*ss(d,6.2,7.2)); wob=.10*math.sin(f*.21); free=ss(d,6.3,7.0); put(EG,(p[0],-1.30,p[1]),(.25+f*.01*free,-(th+wob) if not GT else -(th+wob),0),hide=d>LEN[-1]-.15)
    dd=np.hypot(P2[:,0]-p[0],(P2[:,1]-p[1])*.8); tis=(P2[:,1]>VZ+.88)*(D>-.05); push=.17*np.exp(-(dd/.36)**2)*tis; V=np.column_stack([P2[:,0]+np.sign(P2[:,0]-p[0]+1e-6)*push,Y0+.34*np.exp(-(dd/.27)**2)*tis,P2[:,1]])
    y0=D<.55; br=ss(f,160,182)*(1-.35*ss(f,200,219)) if GT else ss(f,70,84)*(1-.9*ss(f,130,165)); V[:,1]+=.40*br*np.exp(-((P2[:,0]-RTX)/.20)**2)*np.clip(1-D/.9,0,1)*(D<.9); setv(FC,V)
    inf=np.exp(-(dd/.95)**2)*tis*ss(f,34,80)*(1-free); c=paint(C0,inf*.5,(.80,.20,.14)); c=paint(c,br*np.exp(-((P2[:,0]-RTX)/.30)**2)*np.clip(1-D/1.2,0,1)*.9,(.50,.03,.03))
    if not GT:
        sc=ss(f,96,160); q=np.zeros(len(P2)); 
        for o,x,z,u in STAY: q=np.maximum(q,np.exp(-(((P2[:,0]-x)**2+(P2[:,1]-z)**2)/.30)))
        c=paint(c,q*sc*.85*(P2[:,1]<1.02),mix((.88,.80,.72),(.70,.60,.54),.5+.5*np.sin(np.hypot(P2[:,0],P2[:,1])*26)))
        for o,x,z,u in STAY: g=ss(f,40+50*u,60+50*u); o.scale=(max(g,1e-3),)*3; o.hide_render=g<=0; 
        t=ss(f,168,236); TU.scale=(max(.05,1.05*t),max(.05,.85*t),max(.05,.95*t)); TU.hide_render=t<.02; dn=np.exp(-((P2[:,0]+1.75)/(.35+.8*t))**4)*np.clip(1-D/(.4+2.2*t),0,1); c=paint(c,dn*t*.75,(.66,.28,.30))
        for o,x,u,s in tcells: g=ss(f,180+40*u,196+40*u); put(o,(-1.75+x*(.95-.35*u),-1.10,.95-1.75*u),(0,x*5,0),max(s*g,1e-3),hide=g<=0)
    setc(FC,c); FC.data.update()
    for C,a,w,u,v in CR:
        t0=(38+44*u) if GT else 24+20*u; g=ss(f,t0,t0+30); end=ss(f,186,212) if GT else ss(f,84,112); q=p if d<6.0 else at(6.0); ang=a+.25*math.sin(f*.03+a); e=A_([q[0]+w*1.02*math.cos(ang),-1.20,q[1]+w*1.18*math.sin(ang)]); s0=A_([q[0]+4.6*np.sign(math.cos(a)),-1.35,q[1]+1.2*v[2]]); pz=lerp(s0,e,g); pz[2]=min(pz[2],TOP-.35); C.at(pz,(0,a*3+.15*math.sin(f*.15+a),0),max(1e-3,(1-end)*min(1,g*3))); hide(C.e,g<=0 or end>.97)
    for o,q,v,rt in BL:
        t0=(172+34*q) if GT else (78+60*q); b=(f-t0)/46.; k=float(np.clip(b,0,1)); s=A_([RTX+.10*v[0],-1.32,TOP-.45+.25*v[2]]); e=A_([RTX+.5+1.7*v[0]+1.6*k*k,-1.4-.5*abs(v[1]),TOP+.95+.45*v[2]]); pp=lerp(s,e,sm(k)); pp[2]=max(pp[2],TOP-.6) ; dr=0 if GT else 4.5*max(0,(f-t0-46)/40.)**1.3; put(o,pp+A_([dr+.03*max(0,f-t0-46),0,0]),rt+f*.04,hide=b<=0 or pp[0]+dr>5)
    TB.set(lambda x:.76+0*x,f); view()
