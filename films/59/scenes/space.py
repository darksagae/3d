# the fluid space between skull and brain. MODE quiet 0-119 loop: clear fluid moves | war 0-239: bacteria leave the vessel, double (20-150), neutrophils pour in (110-215), pus, the brain swells
# MODE treat 0-219: ceftriaxone, walls burst (40-120), dexamethasone, neutrophils go, the fluid clears
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','quiet'); q=R3(5); QT=MD=='quiet'
def S0(x,y=0.): u=((x+.55+.18*np.sin(y*1.7))/2.7+.5)%1-.5; return -2.75+1.45*np.sqrt(np.clip(1-np.abs(u*2)**5,0,1))+.05*np.sin(3*x+y)
ZA=1.86   # arachnoid
nx,nz_=420,170; X=np.linspace(-4.2,4.2,nx); T=np.linspace(0,1,nz_)**1.4; sx=S0(X); Xg=np.repeat(X[:,None],nz_,1); Zg=sx[:,None]-T[None]*(6.6+sx[:,None]); cur=np.column_stack([X,sx]); dep=cKDTree(cur).query(np.column_stack([Xg.ravel(),Zg.ravel()]))[0]; n_=nz(np.column_stack([Xg.ravel(),Zg.ravel()]),1.1,4); lay=np.exp(-((dep-.30)/.05)**2)*.4+np.exp(-((dep-.62)/.07)**2)*.5
gc=np.tile(A_([.84,.54,.50]),(len(dep),1))*(1-.18*lay+.06*n_)[:,None]; gc=paint(gc,sm((dep-.86-.05*n_)/.10),(.93,.84,.72)); cm=vmat('ctx',rough=.42,bump=.15,ns=7,coat=.35,mott=.08); FACE=cmesh('face',np.column_stack([Xg.ravel(),0*dep-.62,Zg.ravel()]),grid(nx,nz_),gc,cm)
YY=np.linspace(-.62,4.4,70); Xt,Yt=np.meshgrid(X,YY,indexing='ij'); tc=np.tile(A_([.86,.52,.48]),(Xt.size,1))*(1+.07*nz(np.column_stack([Xt.ravel(),Yt.ravel()]),2,3))[:,None]; TOPV=np.column_stack([Xt.ravel(),Yt.ravel(),S0(Xt,Yt).ravel()]); TOP=cmesh('pia',TOPV,grid(nx,70),tc,cm)
def slab(z0,z1,col,m,y0=-.62,back=4.4,wav=.02,bone=False):   # flat layer cut at the front
    xs=np.linspace(-4.2,4.2,300); k=40; t=np.linspace(0,1,k); f=lambda z,sd:z+wav*np.sin(2.1*xs+sd); a,b=f(z0,1),f(z1,2); V=np.stack([np.repeat(xs[:,None],k,1),np.full((300,k),y0),a[:,None]*(1-t)+b[:,None]*t],-1).reshape(-1,3); c=np.tile(A_(col),(len(V),1))
    if bone: h=nz(V*[1,0,1],3.2,6); s_=np.exp(-((V[:,2]-(z0+z1)/2)/(.26*(z1-z0)))**4); c=paint(c,np.clip(h*3-.6,0,1)*s_,(.52,.16,.12))
    c=c*(1+.05*nz(V,5,2))[:,None]; o=cmesh('sl',V,grid(300,k)[:,::-1],np.clip(c,0,1),m); o2=[]
    for z,fl in ((a,1),(b,0)): U=np.stack([np.repeat(xs[:,None],2,1),np.repeat(A_([[y0,back]]),300,0),np.repeat(z[:,None],2,1)],-1).reshape(-1,3); g=grid(300,2); o2.append(cmesh('sl2',U,g if fl else g[:,::-1],np.tile(A_(col)*.95,(600,1)),m))
bm=vmat('bone',rough=.55,bump=.3,ns=9,coat=.1,mott=.10); slab(2.36,3.45,(.90,.82,.68),bm,bone=True); slab(1.965,2.35,(.80,.70,.66),vmat('dura',rough=.4,bump=.25,ns=5,coat=.4,mott=.08)); slab(ZA,ZA+.10,(.90,.72,.70),vmat('arac',rough=.35,bump=.1,ns=5,coat=.5,mott=.05))
sk=F_('scalp',(.36,.19,.12),bump=.2,nscale=4,coat=.2); slab(3.455,5.6,(.40,.21,.13),vmat('scl',rough=.45,bump=.2,ns=4,coat=.2,mott=.12))
tm=F_('trab',(.92,.78,.74),coat=.4,bump=.1)
for i in range(44): x=q.uniform(-3.9,3.9); y=q.uniform(.45,3.4); x2=x+q.normal(0,.3); inst(tubed(np.column_stack([np.linspace(x,x2,10),np.linspace(y,y+q.normal(0,.2),10),np.linspace(ZA,S0(np.array([x2]),y)[0]-.02,10)]),q.uniform(.010,.024),tm,6))
VZ=.98; TB=Tube((-7,7),z=VZ,y=-.10,wall=.085,n=2,Rc=.27,sp=1.25,q=.42,seed=3)
EX=[-2.35,-.55,1.05,2.75]   # places where the vessel opens
view=std((.35,-13.0,1.15),(0,0,.1),fs=2.6)
# fluid drops that show the flow
FM=ball(see('csf',(.70,.88,1.),.42,rough=.05,coat=1.),2); FL=[]
for i in range(70): x=q.uniform(-4.2,4.2); FL.append((inst(FM,s=q.uniform(.022,.045)),x,q.uniform(-.6,1.6),q.uniform(.12,.9),q.uniform(0,6.28,2)))
def inspace(x,y,h): lo=S0(np.asarray(x),y)+.12; return lo+(ZA-.14-lo)*h
def clear(p):   # keep out of the vessel
    d=A_([p[1]+.10,p[2]-VZ]); r=np.hypot(*d); return A_([p[0],*(A_([-.10,VZ])+d/max(r,1e-6)*max(r,.74))])
WAR,TR=MD=='war',MD=='treat'
if QT: LY=lymphocyte(.30,3,l=3)
else:
    PM=diplo_me(.078); BA=[]; pos=[]; gen=[6,12,24,48,96,170]
    for g,n in enumerate(gen):
        for i in range(len(pos),n):
            if g==0: x=EX[i%4]+q.normal(0,.15); h=q.uniform(.2,.8); y=-.72+q.uniform(-.06,.05); par=None; t=20+7*i
            else: par=int(q.integers(0,len(pos))); x=float(np.clip(pos[par][0]+q.normal(0,.55),-3.5,3.5)); h=float(np.clip(pos[par][2]+q.normal(0,.3),.04,.96)); y=float(np.clip(pos[par][1]+q.normal(0,.25),-.80,1.2)); t=46+20*(g-1)+q.uniform(0,18)
            pos.append((x,y,h,par,t))
    BP=[clear(A_([x,y,inspace(x,y,h)])) for x,y,h,_,_ in pos]; BA=[(inst(PM),q.uniform(0,6,3)) for _ in pos]
    NN=24; NE=[]; k=0
    while len(NE)<NN and k<4000:
        k+=1; x=q.uniform(-3.5,3.5); y=q.uniform(-.85,-.1); p=clear(A_([x,y,inspace(x,y,q.uniform(.12,.88))])); 
        if all(np.linalg.norm(p-A_(a[1]))>.58 for a in NE): NE.append((neutrophil(q.uniform(.27,.33),seed=k%7,l=3),p,min(EX,key=lambda e:abs(e-x)),108+4.0*len(NE),q.normal(0,.35,3)*A_([.4,1,.5])))
    fb=see('fibr',(.86,.80,.52),1.,rough=.4,coat=.2); fa=fb.node_tree.nodes['Principled BSDF'].inputs['Alpha']; FB=[]
    for i in range(30): x=q.uniform(-3.6,3.6); P=np.cumsum(np.vstack([[x,q.uniform(-.6,.6),0],q.normal(0,.22,(9,3))]),0); h0=q.uniform(.15,.85); P[:,2]=[inspace(a,b,float(np.clip(h0+q.normal(0,.10),.05,.95))) for a,b in P[:,:2]]; P[:,0]=x+(P[:,0]-x)*1.6; Q=_PI(np.linspace(0,1,10),P)(np.linspace(0,1,50)); FB.append(inst(tubed(Q,.012,fb,5)))
    pus=see('pus',(.80,.78,.42),.0,rough=.6,coat=0); xs=np.linspace(-4.2,4.2,200); zt=np.linspace(0,1,14); PU=[]
    for y in (.45,1.6): lo=S0(xs,y); PU.append(obj(np.stack([np.repeat(xs[:,None],14,1),np.full((200,14),y),lo[:,None]*(1-zt)+ZA*zt],-1).reshape(-1,3),grid(200,14)[:,::-1],pus))
    pa=pus.node_tree.nodes['Principled BSDF'].inputs['Alpha']
    if TR:
        cf=beads([[0,0,0],[.06,0,.02],[-.06,0,.03],[.11,0,-.03]],[.038,.034,.034,.03],F_('ceft',(.96,.94,.86),coat=.5),l=2); dx=beads([[0,0,0],[.055,0,.03],[-.055,0,.03],[0,0,.07]],[.034,.032,.032,.03],F_('dexa',(.40,.62,.90),coat=.5),l=2); CF=[(inst(cf),q.uniform(-3.4,3.4),q.uniform(-.75,.6),q.uniform(.1,.9),q.uniform(),q.uniform(0,6,3)) for _ in range(46)]; DX=[(inst(dx),q.uniform(-3.4,3.4),q.uniform(-.8,.3),q.uniform(.1,.9),q.uniform(),q.uniform(0,6,3)) for _ in range(22)]; sh=ball(F_('shr',(.52,.26,.52),coat=.3),1,(1,.6,.8)); BU=[(i,[inst(sh) for _ in range(4)],q.normal(0,1,(4,3))) for i in range(0,len(pos),2)]
FS=[float(o.scale[0]) for o,*_ in FL]
def frame(f):
    if QT: s=0.;g=1.
    elif WAR: s=ss(f,96,206); g=1.
    else: s=1-ss(f,104,200); g=1.
    sw=.17*(ss(f,130,236) if WAR else (1-ss(f,130,216)) if TR else 0); red=(ss(f,100,190) if WAR else 1-ss(f,110,210) if TR else 0)
    TB.set(lambda x:.36+.10*red+.012*np.sin(2*np.pi*f/30.),f,v=1.,T=40)
    V=np.column_stack([Xg.ravel(),0*dep-.62,(Zg+sw*(1-T[None]**.5)).ravel()]); setv(FACE,V); W=TOPV.copy(); W[:,2]+=sw; setv(TOP,W); setc(FACE,paint(gc,red*.55*np.exp(-(dep/.42)**2),(.74,.16,.13))); setc(TOP,paint(tc,red*(.45+.3*nz(TOPV[:,:2],2.2,5)),(.74,.15,.13))); FACE.data.update(); TOP.data.update()
    view((.35+.25*math.sin(2*np.pi*f/(120 if QT else 240)),-11.6+(0 if QT else 1.0*ss(f,0,60)),.75),(0,0,-.05),)
    for i,(o,x,y,h,p) in enumerate(FL):
        X_=(x+5.2+10.4*((f/120.)*(1 if i%3 else 2)%1))%10.4-5.2; pt=clear(A_([X_,y,inspace(X_,y,h)+.05*math.sin(2*np.pi*f/120+p[0])])); put(o,pt,s=o.scale[0] if 0 else FS[i]*(1-(0 if QT or i%2 else ss(s,.2,.8)))+1e-4)
    if QT: X_=(f/120.*10.4+2)%10.4-5.2; LY.at(A_([X_,-.75,inspace(X_,-.75,.35)]),(0,.4*math.sin(2*np.pi*f/120),0)); return
    if WAR or TR:
        for i,((x,y,h,par,t),(o,r_)) in enumerate(zip(pos,BA)):
            p1=BP[i]+A_([0,0,sw*.35])+.03*A_([math.sin(f*.09+i),0,math.cos(f*.08+i)])
            if WAR:
                if par is None: e=EX[i%4]; a=ss(f,t-20,t); b=ss(f,t-4,t+20); p0=A_([e-1.4,-.30,VZ]); p=(p0*(1-a)+A_([e,-.60,VZ-.38])*a)*(1-b)+p1*b; put(o,p,r_+A_([.02,.015,.01])*f,1.)
                else: a=ss(f,t,t+16); put(o,(BP[par]+A_([0,0,sw*.35]))*(1-a)+p1*a,r_+A_([.02,.015,.01])*f,max(min(1,a*2.2),.02),hide=f<t)
            else: td=40+80*((i*.618)%1); w=ss(f,td-14,td); put(o,p1,r_,max((1+.55*w)*(1-ss(f,td,td+6)),.01),hide=f>=td+6)
        for n,(c,p,e,t,r_) in enumerate(NE):
            hd=A_([e,-.62,VZ-.10])
            if WAR: a=ss(f,t-60,t-6); b=ss(f,t,t+34); P0=A_([e-7.4,-.40,VZ]); P1=(P0*(1-a)+hd*a)*(1-b)+(p+A_([0,0,sw*.3]))*b; vis=f>t-60
            else: b=ss(f,108+2.4*n,138+2.4*n); a=ss(f,136+2.6*n,186+1.4*n); P1=((p+A_([0,0,sw*.3]))*(1-b)+hd*b)*(1-a)+A_([e+7.4,-.40,VZ])*a; vis=a<.97
            c.at(P1+.03*A_([math.sin(f*.07+n),0,math.cos(f*.06+n)]),r_+A_([0,.25,0])*math.sin(f*.03+n)); hide(c.e,not vis)
        pa.default_value=.38*s; [hide(o,s<.01) for o in PU]
        for i,o in enumerate(FB): k=ss(f,140,205) if WAR else 1-ss(f,120,190); fa.default_value=float(k); put(o,s=1.,hide=k<.01)
    if TR:
        for o,x,y,h,u,r_ in CF: a=ss(f,2+30*u,34+34*u); e=min(EX,key=lambda t:abs(t-x)); p=A_([e-3.4*(1-a)*(1 if x>0 else 1),-.55,VZ])*(1-ss(f,20+30*u,46+34*u))+clear(A_([x,y,inspace(x,y,h)]))*ss(f,20+30*u,46+34*u); out=ss(f,170,210); put(o,p+A_([5*out*(1 if x>0 else -1),0,0]),r_+f*.02)
        for o,x,y,h,u,r_ in DX: a=ss(f,30+30*u,62+34*u); e=min(EX,key=lambda t:abs(t-x)); b=ss(f,50+30*u,80+34*u); out=ss(f,176,214); put(o,A_([e-3.4*(1-a),-.55,VZ])*(1-b)+clear(A_([x,y,inspace(x,y,h)]))*b+A_([5*out*(1 if x>0 else -1),0,0]),r_+f*.02)
        for i,P,D in BU:
            td=40+80*((i*.618)%1)
            for o,d in zip(P,D): u=(f-td)/40.; put(o,BP[i]+A_([0,0,sw*.35])+d*.16*np.clip(u,0,1)**.6,d*3+u,.045*(1-ss(u,.5,1))+1e-3,hide=not 0<=u<1)
