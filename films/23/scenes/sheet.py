# the skin edge from the side: basal cells flatten and crawl under the scab, meet, stop, and build the layers again. 0..200
r=R3(2); view=std((.4,-13.2,2.2),(0,0,.35)); W0=1.75
mb=F_('kmb',(.50,.26,.20),bump=.35,nscale=5); cb=F_('kcb',(.74,.44,.34),rough=.55,coat=.1); m2=F_('km2',(.70,.42,.34),bump=.35); c2=F_('kc2',(.88,.62,.50),rough=.55,coat=.1); nk=F_('knu',(.30,.10,.28),bump=.35,nscale=6)
def kc(k,i,l=4): return Cell(.5,30+i%9,mem=mb if k==0 else m2,cyt=cb if k==0 else c2,nucm=nk,nuc=((0,0,.42,.40,0),),rough=.05,l=l,cut=-.45,squash=(1,1,1),gran=((F_('mel',(.12,.05,.03)),16 if k==0 else 0,.035,.055),))
def wob(x): return .07*np.sin(x*1.7)+.04*np.sin(x*4.1)
S_=[]   # resting stacks on both sides: (cell,x,row)
for sg in (-1,1):
    for row in range(4):
        for i in range(3 if row==0 else 0,6): S_.append((kc(row,i+row*7+(sg>0)*3),sg*(W0+.42+i*.86+(row%2)*.43),row,sg,i))
CR=[(kc(0,50+i*2+(sg>0)+j*5),sg,i,j) for j in (0,1) for sg in (-1,1) for i in range(3)]       # the crawling sheet, three cells each side
NW=[(kc(row,70+i+row*9),-1.305*(1 if row==2 else 1.333)+.87*i,row,i) for row in (1,2,3) for i in range(4 if row==2 else 5)]   # layers built after they meet
horn=F_('horn',(.42,.25,.16),rough=.65,bump=.5,nscale=9,coat=.05); LX=np.linspace(0,1,60)
def slab(x0,x1,z0,z1,m,seed,ed=.5):
    X=np.linspace(x0,x1,90); Y=np.linspace(-1.25,4,24); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); u=(X-x0)/(x1-x0); e=np.clip(np.minimum(u,1-u)*(x1-x0)/ed,0,1)**.5 if ed else np.ones(90); q=np.stack([Xg,Yg],-1).reshape(-1,2); mid=(z0+z1)/2; T=mid+(z1-mid)*e[:,None]+.10*nz(q,2.2,seed).reshape(Xg.shape)*e[:,None]; B=mid+(z0-mid)*e[:,None]+.05*nz(q,2.,seed+1).reshape(Xg.shape)*e[:,None]; V=np.vstack([np.stack([Xg,Yg,T],-1).reshape(-1,3),np.stack([Xg,Yg,B],-1).reshape(-1,3)]); g=grid(90,24); n=90*24; fr=np.arange(90)*24; cap=np.column_stack([fr[:-1],fr[:-1]+n,fr[1:]+n,fr[1:]]); return obj(V,np.vstack([g[:,::-1],g+n,cap]),m)
sq=ball(horn,3,(.62,.85,.050),b=.06,fr=3); SQ=[]
for k in range(5):
    for j in range(3):
        for i in range(-9,10): x=i*.84+(k%2)*.42+j*.2; SQ.append((inst(sq,(x,-.55+j*1.3,2.47+.075*k+.04*math.sin(x*1.7)),(r.normal(0,.05),r.normal(0,.05),r.uniform(0,3))),abs(x)<W0+.10,k,abs(x)))
scabm=F_('scab',(.17,.028,.018),rough=.75,bump=.9,nscale=5,mottled=.45,coat=.05); SCB=slab(-2.05,2.05,.62,2.62,scabm,3,.75)
dk=F_('dkr',(.24,.03,.02),rough=.6,coat=.05); DR=[inst(rbcd(.22,dk),(x,-1.27,1.62+.55*z),r.uniform(0,6,3)) for x,z in zip(r.uniform(-1.35,1.35,46),r.uniform(-1,1,46))]
collagen(130,(-8,8),(-.9,4),(-6.6,-1.1),4); fm=F_('fibn',(.90,.76,.52),coat=.1); FB=[]
for i in range(90): w=np.linspace(0,1,16)[:,None]; q0,q1=[A_([r.uniform(-2.6,2.6),r.uniform(-1.1,1.5),r.uniform(-1.6,-.12)]) for _ in (0,1)]; tube(q0*(1-w)+q1*w+np.sin(np.pi*w)*r.normal(0,.2,3)*[1,1,.3],r.uniform(.012,.028),fm,5)
bm=F_('bmz',(.88,.66,.62),rough=.45,coat=.2)
for sg in (-1,1): X=np.linspace(W0-.05,8,40)*sg; tube(np.column_stack([X,-1.0+0*X,-.08+wob(X)]),.05,bm,8)
NB=[None]
gr=ball(F_('grl',(.74,.16,.12),coat=.3),4,(3.0,1.4,.9),b=.12,fr=3); 
def frame(f):
    adv=ss(f,14,104); gw=ss(f,118,176)
    for c,x,row,sg,i in S_: z=.36+row*.58+wob(x)*(row<2); c.at((x,-.35+.12*(row%2),z),sc=1.); c.e.scale=(.98-.0*row,1.,.80-.09*row)
    lead=W0*(1-adv); span=(W0+3*.86-lead)/3; dv=ss(f,112,140)
    for c,sg,i,j in CR:      # three edge cells on each side stretch out and crawl; later each divides in two
        fl=ss(f,6,40)*(1-ss(f,132,172)); h=.98*.82*(1-.50*fl); w=span*(1-.5*dv); x=sg*(lead+span*(i+.5))+(j-.5)*span*.5*dv; c.at((x,-.52+.03*j,h*.5-.02+.02*math.sin(f*.3+i)*(adv<.99)*(f>6)+wob(x)*.5)); c.e.scale=(w*1.03,1.,h); hide(c.e,j==1 and dv<=0)
    for c,x,row,i in NW:
        t0=116+row*13+abs(x)*4.; u=ss(f,t0,t0+28); z1=.36+row*.58; c.at((x,-.35+.12*(row%2),.50*(1-u)*0+(z1-.5)*u+.5)); c.e.scale=(.98*max(u,1e-3)**.6,1.,(.80-.09*row)*max(u,1e-3)); hide(c.e,u<=.02)
    for o,new,k,ax in SQ:
        if new: u=ss(f,168+3*k,186+3*k); put(o,s=(max(u,1e-3),)*3,hide=u<=0)
    lift=.62*ss(f,122,172); go=ss(f,172,200); SCB.location=(1.2*go,0,lift*2.1+3.2*go); SCB.rotation_euler=(0,.35*go,0); 
    for o in DR:
        if not hasattr(frame,'d'): frame.d={}
        p=frame.d.setdefault(o.name,tuple(o.location)); o.location=(p[0]+1.2*go,p[1],p[2]+lift*2.1+3.2*go); 
    if NB[0]: bpy.data.objects.remove(NB[0]); NB[0]=None
    b=ss(f,96,150)
    if b>.02: X=np.linspace(-W0,W0,60); X=X[np.abs(X)>=W0*(1-b)-.01]; NB[0]=None
    if b>.02 and b<.98: pass
    if b>=.02: X=np.linspace(-W0,W0,60); NB[0]=tube(np.column_stack([X,-1.0+0*X,-.08+wob(X)*.4]),.05*b,bm,8)
