# the lining of the nose and throat. Pairs of bacteria sit on it and do no harm (0-70); a few slip through between the cells (70-130) and enter a vessel (120-159). 0-159
exec(open(HERE+'/lib.py').read()); q=R3(6); NC_=8; WC=1.02; X0=-(NC_-1)/2*WC; BASE,TOPZ=-1.35,.95
cm=F_('ncel',(.88,.58,.52),bump=.2,nscale=6,mottled=.12,coat=.35); nm=F_('nnuc',(.44,.20,.42),bump=.3,nscale=7); cl_=F_('cil',(.96,.74,.66),bump=0,coat=.4)
def cellmesh(m,w=WC*.485,z0=BASE,z1=TOPZ,y0=-.55,y1=.60):
    a=np.linspace(0,2*np.pi,64); sq=lambda c:np.sign(c)*np.abs(c)**.34; z=np.linspace(z0,z1,28); e=np.clip(np.minimum(z-z0,z1-z)/.15,0,1); k=(.80+.20*np.sqrt(1-(1-e)**2))[:,None]; A,Z=np.meshgrid(a,z,indexing='xy'); V=np.stack([w*k*sq(np.cos(A)),(y0+y1)/2+(y1-y0)/2*k*sq(np.sin(A)),Z],-1).reshape(-1,3); n0=len(V); V=np.vstack([V,[[0,(y0+y1)/2,z0],[0,(y0+y1)/2,z1]]]); F=grid(28,64); F=np.vstack([F[:,[0,1,2]],F[:,[0,2,3]]]); j=np.arange(63); return data(V,np.vstack([F,np.column_stack([j+1,j,0*j+n0]),np.column_stack([j+27*64,j+1+27*64,0*j+n0+1])]),m)
CM=cellmesh(cm); NU=ball(nm,3,(.24,.15,.32),b=.04); GOB=[2,6]; gm=F_('gob',(.80,.84,.62),coat=.6); CI=[]; CE=[]
for i in range(NC_):
    for row,y in ((0,0.),(1,1.25),(2,2.5)):
        x=X0+i*WC+.12*row; e=empty((x,y,0)); inst(CM,par=e); inst(NU,(0,-.48,-.55),par=e); CE.append((e,x,row))
        if i in GOB and row==0: [inst(ball(gm,3),(q.uniform(-.24,.24),-.47,q.uniform(.0,.72)),s=q.uniform(.08,.13),par=e) for _ in range(11)]
        else:
            for px in np.linspace(-.38,.38,6):
                for py in np.linspace(-.42,.44,4): CI.append((inst(tubed([[0,0,0],[0,0,.22],[.05,0,.42]],.018,cl_,5),(x+px,y+py,TOPZ-.03)),x+px))
mu=see('muc',(.78,.88,.80),.20,rough=.08,coat=1.); xs=np.linspace(-4.6,4.6,80); ys=np.linspace(-.62,3.4,20); Mx,My=np.meshgrid(xs,ys,indexing='ij'); MU=obj(np.column_stack([Mx.ravel(),My.ravel(),0*Mx.ravel()+1.72]),grid(80,20),mu)
obj(np.stack([np.repeat(np.linspace(-6,6,60)[:,None],14,1),np.repeat(np.linspace(-.6,3.4,14)[None],60,0),0*np.zeros((60,14))+BASE-.07],-1).reshape(-1,3),grid(60,14)[:,::-1],F_('bm',(.92,.74,.52),bump=.2)); collagen(30,(-6,6),(.3,2.6),(-5.6,BASE-.3),5); VZ=-3.35; TB=Tube((-7,7),z=VZ,y=.25,n=3,Rc=.36,sp=1.7,q=.5,seed=4)
DP=[]; HB=[]
for i in range(26): x=float(q.uniform(-3.5,3.5)); DP.append((diplo(.105,cap=True),A_([x,q.uniform(-.62,.2),1.52+q.uniform(0,.45)]),q.uniform(0,6,3),q.uniform(0,6.28)))
gx=[X0+2.5*WC,X0+4.5*WC,X0+5.5*WC]; GO=[(i,gx[i%3],62+9*i) for i in range(6)]; view=std((.35,-13.0,1.25),(0,0,-.75),fs=2.6)
def frame(f):
    view((.35,-13.0+.7*ss(f,40,120),1.25-.2*ss(f,60,130)),(0,0,-.55-.35*ss(f,60,130))); TB.set(lambda x:.86+0*x,f,v=1.,T=40)
    for o,x in CI: o.rotation_euler=(0,.42*math.sin(f*2*np.pi/20.-x*1.1),0)
    op=ss(f,58,78)*(1-ss(f,146,158))
    for e,x,row in CE: d=sum(np.sign(x-g)*np.exp(-((x-g)/.75)**2) for g in gx) if row==0 else 0; e.location.x=x+.10*op*d
    setv(MU,np.column_stack([Mx.ravel(),My.ravel(),1.72+.05*np.sin(1.4*Mx.ravel()-f*2*np.pi/80)+.03*np.sin(2.2*My.ravel()+f*2*np.pi/80)]))
    for i,(e,p,r,h) in enumerate(DP):
        w=A_([.05*math.sin(f*.06+h),0,.03*math.cos(f*.05+h)])
        for k,g,t in GO:
            if k==i: 
                K=A_([p,[g,-.60,1.35],[g,-.62,.6],[g,-.62,-1.0],[g+.1,-.62,-1.9],[g+.35,-.45,VZ+1.0],[g+.8,-.40,VZ+.35],[g+2.2,-.35,VZ+.1],[g+4.6,-.35,VZ]]); u=np.clip((f-t)/74.,0,1); q_=_PI(np.linspace(0,1,len(K)),K)(u); w=w*(1-ss(u,0,.1)); p=q_; r=r*(1-ss(u,0,.12))+A_([0,1.57,0])*ss(u,0,.12)
        shift(e,p+w,r)
