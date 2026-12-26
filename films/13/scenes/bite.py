# close to one slit of the spleen (0-160): the cell slips through, the hard brown lump does not. it is pinched out with a piece of the cell
exec(open(HERE+'/lib.py').read()); r=R3(6); ZW=.95; wm=F_('stv',(.86,.50,.44),bump=.3,nscale=4,coat=.25); nu_=F_('enu',(.42,.17,.38),bump=.3); v,fc=ico(5); B=data(np.sign(v)*np.abs(v)**.74*A_([1.42,3.0,.42])*(1+.03*nz(v,3,4))[:,None],fc,wm)
for x in (-4.92,-1.64,1.64,4.92): inst(B,(x,1.6,ZW)); inst(ball(nu_,3,(.55,.14,.20)),(x,-1.36,ZW+.02))
rg=F_('rng',(.90,.74,.60),bump=.2,coat=.2); [tube(np.column_stack([np.linspace(-7,7,60),np.full(60,y),ZW-.46+.04*np.sin(np.linspace(0,30,60))]),.07,rg,8) for y in (-.75,1.2,3)]
tis=F_('cord',(.66,.28,.26),bump=.6,nscale=2.4,mottled=.4,coat=.1)
for i in range(12): a=A_([r.uniform(-5,5),r.uniform(4,5.6),r.uniform(2.6,6.5)]); d=r.normal(0,1,3)*[1,.2,.8]; d/=np.linalg.norm(d); q=np.linspace(-4.5,4.5,40); tube(a+np.outer(q,d)+np.column_stack([.4*np.sin(q*1.3+i),.2*np.cos(q),.4*np.cos(q*1.1+i)]),r.uniform(.3,.55),tis,12)
MC=macrophage(1.7,3,rough=.05,feet=(((-.9,0,.35),.2,.05),((-.6,0,-.6),.2,.05)),gran=((F_('mg',(.52,.30,.50)),24,.03,.06),),nuc=((-.30,.28,.32,.25,.5),)); MP=A_([-1.9,.5,3.35]); put(MC.e,MP)
RR=1.12; C=RC(RR); vl,fl=ico(4); lm=F_('hz',(.20,.095,.035),rough=.6,bump=.6,nscale=9,coat=.15); LMP=obj(vl*(1+.16*nz(vl,3,2))[:,None]*.23,fl,lm); PC=cmesh('pce',vl,fl,np.tile(RCOL,(len(vl),1)),RVM()); PV=vl*(1+.05*nz(vl,3,7))[:,None]
ES=[(inst(rbcd(.8)),r.uniform(-8,8),r.uniform(1.,3.),r.uniform(-3.8,-1.2),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(17)]; fog(6.4,.3); view=std((.7,-12.2,2.1),(0,0,.65),fs=1.6)
def frame(f):
    z=float(np.interp(f,[0,34,62,84,96,120,160],[3.05,2.05,ZW+.1,ZW-.86,ZW-1.0,ZW-1.75,ZW-2.15])); cutp=ss(f,88,96); x=max(0,f-96)**2*.0004
    V=DISC*A_([1,1,1]); T=A_([0,0,1.]); b=ss(f,60,92); lim=.50; top=1.06-np.sqrt(np.clip(lim*lim-V[:,0]**2,0,None)); in_=np.abs(V[:,0])<lim; dz=np.where(in_,np.clip(V[:,2]-top,0,None),0); V[:,2]-=dz*b*.97   # the bite
    W=V*RR; Z=W[:,2]+z; g=np.exp(-((Z-ZW)/.52)**2); X=W[:,0]*(1-.86*g); Y=W[:,1]*(1+.25*g); C.shape(np.column_stack([X,Y,Z-z])/RR); C.put((x,-.35,z),(0,.0,0)); 
    zl=max(z+RR*.80,ZW+.66); up=ss(f,112,156); p=A_([0,-.35,zl])*(1-up)+(MP+A_([.35,-.75,-.45]))*up+A_([0,-.35*math.sin(np.pi*up),0]); put(LMP,p+A_([0,-.13,0]),(.01*f,.02*f,0)); k=ss(f,56,92); st=(1-cutp)*k; P=PV*A_([.335,.27,.335]); lo=P[:,2]<0; P[:,2]=np.where(lo,P[:,2]*(1+2.0*st),P[:,2]); P[:,0]*=np.where(lo,1-.75*st*np.clip(-P[:,2]/.8,0,1),1); setv(PC,P*A_([k,k,k])*1.0+1e-4*PV); put(PC,p,hide=k<.01)
    def mf(V_):
        a=ss(f,92,116)*(1-ss(f,118,154)); t=A_([0,-.35,ZW+.75])-MP; L_=np.linalg.norm(t); u=t/L_; n=V_/(np.linalg.norm(V_,axis=1)[:,None]+1e-9); an_=np.arccos(np.clip(n@u,-1,1)); rr=np.linalg.norm(V_,axis=1)/1.7; return V_*(1+.012*math.sin(f*.09))+u[None]*((L_-1.7-.28)*np.exp(-(an_/.30)**2)*np.clip(rr*1.5-.5,0,1)*a)[:,None]
    MC.deform(mf)
    for o,x_,y,z_,rt,sp in ES: X_=-8+(x_+8+f*.06*sp)%16; put(o,(X_,y,z_),rt+X_*.4)
