# wall of a spleen sinus with its narrow slits (0-160). above: the cords with a macrophage, below: the way back into the blood. MODE=well: soft cells pass. MODE=sickle / MODE=ball: stiff cells are stopped and eaten
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','well'); r=R3(6); ZW=-.55; W=1.62; SX=[-3.24,-1.62,0,1.62,3.24]
wm=F_('stv',(.86,.50,.44),bump=.3,nscale=5,coat=.25); nu_=F_('enu',(.42,.17,.38),bump=.3); v,fc=ico(5); BAR=data(np.sign(v)*np.abs(v)**.72*A_([.60,2.9,.27])*(1+.03*nz(v,3,4))[:,None],fc,wm)
for i in range(-4,5): x=(i+.5)*W; inst(BAR,(x,1.25,ZW)); inst(ball(nu_,3,(.26,.10,.13)),(x,-1.62,ZW+.02)); 
rg=F_('rng',(.90,.74,.60),bump=.2,coat=.2); [tube(np.column_stack([np.linspace(-7,7,60),np.full(60,y),ZW-.30+.03*np.sin(np.linspace(0,30,60))]),.05,rg,8) for y in (-.9,.3,1.5,2.7)]
# cords: net of thick strands behind
tis=F_('cord',(.66,.28,.26),bump=.6,nscale=2.4,mottled=.4,coat=.1)
for i in range(20): a=A_([r.uniform(-6,6),r.uniform(3.4,5.6),r.uniform(.6,6.5)]); d=r.normal(0,1,3)*[1,.2,.8]; d/=np.linalg.norm(d); q=np.linspace(-4.5,4.5,40); tube(a+np.outer(q,d)+np.column_stack([.4*np.sin(q*1.3+i),.2*np.cos(q),.4*np.cos(q*1.1+i)]),r.uniform(.22,.45),tis,12)
RR=.66; vm=RVM(); mk=lambda c=1.:cmesh(f'sl{r.integers(1e9)}',DISC*RR,RF,np.tile(RCOL*c,(len(DISC),1)),vm)
def gate(V,x,z,sx,k=1.):   # inside the slit the cell becomes narrow and long
    Z=V[:,2]+z; g=np.exp(-((Z-ZW)/.42)**2)*k; X=V[:,0]+x; X=sx+(X-sx)*(1-.80*g); Y=V[:,1]*(1-.1*g); return np.column_stack([X,Y,Z])
SEL=SIK*RR*.98 if MD=='sickle' else SPH*RR*.80
PASS=[]; n=16
for i in range(n): PASS.append((mk(),SX[[1,3,0,2,4][i%5]],-46+i*13.,r.uniform(0,6,3),r.uniform(-1,1),r.uniform(-.55,.35)))
if MD!='well': PASS=[p for i,p in enumerate(PASS) if i%5 in (0,2,4)]
BAD=[]
if MD!='well':
    for i in range(6): BAD.append((mk(.8 if MD=='sickle' else 1.05),[0,1.62,-1.62,0,1.62,0][i],-24+i*26,r.uniform(0,6,3),r.uniform(-1,1)))
    for i in range(3): BAD.append((mk(.8 if MD=='sickle' else 1.05),[-3.24,3.24,-1.62][i],-40-i*3,r.uniform(0,6,3),99))
MP=A_([-1.75,.35,2.75]) ; MC=macrophage(1.45,3,rough=.05,feet=(((-.9,0,.35),.2,.05),((.4,0,.95),.2,.05),((-.6,0,-.8),.2,.05)),gran=((F_('mg',(.52,.30,.50)),24,.03,.06),),nuc=((-.30,.28,.32,.25,.5),)); put(MC.e,MP)
ES=[(inst(rbcd(.55)),r.uniform(-8,8),r.uniform(.6,2.6),r.uniform(-4.8,-2.3),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(26)]
fog(6.4,.35); view=std((.7,-12.2,1.9),(.05,0,.35),fs=1.6)
def frame(f):
    act=[]
    for o,sx,t0,rt,a,y in PASS:
        d=f-t0; 
        if d<0: z=5.6-0*d; 
        z=float(np.interp(d,[-10,0,34,56,76,130],[6.4,5.4,.9,-.55,-1.9,-2.9])); x=sx+1.3*a*max(0,(z-.9)/4.5); dr=max(0,d-70); X=x+.0011*dr*dr+.0*dr; u=cl((z-.6)/2.4); ca=math.cos(rt[1]*u); 
        E=Euler((rt[0]*u,rt[1]*u+.012*f*0,rt[2]*u+1.05*(1-u)*(1 if z>-1.6 else cl(1+(z+1.6)/1.)))); V=DISC*RR@A_(E.to_matrix()).T; setv(o,gate(V,x,z,sx)+A_([X-x,y,0])); o.hide_render=bool(d<-8 or X>7)
    for i,(o,sx,t0,rt,a) in enumerate(BAD):
        d=f-t0; d=min(d,60+26) if a==99 else d
        z=float(np.interp(d,[-10,0,34,48,60],[6.4,5.4,.62,.10,.16])); push=.07*math.sin(d*.35)*(1-cl((d-84)/10.))*(d>48); x=sx+(0 if a==99 else 1.1*a)*max(0,(z-.4)/5.); g=ss(d,88,118) if a!=99 else 0; u=cl((z-.3)/2.6); R_=A_(Euler((rt[0]*u,rt[1]*u+(1.1 if MD=='sickle' else 0)*(1-u),rt[2]*u)).to_matrix())
        V=SEL@R_.T; V=gate(V,x,z+push,sx,.45*(1-g)); home=MP+A_([.30+.18*(i%2),-.62,-.35+.32*(i%3-1)]); C=A_([x,-.35,z+push]); P0=V-A_([x,0,z+push]); dig=ss(d,122,165) if a!=99 else 0; pos=C*(1-g)+home*g+A_([0,-.5*math.sin(np.pi*g),0]); setv(o,P0*(1-.45*g*0-.6*dig)+pos); o.hide_render=bool(d<-8 or dig>.99)
        if a!=99: act.append((sx,z,ss(d,66,88)*(1-ss(d,100,122))))
    def mf(V):   # an arm reaches down to the stopped cell and takes it
        W=V*(1+.012*math.sin(f*.09))
        for sx,z,k in act:
            if k<.002: continue
            t=A_([sx,-.3,.35])-MP; L_=np.linalg.norm(t); u=t/L_; n=V/(np.linalg.norm(V,axis=1)[:,None]+1e-9); ang=np.arccos(np.clip(n@u,-1,1)); rr=np.linalg.norm(V,axis=1)/1.45; W=W+u[None]*((L_-1.45-.25)*np.exp(-(ang/.30)**2)*np.clip(rr*1.5-.5,0,1)*k)[:,None]
        return W
    MC.deform(mf)
    for o,x,y,z,rt,sp in ES: X_=-7.5+(x+8+f*.06*sp)%16; put(o,(X_,y,z),rt+X_*.4)
