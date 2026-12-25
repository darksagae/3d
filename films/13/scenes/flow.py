# smallest vessel. MODE=well: soft red cells fold and pass one by one (loop 0-119). MODE=block: sickle cells jam in the narrow part, the tissue behind loses its oxygen (0-180)
exec(open(HERE+'/lib.py').read()); BL=os.environ.get('MODE')=='block'; r=R3(5); Z0=.65
RAD=lambda x:.56+.72*sm((np.abs(x-.2)-1.0)/2.6)
TV=Tube(x=(-7,7),z=Z0,y=-.1,wall=.13,m=F_('ti',(.84,.40,.34),bump=.3,nscale=4),m2=F_('to',(.80,.50,.44),bump=.3,nscale=4)); TV.set(RAD); nu_=F_('enu',(.42,.17,.38),bump=.3)
for x,s in ((-4.6,1),(-2.5,-1),(-.3,1),(2.1,-1),(4.3,1)): R_=float(RAD(A_(x))); inst(ball(nu_,3,(.42,.22,.09)),(x,-.16,Z0+s*(R_+.05)),(0,-s*.25*np.sign(x-.2)*(abs(x-.2)>1.1),0))
# tissue: rows of long cells above and below, their colour shows how much oxygen they get
tm=vmat('tis',rough=.5,bump=.3,ns=7,coat=.15); TS=[]; vb,fb=ico(4)
for row,(dz,yy) in enumerate(((1.02,.25),(1.72,.6),(2.42,.95),(3.12,1.3),(3.82,1.6))):
    for s in (-1,1):
        for x in np.arange(-6.4,6.6,2.05): x=x+1.0*(row%2)+r.uniform(-.1,.1); zc=Z0+s*(float(RAD(A_(x)))*.62+.30+dz*.98); V=np.sign(vb)*np.abs(vb)**.85*A_([1.04,.50,.36])*(1+.05*nz(vb,3,int(row*7+x*3+50)))[:,None]; o=cmesh(f'ts{len(TS)}',V,fb,np.tile(A_([.80,.42,.38]),(len(V),1)),tm); put(o,(x,yy,zc),(0,-s*.22*np.tanh((x-.2)*.8)*(row<3),0)); inst(ball(nu_,3,(.26,.12,.14)),(x,yy-.44,zc)); TS.append((o,x,row,nz(vb,2.5,3)))
o2=O2(.07); OX=[(inst(o2),r.uniform(-5.2,5.2),(-1)**i,r.uniform(),r.uniform(0,6,3),r.uniform(-.7,-.2)) for i in range(110)]
def squeeze(V,R,x):   # V: disc with its axis along x. soft cell bends like a parachute
    q=np.hypot(V[:,1],V[:,2]); k=min(1.,float(RAD(A_(x)))*.88/R); t=1-k; return np.column_stack([V[:,0]*(1+.9*t)-1.75*t*(q/R)**2*R+.6*t*R,V[:,1]*k,V[:,2]*k])
AX=np.column_stack([DISC[:,1],DISC[:,0],DISC[:,2]]); FA=RF[:,::-1]; SP=1.75; RR=.98; vm=RVM(); mk=lambda V:cmesh(f'fl{r.integers(1e9)}',V,FA,np.tile(RCOL,(len(V),1)),vm)
view=std((.8,-12.2,1.8),(.1,0,.35),fs=1.5)
if not BL: CL=[mk(AX*RR) for _ in range(9)]
else:
    N=17; CL=[]; SKV=np.column_stack([SIK[:,0],SIK[:,1],SIK[:,2]])
    for i in range(N): sk=i%4!=3; CL.append((cmesh(f'bl{i}',SIK*.92 if sk else DISC*.92,RF,np.tile(RCOL*(.72 if sk else 1),(len(SIK),1)),vm),sk,r.uniform(0,6,3),r.uniform(-1,1),r.uniform(-1,1)))
    PRE=[mk(AX*RR) for _ in range(5)]
def frame(f):
    if not BL:
        for i,o in enumerate(CL): x=-7.9+(i*SP+f*SP/40.)%(9*SP); setv(o,squeeze(AX*RR,RR,x)); put(o,(x,.05,Z0),(f*2*np.pi/120*0,0,0))
    else:
        for i,o in enumerate(PRE): x=-.6+i*1.75+f*.045+.0004*f*f; setv(o,squeeze(AX*RR,RR,x)); put(o,(x,.05,Z0),hide=x>7.4)
        for i,(o,sk,rt,a,b) in enumerate(CL):   # queue: the first jams in the neck, the others pile up behind
            lane=(i%3)-1 if i>2 else 0; xs=.15-(.62*i if i<3 else 1.6+.44*(i-3)); t1=18+i*8.6; d=t1-f; x=xs-(.085*(d+18) if d>0 else .085*18*math.exp(d/18.)); w=float(RAD(A_(x))); lim=max(0,w-.42); z=Z0+lane*lim*.95+.05*b; tr=.02*math.sin(f*.25+i)*(1 if d<0 else 0); u=cl(1-max(0,d)/40.); put(o,(x+tr,-.05+.32*a*lim,z),A_([.5*b,.0,0])*u+A_([0,.35*a+(0 if sk else .3),0])*u+rt*(1-u),hide=x<-7.6)
    st=ss(f,60,165) if BL else 0
    for o,x,row,n in TS:
        far=sm((x+1.2+.25*row)/1.4) if BL else 0; k=st*far; c=A_([.80,.42,.38])*(1-k)+A_([.36,.27,.42])*k; setc(o,np.clip(c[None]*(1+.06*n)[:,None],0,1))
    for o,x,s,u,ph,y in OX:
        T=60. if not BL else 60.; q=(f/T+u); lap=math.floor(q); h=q%1; born=(lap-u)*T; ok=(not BL) or x<-1.6 or born<34+ (x+1.6)*7; R_=float(RAD(A_(x))); put(o,(x+.35*math.sin(2*np.pi*h+ph[0]) if BL else x+.30*math.sin(2*np.pi*h+ph[0]),y,Z0+s*(R_*.5+2.6*h)),ph+2*np.pi*h*np.array([1,0,1]),s=math.sin(np.pi*h)**.5+1e-3,hide=not ok)
