# MODE=calm: whole vessel, red cells and quiet platelets (loop 0..119). MODE=cut: the wall is cut (6-24), blood runs out, the muscle tightens (50-110), the stream slows (0-160)
exec(open(HERE+'/lib.py').read()); CU=os.environ.get('MODE')=='cut'; r=R3(6); Z0=-.75; R0=1.28
li=F_('li',(.88,.46,.40),bump=.25,nscale=4,coat=.3); mu=F_('mu',(.62,.17,.15),bump=.45,nscale=9); nu_=F_('enu',(.40,.16,.36),bump=.3); NU=60; NT=70; TH=np.linspace(0,np.pi,NT)
def outline(a,b): th=np.concatenate([TH,TH[::-1],TH[:1]]); rr=np.concatenate([np.full(NT,a),np.full(NT,b),[a]]); return th,rr
SH=[]
for sg in (-1,1):
    for a,b,m in ((0,.10,li),(.10,.46,mu)):
        th,rr=outline(a,b); n=len(th); g=grid(NU,n); g=g if sg<0 else g[:,::-1]; cap=np.column_stack([np.arange(NT-1),np.arange(NT-1)+1,2*NT-2-np.arange(NT-1),2*NT-1-np.arange(NT-1)]); cap=cap if sg>0 else cap[:,::-1]; SH.append((sg,th,rr,obj(np.zeros((NU*n,3)),np.vstack([g,cap]),m)))
UU=np.linspace(0,1,NU)**1.7*7
def warp(x,th,rad,g,sg):   # opening of the wound: wide at the top, closed at the back below
    op=np.clip(1-th/2.0,0,1)**.8; e=np.exp(-np.abs(x)/.95); return x+sg*g*op*e,rad+.32*g*op*e
def wall(R,g):
    for sg,th,rr,o in SH: X,T=np.meshgrid(sg*UU,th,indexing='ij'); rad=R+np.broadcast_to(rr,X.shape); x2,rd=warp(X,T,rad,g,sg); setv(o,np.stack([x2,-.1+rd*np.sin(T),Z0+rd*np.cos(T)],-1).reshape(-1,3))
EN=[(inst(ball(nu_,3,(.26,.16,.05))),x,-1) for x in np.arange(-5.2,6,1.73)]+[(inst(ball(nu_,3,(.26,.16,.05))),x,1) for x in np.arange(-4.6,6,1.73) if abs(x)>1.2]
collagen(70,(-7,7),(1.4,4.2),(-5.5,5.2),4,col=(.70,.50,.44)); collagen(26,(-7,7),(-.3,.8),(-5.6,-2.75),9,r=(.02,.05),avoid=lambda c:(c[:,2]>Z0-R0-.62).any()); collagen(20,(-7,7),(-.3,.8),(1.3,5.0),12,r=(.02,.05),avoid=lambda c:(c[:,2]<Z0+R0+.62).any() or CU and (np.abs(c[:,2]-2.6)<1.3).any()); fog(4.6,.5)
# stream: every cell keeps its lane; the period of the pattern is 3 spacings, so the loop closes
RM=rbcd(.33); SP=1.15; NL=13; NX=12; PER=SP*NX; LN=[(r.uniform(0,2*np.pi),r.uniform()**.5,) for _ in range(NL)]; CL=[]
for a,(an,q) in enumerate(LN):
    pr=[(r.uniform(-.3,.3),r.uniform(0,6,3)) for _ in range(3)]
    for i in range(NX): CL.append((inst(RM),an,q,i*SP+pr[i%3][0]+a*.37,pr[i%3][1]))
PL=[]
for a in range(6):
    an=[.15,.9,1.7,2.4,2.95,.5][a]; pr=[(r.uniform(-.3,.3),r.uniform(0,6,3)) for _ in range(3)]
    for i in range(0,NX): 
        if i%3!=a%3: PL.append((Plt(i%3+a*3),an,.93,i*SP+pr[i%3][0]+a*.7,pr[i%3][1]))
XX=[]
if CU:
    n=150; P,ks=pack(n,np.full(n,.27),(-2.7,2.7),(1.35,4.2),5,it=300); ks=sorted(ks,key=lambda i:-(abs(P[i,0])*.5+P[i,1])+r.uniform(0,1.2)); XX=[(inst(RM),A_([P[i,0],r.uniform(-.45,.9),P[i,1]]),14+k*(132./len(ks)),r.uniform(0,6,3),r.uniform(-.8,.8),r.uniform(-.25,.25)) for k,i in enumerate(ks)]
view=std((.8,-12.4,1.9),(0,0,.15),fs=1.6)
def adv(f): return f*SP*3/40. if not CU else SP*3/40.*np.interp(f,np.arange(0,241),np.concatenate([[0],np.cumsum(np.interp(np.arange(240),[0,16,60,130],[1,1.15,.8,.45]))]))
def frame(f):
    g=.95*ST(np.clip((f-6)/16.,0,1))*(1-.42*ss(f,50,110)) if CU else 0; R=R0*(1-.34*ss(f,44,108)) if CU else R0+.03*math.sin(2*np.pi*f/40); wall(R,g)
    for o,x,s_ in EN: sg=1 if x>0 else -1; th=.10 if s_>0 else np.pi-.10; x2,rd=warp(A_(x),th,R-.01,g,sg); put(o,(float(x2),-.1+float(rd)*math.sin(th)-.02,Z0+s_*float(rd)*abs(math.cos(th))))
    A=adv(f)
    for o,an,q,x0,rt in CL: x=-6.9+(x0+A)%PER; rr=max(.05,R-.38)*q; put(o,(x,.05+rr*math.sin(an),Z0+rr*math.cos(an)),rt+x*.35,hide=x>6.8)
    for p,an,q,x0,rt in PL: x=-6.9+(x0+A)%PER; rr=(R-.24)*q; p.set((x,-.12+max(.0,rr*math.sin(an))*.9,Z0+rr*math.cos(an)),rt+A_([x*.3,x*.5,0]),hide=x>6.8)
    for o,p,t0,rt,sw,y0 in XX:   # these cells leave the stream through the wound, slow down and pile up
        d=f-t0; ax=A_([.10*sw,y0,Z0+R*.45])
        if d<0: xb=ax+A_([-.095*-d*1.0,0,-.5*min(1,-d/20.)]); put(o,xb,rt+A_([0,xb[0]*.6,0]),hide=xb[0]<-6.8); continue
        u=1-math.exp(-d/15.); m=A_([.12*sw,y0*.5,Z0+R+.45]); q=(1-u)**2*ax+2*u*(1-u)*(m+A_([0,0,.35]))+u*u*p; put(o,q,rt+2.2*u,hide=False)
