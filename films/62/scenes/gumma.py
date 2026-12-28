# a gumma. 0-45 germs in tissue, macrophages come; 45-120 the ring closes, giant cells form, T cells and plasma cells gather; 100-160 the centre dies (old outlines still seen); 140-200 scar closes around
exec(open(HERE+'/lib.py').read()); r=R3(9); C0=A_([0,.75]); NX,NZ=380,560; X=np.linspace(-4.2,4.2,NX); Z=np.linspace(-7,7,NZ); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); n=nz(q,1.3,3); n2=nz(q,6,4); D=np.hypot(q[:,0],q[:,1]-C0[1])*(1+.05*nz(q,.9,6)); A=np.arctan2(q[:,1]-C0[1],q[:,0])
def cells(): x=q[:,0]*1.9+.4*nz(q,1.1,8); z=q[:,1]*1.9+.4*nz(q,1.1,9); i,j=np.floor(z),0; x=x+.5*(i%2); cx,cz=(x%1)-.5,(z%1)-.5; e=np.maximum(np.abs(cx),np.abs(cz)); return e,np.hypot(cx,cz)
e,dn=cells(); norm=mix((.84,.52,.44),(.92,.64,.54),np.clip(.5+.5*n,0,1))*(1+.04*n2)[:,None]; norm=paint(norm,e>.44,(.66,.32,.30)); norm=paint(norm,dn<.17,(.34,.13,.32)); norm=paint(norm,(dn<.05),(.60,.30,.50))
ghost=mix((.86,.78,.62),(.95,.90,.76),np.clip(.5+.5*n,0,1))*(1+.05*n2)[:,None]; ghost=paint(ghost,(e>.44)*.5,(.72,.60,.46)); ghost=paint(ghost,(dn<.15)*.22,(.66,.52,.50))
fib=.5+.5*np.sin(D*15+1.6*np.sin(A*5+D)+1.6*n); scar=mix((.84,.58,.56),(.97,.86,.80),fib); infl=mix((.74,.44,.52),(.84,.56,.60),np.clip(.5+.5*n2,0,1))
BG=cmesh('gb',np.column_stack([q[:,0],.10+.05*n,q[:,1]]),grid(NX,NZ),norm,vmat('gbm',rough=.5,bump=.22,ns=4,coat=.15))
ME=trepd(.62,.034,8,.014); G=[(inst(ME[0]),A_([r.normal(0,.42),r.normal(0,.42)+C0[1]]),r.uniform(0,6),r.uniform()) for _ in range(13)]
mc=[cellm(macrophage(.25,i,l=4,feet=(((.8,-.1,.6),.25,.06),((-.7,0,.7),.2,.05)),mem=F_('mm2',(.74,.44,.52),bump=.35),cyt=F_('mc2',(.90,.68,.70),rough=.55),nuc=((.1,.05,.42,.30,.3),),gran=())) for i in (3,4,5)]
gn=tuple((.70*math.cos(a),.70*math.sin(a),.13,.18,a) for a in np.linspace(.5,4.6,11)); gc=[cellm(Cell(.52,i,mem=F_('mm2'),cyt=F_('mc2'),nuc=gn,rough=.07,l=4)) for i in (8,9)]
pc=[cellm(plasma(.17,i,l=3)) for i in (3,4)]; lc=[cellm(lymphocyte(.15,i,l=3)) for i in (6,7)]
GP=[A_([1.62*math.cos(a),1.62*math.sin(a)+C0[1]]) for a in (.75,2.5,3.95,5.5)]; PM=[]
for ring,(R0,m) in enumerate(((1.42,17),(1.86,21))):
    for k in range(m): a=(k+.5*ring)/m*2*np.pi; p=A_([R0*math.cos(a),R0*math.sin(a)+C0[1]]); 
        
PM=[]
for ring,(R0,m) in enumerate(((1.42,17),(1.86,22))):
    for k in range(m):
        a=(k+.5*ring)/m*2*np.pi; p=A_([R0*math.cos(a),R0*math.sin(a)+C0[1]])
        if min(np.hypot(*(p-g)) for g in GP)>.66: PM.append((p,a,ring))
MA=[(copy(mc[i%3]),p,a,(4+r.uniform(0,56)+18*ring),r.uniform(0,6)) for i,(p,a,ring) in enumerate(PM)]; GI=[(copy(gc[i%2]),g,62+i*11,math.atan2(g[1]-C0[1],g[0])) for i,g in enumerate(GP)]
PL=pack2(130,(-3.3,3.3),(-2.6,4.1),.34,4,ok=lambda p:2.18<np.hypot(p[0],p[1]-C0[1])<2.98); LY=[(copy((lc if i%5<3 else pc)[i%2]),p,50+r.uniform(0,70),r.uniform(0,6)) for i,p in enumerate(PL)]
VR=[VRing((2.55,3.25),.30,9,seed=1,nr=3,y=-.05),VRing((-2.65,-1.75),.32,9,seed=2,nr=3,y=-.05),VRing((-2.6,3.35),.28,9,seed=3,nr=3,y=-.05),VRing((2.7,-1.8),.30,9,seed=4,nr=3,y=-.05)]
view=std((.5,-13.0,1.5),(0,0,.45),fs=3.)
def frame(f):
    a_=ss(f,30,100); nec=ss(f,100,160)*sm(np.clip((1.22-D)/.16,0,1)); inr=a_*sm(np.clip((2.95-D)/.25,0,1)); sc=ss(f,138,199)*sm(np.clip((D-2.85)/.2,0,1))*sm(np.clip((4.1-D)/.5,0,1)); c=norm*(1-inr)[:,None]+infl*inr[:,None]; core=sm(np.clip((1.30-D)/.16,0,1)); c=c*(1-core)[:,None]+norm*core[:,None]; c=c*(1-nec)[:,None]+ghost*nec[:,None]; c=c*(1-sc)[:,None]+scar*sc[:,None]; setc(BG,np.clip(c,0,1))
    for i,v in enumerate(VR): v.set(.95*ss(f,70+8*i,150),f)
    for o,p,a,u in G: s=1-ss(f,96+40*u,120+40*u)*(1 if u<.8 else 0); turn(o,ME,f*(1 if f<120 else 1),u); put(o,(p[0]+.05*math.sin(f*.07+a),-.16,p[1]+.05*math.cos(f*.06+a)),(0,a+.15*math.sin(f*.05+a),0),s=max(s,1e-3),hide=s<.03)
    for e,p,a,t0,ph in MA: w=ss(f,t0,t0+46); d=A_([math.cos(a),math.sin(a)]); q=(p+d*4.6)*(1-w)+p*w; put(e,(q[0],-.14,q[1]),(0,-a+.12*math.sin(f*.05+ph),0),max(1e-3,min(1,w*6))); hide(e,w<=0)
    for e,g,t0,a in GI: w=ss(f,t0,t0+40); put(e,(g[0],-.16-.12*w,g[1]),(0,-a+math.pi*.0,0),max(w,1e-3)); hide(e,w<.02)
    for e,p,t0,ph in LY: w=ss(f,t0,t0+44); d=p-C0; d=d/np.linalg.norm(d); q=(p+d*3.2)*(1-w)+p*w; put(e,(q[0],-.10,q[1]),(0,ph+.1*math.sin(f*.06+ph),0),max(1e-3,min(1,w*6))); hide(e,w<=0)
