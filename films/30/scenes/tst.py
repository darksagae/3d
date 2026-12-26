# the skin of the forearm: a fine needle leaves tuberculin just under the surface, the small blister sinks; days later T cells and macrophages gather and the skin rises, firm. 0..240
exec(open(HERE+'/lib.py').read()); r=R3(5); Y0=-1.3; ZT=2.35; ZB=-6.3
zt=lambda x,y:ZT+.05*np.cos(x*.5)+.020*np.sin(x*8+2*np.sin(y*3))*np.sin(y*7)+.012*np.sin(x*21)
def fat(x,z): q=R3(9); P=np.column_stack([q.uniform(-5.6,5.6,150),q.uniform(-6.5,-4.1,150)]); d,_=cKDTree(P).query(np.column_stack([x,z]),k=2); return d[:,1]-d[:,0]
def col(x,z,d):
    n=nz(np.column_stack([x,z]),3,3); n2=nz(np.column_stack([x,z*2.2]),6,4); e=.62+.20*np.sin(x*4.1+.6*np.sin(x*1.3)); c=np.tile(A_([.93,.70,.62]),(len(x),1))*(1+.06*n[:,None]); c=paint(c,(np.sin(x*3+z*13+3.2*n)>.72)*.5,(.98,.82,.74)); c=paint(c,(n2>1.2)*.4,(.84,.54,.48)); c=paint(c,(d>e)*(d<e+.16),(.90,.60,.54))
    ep=d<e; c=paint(c,ep,(.72,.44,.34)); c=paint(c,ep*(d>e-.13),(.34,.17,.12)); c=paint(c,ep*(d>.12)*(d<e-.13)*(np.sin(x*34+4*np.sin(z*11))*np.sin(z*34+3*np.sin(x*9))>.45),(.48,.24,.24)); c=paint(c,d<.12,(.62,.40,.29)); c=paint(c,(d<.12)*(np.sin(d*170)>.2)*.5,(.80,.60,.47))
    c=paint(c,z<-4.35+.08*n,(.97,.80,.42)); return paint(c,(z<-4.35+.08*n)*(fat(x,z)<.035),(.90,.62,.36))
S1,S2=section((-5.4,5.6),zt,ZB,col,topcol=(.45,.27,.19),nx=900,nz_=560,ny=100,back=3.8)
def base(o): V=np.empty(len(o.data.vertices)*3); o.data.vertices.foreach_get('co',V); return V.reshape(-1,3)
B1,B2=base(S1),base(S2); XC=.15; bump=lambda x,y,h,w:h*np.exp(-(np.abs(x-XC)/w)**3.0)*np.exp(-(np.abs(y-Y0)/w)**3.0)
lift=lambda z:np.clip((z+3.2)/(ZT+3.2),0,1.02)
T=Tube(x=(-5.6,5.8),z=-3.05,y=Y0-.62,wall=.10,n=9,Rc=.27,sp=2.2,q=.6,seed=3)
X_=np.linspace(-1.05,1.05,3)
st=F_('steel',(.78,.80,.84),rough=.16,bump=.0,mottled=.0,coat=.6); st.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=1.; ND=empty(); an=np.linspace(0,2*np.pi,33); H=np.linspace(0,1,30); V=np.stack([-(.30*(1-np.sin(an))/2)[None]*(1-H[:,None])-6.5*H[:,None],np.repeat(.055*np.cos(an)[None],30,0),np.repeat(.055*np.sin(an)[None],30,0)],-1).reshape(-1,3); o=obj(V,grid(30,33),st); o.parent=ND; ANG=.27; ND.rotation_euler=(0,ANG,0); TIP=A_([XC-.05,Y0-.05,ZT-1.02]); DR=A_([math.cos(ANG),0,-math.sin(ANG)])
tb=beads([[0,0,0],[.07,0,.03],[-.05,.02,.07]],[.06,.05,.05],glow('tub',(.98,.74,.18),.35),l=2); TB=[(inst(tb),A_([r.normal(0,.55),r.uniform(-.22,-.05),r.normal(0,.20)]),r.uniform(),r.uniform(0,6,3)) for _ in range(110)]
# the crowd: places around the depot; every cell comes out of the vessel
sp=pack(34,lambda x,z:(x/2.05)**2+((z+.30)/1.45)**2<1 and z>-1.7,(-2.1,2.1),(-1.75,1.05),.50,3); sp=sorted(sp,key=lambda p:p[0]**2+(p[1]+.2)**2); rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); CE=[]
for i,(x,z) in enumerate(sp):
    mac=i%4==2
    if mac: c=macrophage(.36,3+i,l=4)
    else: c=lymphocyte(.255,20+i%7,col=(.40,.58,.80),l=4); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.255,(0,np.pi/2-a,0),.30,par=c.e) for a in np.arange(9)*2*np.pi/9]
    t0=(62+2.3*i) if not mac else (84+2.6*i); CE.append((c,x+XC,z,t0,r.uniform(-1.5,1.5),r.uniform(0,6)))
sgm=ball(glow('ifn',(.98,.36,.22),.8),2); SG=[(inst(sgm),i%8,r.uniform(),r.normal(0,1,3)) for i in range(60)]
view=std((.5,-13.0,1.7),(0,0,-.25))
def frame(f):
    a=2*np.pi*f/120; wh=.34*ss(f,24,46)*(1-ss(f,58,96)); ind=.80*ss(f,96,205); H_=lambda x,y:bump(x,y,wh,1.0)+bump(x,y,ind,2.1)
    for o,B in ((S1,B1),(S2,B2)): Q=B.copy(); Q[:,2]+=H_(B[:,0],B[:,1])*lift(B[:,2]); setv(o,Q)
    dz=lambda x,z:float(H_(np.float64(x),np.float64(Y0))*lift(np.float64(z))); Rv=.33+.17*ss(f,70,130); T.set(lambda x:Rv+.02*np.sin(x*1.7),f,T=38)
    k=ss(f,0,22)*(1-ss(f,48,66)); put(ND,TIP-DR*3.9*(1-k)+A_([0,0,dz(TIP[0],TIP[2])]))
    for o,v,u,rt in TB: g=ss(f,20+20*u,34+22*u); sp_=1+.55*ss(f,60,120); p=TIP+A_([.1,0,-.05])+v*g*A_([sp_,1,sp_*1.3]); gone=ss(f,130+60*u,170+65*u); put(o,p+A_([0,0,dz(p[0],p[2])]),rt+f*.01,s=min(1,g*3)*(1-.75*gone)+1e-4,hide=g<=0)
    for c,x,z,t0,xs,ph in CE:
        q=ss(f,t0,t0+52); s0=A_([x*.55+xs,Y0-.45,-3.05]); e_=A_([x,Y0-.26,z]); p=s0*(1-q)+e_*q+A_([.22*math.sin(np.pi*q*2+ph)*(1-q),0,0]); p[2]+=dz(p[0],p[2]); grow=ss(f,t0-4,t0+10); c.at(p+.03*A_([math.sin(a+ph),0,math.cos(a+ph)]),(0,.3*math.sin(a+ph)+(1-q)*3,0),sc=max(grow,.001)*(1+.12*ss(f,150,220))); hide(c.e,grow<=.01)
    ti=[i for i in range(len(CE)) if i%4!=2]
    for o,i,u,v in SG: c,x,z,t0,_,_=CE[ti[i]]; g=(f-t0-56)/44.-u; q=g%1; put(o,(x+v[0]*.42*q,Y0-.50,z+dz(x,z)+v[2]*.42*q),s=.040*min(1,8*q,5*(1-q))+1e-4,hide=g<0)
