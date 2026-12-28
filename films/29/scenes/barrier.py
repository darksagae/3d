# the lining close up: tall cells, goblet cells, tight junctions, mucus, pairs of IgA tying germs into clumps. loop 0..119
exec(open(HERE+'/lib.py').read()); W=.66; H=2.75; Z0=-2.55; r=R3(4); kinds=['ent','ent','gob','ent','ent','ent','gob','ent','ent','ent','ent','gob','ent']
for j in range(3):
    for i in range(-6,7): e=epcell(W,H*(1+.02*math.sin(i*2+j)),kinds[(i+6+j*4)%13],i+20*j); e.location=(i*W+(j%2)*.33,-1.05+j*.97,Z0)
zt_=Z0+H; mu=see('muc',(.74,.88,.80),.20,rough=.12,coat=.8); X,Y=np.meshgrid(np.linspace(-5.6,5.6,220),np.linspace(-1.15,2.,50),indexing='ij'); MU=obj(np.zeros((11000,3)),grid(220,50)[:,::-1],mu); XF,UF=np.meshgrid(np.linspace(-5.6,5.6,220),np.linspace(0,1,12),indexing='ij'); MF=obj(np.zeros((2640,3)),grid(220,12),mu); TH=1.75
# mucus rising out of the goblet cells
GX=[(i*W,-1.05) for i in range(-6,7) if kinds[(i+6)%13]=='gob']; mb=ball(F_('mug',(.62,.84,.80),rough=.25,coat=.5),2); MB=[(inst(mb),g,r.uniform(),r.normal(0,1,2),r.uniform(.05,.09)) for g in GX for _ in range(16)]
# below: basement membrane, fibres, a small vessel, one plasma cell
bm=F_('bmm',(.90,.80,.62),rough=.5); [tube(np.column_stack([np.linspace(-6,6,40),0*np.linspace(0,1,40)+y,Z0-.05+.02*np.sin(np.linspace(0,20,40)+y)]),.05,bm,7) for y in np.arange(-1.1,1.6,.09)]
collagen(60,(-7,7),(-.3,3.5),(-6.6,-2.95),3); TV=Tube(x=(-6,6),z=-5.15,y=.1,wall=.09,n=12,Rc=.34,sp=2.4,q=.6); PL=plasma(.62,4); PL.at((-1.35,-.6,-3.6),(0,.35,0)); PL2=plasma(.55,7); PL2.at((1.75,-.5,-3.95),(0,-.5,0))
ig=igA(s=1.15); IG=[(inst(ig),A_([r.uniform(-4.4,4.4),r.uniform(-1.5,.4),r.uniform(zt_+.35,zt_+TH+.35)]),r.uniform(0,6,3)) for _ in range(46)]
# germs: free ones above, clumps tied by IgA drifting along (one box length per loop)
G=[(germ(ECOL() if i%2 else SALM(),L=.24,R=.095,fl=5,seed=i),A_([-5+10*i/9,r.uniform(-1.4,.6),r.uniform(zt_+TH+.55,zt_+TH+2.1)]),r.uniform(0,6,3)) for i in range(9)]
CL=[]
for k,(x,z) in enumerate(((-3.6,zt_+1.15),(1.4,zt_+1.35))):
    e=empty(); P=[(0,0,0,.3),(.40,.1,.20,1.2),(-.33,-.05,.30,-.7),(.10,.05,-.36,2.2),(-.42,.1,-.22,.1),(.44,-.05,-.26,-1.)]
    for q,(a,b,c,t) in enumerate(P): g=germ(ECOL() if (q+k)%3==0 else SALM(),L=.22,R=.09,fl=3,seed=q+30*k); g.parent=e; g.location=(a,b,c); g.rotation_euler=(0,t,.2*q)
    for q in range(15): a,b=P[q%6],P[(q*5+1)%6]; m=(A_(a[:3])+A_(b[:3]))/2; inst(ig,m+r.normal(0,.05,3)+[0,-.10,0],r.uniform(0,6,3),1.,par=e)
    CL.append((e,x,z))
view=std((.7,-12.6,2.0),(0,0,-.15))
def frame(f):
    a=2*np.pi*f/120; Zt=zt_+TH+.10*np.sin(X*1.7+a)+.05*np.sin(X*3.1-a+Y*2); setv(MU,np.stack([X,Y,Zt],-1).reshape(-1,3)); zf=Zt[:,0][:,None]; setv(MF,np.stack([XF,np.full_like(XF,-1.16),zt_+.17+(zf-zt_-.17)*UF],-1).reshape(-1,3)); TV.set(lambda x:.62+.03*np.sin(x*1.3),f,T=40)
    for o,(gx,gy),u,v,s in MB: k=(f/120+u)%1; put(o,(gx+v[0]*(.05+.30*k),gy-.02+v[1]*.05,zt_-.05+1.35*k),s=s*(1+1.2*k)*min(1,8*k,4*(1-k))+1e-4)
    for o,p,rt in IG: put(o,p+.10*A_([math.sin(a+rt[0]),0,math.cos(a+rt[1])]),rt+.35*math.sin(a+rt[2]))
    for i,(e,p,rt) in enumerate(G): x=(p[0]+5.+10*f/120)%10-5.; put(e,(x,p[1],p[2]+.12*math.sin(a+rt[0])),(.3*math.sin(rt[0]),np.pi+.30*math.sin(a+rt[1]),0))
    for i,(e,x,z) in enumerate(CL): put(e,((x+5.+10*f/120)%10-5.,-1.25,z+.08*math.sin(a+i)),(0,.25*math.sin(a+i),0))
