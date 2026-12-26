# blood film from above, the glass moves slowly (0-160). MODE=megalo: large oval red cells, a neutrophil whose nucleus has six lobes, few platelets. MODE=blast: few red cells, no platelets, large young cells with a big open nucleus
exec(open(HERE+'/lib.py').read()); BLA=os.environ.get('MODE')=='blast'; r=R3(23 if BLA else 22); Y=lambda n:np.zeros(n)
def flat(m,sx,sz,h,sd,b=.05): v,fc=ico(4); return data(np.sign(v)*np.abs(v)**A_([1,.8,1])*A_([sx,h,sz])*(1+b*nz(v,2.6,sd))[:,None],fc,m)
WH=[(0.35,1.0)] if not BLA else [(-1.15,2.3),(1.35,1.15),(-.9,-.75),(2.9,3.5),(3.5,-1.2),(-3.4,.6),(.9,4.6),(1.2,-3.1),(4.9,1.4)]
if not BLA: WH.append((4.6,3.4))
n=230; rad=r.uniform(.46,.62,n) if not BLA else r.uniform(.40,.48,n); 
def avoid(P,R):
    Q=np.zeros_like(P)
    for x,z in WH: d=P-A_([x,z]); q=np.linalg.norm(d,axis=1)+1e-6; o=np.clip(1.30+R-q,0,None)*.6; Q+=d/q[:,None]*o[:,None]
    return Q
P,ks=pack(n,rad*1.14,(-5.2,6.6),(-6.6,7.2),5,avoid,260); ks=[i for i in ks if r.uniform()<(.72 if not BLA else .42)]; RM=RBCM(); D=[rbcd(1.,RM)]
rm2=F_('rps',(.62,.12,.10),bump=.18,nscale=9,coat=.15)
for i in ks:
    s=rad[i]*(1.0 if BLA else 1); ov=r.uniform(1.12,1.34) if not BLA and r.uniform()<.75 else r.uniform(.98,1.05); inst(D[0],(P[i,0],r.uniform(-.03,.03),P[i,1]),(math.pi/2+r.uniform(-.06,.06),r.uniform(0,6),0),(s*ov,s/ov**.4,s))
if BLA:
    bm=F_('blm',(.36,.44,.78),bump=.25); nm=F_('bln',(.52,.30,.62),bump=.35,nscale=6,mottled=.35); no=F_('blo',(.70,.62,.86),bump=.1)
    for k,(x,z) in enumerate(WH):
        a=r.uniform(0,6); inst(flat(bm,1.08,1.0,.16,k+3,.04),(x,0,z),(0,a,0)); inst(flat(nm,.88,.82,.20,k+13,.05),(x+.08*math.cos(a),-.05,z+.08*math.sin(a)),(0,a,0)); [inst(ball(no,3,(.15,.05,.14)),(x+.34*math.cos(a+q),-.235,z+.34*math.sin(a+q))) for q in (0,2.3,4.1)[:2+k%2]]
else:
    cm=F_('sgm',(.90,.74,.74),rough=.5,bump=.3,nscale=9); lm=F_('sgl',(.38,.13,.44),bump=.4,nscale=5,mottled=.35); gr=ball(F_('sgg',(.72,.44,.52)),2,(.030,.018,.030))
    for (x,z),nl in zip(WH,(6,6)):
        inst(flat(cm,1.12,1.06,.15,4,.04),(x,0,z)); a=np.linspace(.3,4.7,nl); LP=[A_([x+(.47+.10*(-1)**i)*math.cos(q),-.13,z+(.47+.10*(-1)**i)*math.sin(q)]) for i,q in enumerate(a)]
        for i,p in enumerate(LP): inst(flat(lm,.255,.205,.10,i+2,.08),tuple(p),(0,-a[i]+1.57+.4*(-1)**i,0))
        for p,q in zip(LP,LP[1:]): tube(np.vstack([p,(p+q)/2+A_([0,-.02,0]),q]),.045,lm,8)
        for _ in range(90): g=r.uniform(0,6.28); q=math.sqrt(r.uniform())*.98; p=A_([x+q*math.cos(g),-.150*math.sqrt(max(.05,1-.8*q*q)),z+q*.94*math.sin(g)]); all(np.linalg.norm((p-l_)*[1,0,1])>.27 for l_ in LP) and inst(gr,p)
    pl=ball(F_('spl_',(.60,.42,.62),bump=.4,nscale=9),3,(.17,.07,.15),b=.12); [inst(pl,(x,-.02,z)) for x,z in ((-1.9,3.35),(2.55,-2.0))]
gls=F_('gls',(.52,.44,.42),rough=.6,bump=.03,mottled=.03,coat=0); obj([[-16,.42,-18],[16,.42,-18],[16,.42,18],[-16,.42,18]],[[0,1,2,3]],gls); MV=[o for o in bpy.data.objects if o.type=='MESH' or (o.type=='EMPTY' and o.parent is None)]; B0=[tuple(o.location) for o in MV]; view=std((.2,-12.2,.9),(0,0,.45),fs=1.6)
def frame(f): dx=.9-1.5*ST_(f/160.); dz=-.15+.3*f/160.; [setattr(o,'location',(b[0]+dx,b[1],b[2]+dz)) for o,b in zip(MV,B0)]
ST_=lambda t:t*t*(3-2*t)
