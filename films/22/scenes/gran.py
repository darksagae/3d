# a granuloma cut open: dead centre, epithelioid cells, giant cells with a horseshoe of nuclei, lymphocytes, collagen rim. 0..140 it assembles
r=R3(9); ep=F_('ep',(.80,.56,.60),bump=.3); epc=F_('epc',(.90,.70,.72),rough=.55); C=[]
nec=F_('nec',(.86,.78,.62),rough=.75,bump=.9,nscale=5,coat=0,mottled=.35); v,f_=ico(5); core=obj(v*A_([1.25,1.,1.15])*(1+.10*nz(v,4,2)+.05*nz(v,11,3))[:,None],f_,nec)
def ring(n,R0,R1,mk,j=.08):
    P=[]; 
    for _ in range(4000):
        if len(P)>=n: break
        a=r.uniform(0,2*np.pi); q=r.uniform(R0,R1); p=A_([q*math.cos(a)*1.05,r.uniform(-.25,.25),q*math.sin(a)])
        if all(np.hypot(*(p-u)[[0,2]])>j for u in P): P.append(p); C.append((mk(a),p,a,R0))
for k,a in enumerate((.7,2.9,4.6)):
    nu=[(.62*math.cos(q),.62*math.sin(q),.15,.12,q) for q in np.linspace(-1.9,1.9,13)]; c=Cell(.92,20+k,mem=ep,cyt=epc,nuc=nu,rough=.08,l=4); C.append((c,A_([2.05*math.cos(a),-.35,2.05*math.sin(a)]),a,1.5))
GP=[c[1] for c in C]
def epi(a): return Cell(.46,int(a*50),mem=ep,cyt=epc,nuc=((0,0,.52,.25,0),),squash=(1.5,1,.75),rough=.07,l=3)
n0=len(C); ring(70,1.45,2.9,epi,.55); C=[c for i,c in enumerate(C) if i<n0 or all(np.hypot(*(c[1]-g)[[0,2]])>1.12 for g in GP) or (hide(c[0].e,1) or False)]
ring(74,3.0,4.0,lambda a:lymphocyte(.27,int(a*9),l=3),.46); collagen(46,(-7,7),(1.6,4),(-6,6),3)
view=std((.5,-13.5,1.0),(0,0,0))
def frame(f):
    core.scale=(ss(f,70,130)*.98+.02,)*3
    for i,(c,p,a,R0) in enumerate(C): t0=(i*7%31)*1.3+(R0-1.4)*14; u=ss(f,t0-20,t0+35); d=A_([math.cos(a),0,math.sin(a)]); c.at(p+d*(1-u)*4.5,(0,-a if R0<2 and i>2 else (-a+np.pi if i<3 else 0),0))
