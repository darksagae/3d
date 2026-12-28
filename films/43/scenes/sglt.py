# the brush membrane: SGLT1 lets two sodium and one glucose in together, water follows; lactase cuts milk sugar. loop 0..119
exec(open(HERE+'/lib.py').read()); r=R3(5); view=std((.5,-12.8,2.3),(0,0,-.40),fs=2.6); ZM=.15
M_=Mem(x=(-5.4,5.5),h=.155,r=.080,col=(.86,.52,.42)); 
pm=F_('sg',(.28,.56,.60),bump=.3,nscale=6,coat=.35); T=60.
class Door:   # two halves that tilt: open outside, then open inside
    def __init__(s,seed):
        s.e=empty(); s.h=[]
        for sg in (-1,1):
            q=R3(seed); th=np.linspace(-1,1,6); P=[]
            for z in th:
                for y in (-.22,.14,.46): P.append([sg*(.40+q.normal(0,.03)),y,z*.62+q.normal(0,.03)])
            P=A_(P+[[sg*.62,.1,.45],[sg*.62,.1,-.45],[sg*.66,.2,0]]); h=empty(); h.parent=s.e; inst(beads(P,q.uniform(.20,.25,len(P)),pm,l=3),par=h); s.h.append(h)
    def at(s,p,k):   # k 0: open to the outside, 1: open to the inside
        s.e.location=p; a=.34*(1-2*k); s.h[0].rotation_euler=(0,-a,0); s.h[1].rotation_euler=(0,a,0)
DO=[(Door(4),-1.75,-1.12,0.),(Door(6),.62,-1.12,.5),(Door(8),-3.9,.4,.3),(Door(9),2.4,.95,.75)]
M_.go(lambda x,y:0*x+ZM,lambda x,y,q:np.any([(np.abs(x-d[1])<.50)&(np.abs(y-d[2]+.02)<.42) for d in DO],0))
hx=hexring(.135); na=ball(NAm(),3); CA=[[(inst(hx),A_([0,-.28,.02]),0.)]+[(inst(na,s=.12),A_([sx*.20,-.32,.19]),j) for j,sx in enumerate((-1,1))] for _ in DO]; CB=[[(inst(hx),0.)]+[(inst(na,s=.12),j) for j in (0,1)] for _ in DO]
wt=water(.072); WA=[(inst(wt),i,r.uniform(),r.normal(0,1,3),r.uniform(0,6,3)) for i in range(4) for _ in range(20)]
# lactase and its sugar pairs
lm=F_('lact',(.86,.58,.28),bump=.3,nscale=6,coat=.35); LX=2.35; LC=Jaw(lm,.50,7); st=inst(beads([[0,0,-.35],[0,0,-.1],[0,0,.15],[.02,0,.38]],[.17,.15,.15,.17],lm),(LX,-1.0,ZM)); hg=hexring(.125,GALm()); LP=[(inst(hx),inst(hg),u) for u in (0,.5)]
bgN=[(inst(hx if i%2 else na),A_([r.uniform(-4.5,4.5),r.uniform(.3,4),r.uniform(1.3,5.6)]),r.uniform(0,6),1. if i%2 else .105) for i in range(46)]; inn=[(inst(hx if i%3 else na),A_([r.uniform(-4,4),r.uniform(-.6,3),r.uniform(-4.6,-1.3)]),r.uniform(0,6),1. if i%3 else .105) for i in range(26)]
lerp=lambda a,b,u:a*(1-u)+b*u
def frame(f):
    w=2*np.pi*f/120
    for o,p,ph,s in bgN+inn: put(o,p+.16*A_([math.sin(w+ph),0,math.cos(w+2*ph)]),(ph,math.sin(w+ph),0),s=s)
    for i,(d,x,y,u) in enumerate(DO):
        k=(f/T+u)%1; flip=ss(k,.42,.54)*(1-ss(k,.86,.98)); d.at((x,y,ZM-.17),flip)
        for j,(o,off,n) in enumerate(CA[i]):
            c0=A_([x,y-.10,ZM-.17]); t0,t1=((.14,.34) if j==0 else (0.+.05*n,.17+.05*n)); a=ss(k,t0,t1); b=ss(k,.55+.03*j,.86+.03*j); st0=c0+A_([(-.55,-.7,.75)[j],-.35,1.9+.2*j]); en=c0+A_([(.1,-.8,.75)[j],-.4,-2.0-.2*j]); p=lerp(st0,c0+off,a) if k<t1 else lerp(c0+off,en,b); put(o,p,(0,5*(1-a)+4*b,0),s=(1. if j==0 else .12)*min(1,ss(k,t0-.02 if t0>.02 else 0,t0+.08)*1.,1-ss(k,.90,.99))+1e-3)
        for (o,*_ ) in CB[i]: o.hide_render=True
    for o,i,u,n,rt in WA:
        d,x,y,u0=DO[i]; k=(f/120.+u)%1; g=ss(k,.30,.62); sd=1 if n[0]>0 else -1; z=lerp(2.6,-2.9,sm(k)); near=np.exp(-((z-ZM+.17)/.75)**2); xx=x+sd*(.86+.0*near)+n[0]*.28*(1-near); put(o,(xx,y-.25*(1-near)+.02-.10,z+.05*math.sin(rt[0]+w)),rt+A_([0,w,0]),s=min(1,10*k,10*(1-k))+1e-3)
    LC.at((LX,-1.06,ZM+.92),(0,np.pi/2,0),.5+.5*math.sin(2*w-1.2))
    for a_,b_,u in LP:
        k=(f/60.*.5+u)%1; c=A_([LX,-1.10,ZM+.92]); a=ss(k,.05,.42); g=ss(k,.52,.95); p=lerp(c+A_([.35,-.2,3.2]),c+A_([0,0,.22]),a); s=min(1,14*k,10*(1-k))+1e-3; put(a_,p+A_([-.14-.55*g,-.15*g,.9*g*0+.55*math.sin(np.pi*g*.5)]),(0,1.5*g,0),s=s); put(b_,p+A_([.14+.40*g,-.15*g,.75*math.sin(np.pi*g*.5)]),(0,-1.5*g,0),s=s)
