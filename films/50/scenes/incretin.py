# lining of the gut, cut open; food side above, blood below. 0-120 sugar touches the L cell (teal packets), GLP-1 goes into the blood, and the enzyme DPP-4 (steel blue, on the vessel wall) cuts it in two; 140-239 the drug (teal with a golden tail) passes the enzyme uncut
exec(open(HERE+'/lib.py').read()); r=R3(21); ZT=2.75; XC=[-3.95,-2.35,-.70,.95,2.55,4.15]; LC=2
mem=F_('tm',(.80,.46,.38),bump=.35,nscale=4); cy=F_('tc',(.95,.72,.58),rough=.55,bump=.2,coat=.1); ml=F_('tml',(.42,.56,.50),bump=.35,nscale=4); cl=F_('tcl',(.72,.84,.74),rough=.55,bump=.2,coat=.1)
for i,x in enumerate(XC):
    v,f=ico(5); s_=np.sign(v)*np.abs(v)**.45; V=s_*A_([.79,.9,1.95]); V[:,1]=np.maximum(V[:,1],-.42); L=i==LC; t=(V[:,2]+1.95)/3.9
    if L: V[:,0]*=1.0-.52*t**1.4
    elif abs(i-LC)==1: V[:,0]+=np.sign(LC-i)*.34*t**1.4*(np.sign(V[:,0])==np.sign(LC-i))
    V=V*(1+.012*nz(V,3,i))[:,None]; obj(V+[x,0,ZT-1.95],f,cl if L else cy); obj(V*A_([1.025,.98,1.012])+[x,.06,ZT-1.95],f,ml if L else mem); inst(ball(F_('nu',(.34,.12,.30),bump=.35),4,(.36,.22,.48),b=.03,seed=i),(x,-.40,ZT-2.35 if not L else ZT-2.0))
bv=tubed([[0,0,0],[0,0,.18],[0,0,.32]],.034,F_('bb',(.92,.62,.52),coat=.3),6); BB=[(inst(bv),x) for x in np.arange(-4.7,4.75,.088)]; [inst(bv,(x+.04,y,ZT-.06)) for y in (-.1,.3,.7) for x in np.arange(-4.7,4.7,.11)]
T=Tube(x=(-6,6),z=-2.75,y=-.35,wall=.09,n=2,Rc=.42,seed=2,sp=3.4,q=.45)
gm=glucd(.062); G=[(inst(gm),r.uniform(),r.normal(0,1,3),i) for i in range(80)]
tl=glow('glp',(.10,.82,.70),.55); hl=lambda n,x0:[[x0+.115*k,.0,.055*(-1)**k] for k in range(n)]; m_all=beads(hl(6,-.29),.075,tl,l=2); mA=beads(hl(2,-.29),.075,tl,l=2); mB=beads(hl(4,-.06),.075,F_('glpd',(.36,.52,.50)),l=2); drug=data(np.vstack([ico(2)[0]*.075+A_(q) for q in hl(6,-.29)]+[ico(2)[0]*.050+A_([.40+.075*k,0,.05*(-1)**k-.02]) for k in range(6)]),np.vstack([ico(2)[1]+k*len(ico(2)[0]) for k in range(12)]),tl); tail=data(np.vstack([ico(2)[0]*.056+A_([.40+.075*k,0,.05*(-1)**k-.02]) for k in range(6)]),np.vstack([ico(2)[1]+k*len(ico(2)[0]) for k in range(6)]),glow('tai',(1.,.70,.12),.5))
gr=ball(F_('gvs',(.10,.62,.55),coat=.4),3,(.105,)*3); PK=[inst(gr,(XC[LC]+r.uniform(-.55,.55),-.46-.05*r.uniform(),ZT-3.65+r.uniform(0,.95))) for _ in range(26)]
en=F_('dpp',(.34,.42,.62),bump=.2,coat=.4); ED=[]; XE=[1.55,3.35]
for x in XE: a=inst(beads([[-.30,0,0],[-.34,0,.26],[-.16,0,.40]],[.20,.17,.13],en),(x,-1.05,-3.32)); b=inst(beads([[.30,0,0],[.34,0,.26],[.16,0,.40]],[.20,.17,.13],en),(x,-1.05,-3.32)); ED.append((a,b,x))
MO=[(inst(m_all),inst(mA),inst(mB),u,r.normal(0,1,3),i%2) for i,u in enumerate(np.linspace(0,1,15)[:-1])]; DR=[]
for i in range(9): e=empty(); inst(data(np.vstack([ico(2)[0]*.075+A_(q) for q in hl(6,-.29)]),np.vstack([ico(2)[1]+k*len(ico(2)[0]) for k in range(6)]),tl),par=e); inst(tail,par=e); DR.append((e,i/9.,r.normal(0,1,3)))
view=std((.5,-13.0,1.9),(.05,0,.35),fs=2.8); PER=96.
def frame(f):
    T.set(lambda x:.88+.03*np.sin(x*1.1),f,T=46); lv=ss(f,0,16)*(1-.75*ss(f,95,130))
    for o,x in BB: put(o,(x,-.52,ZT-.06),(0,.14*math.sin(f*.10+x*1.3),0))
    for o,u,v,i in G: k=(f/100.+u)%1; w=.55+.45*math.cos(k*6.28); put(o,(-5.8+11.6*k,-.75+.2*v[0],ZT+.62+1.1*abs(v[1])*.7+.08*math.sin(f*.09+i)),v+f*.04,s=1.,hide=(i*.618)%1>.30+.70*(1-ss(f-100*k*.4,92,135)))
    cutn=[0.,0.]
    for o,a,b,u,v,j in MO:
        k=(f/PER+u)%1; bn=f-PER*k; on=6<bn<112; x0=XC[LC]+.35*v[0]*.6; s_=A_([x0,-.95,ZT-3.55]); m=A_([x0+.4,-1.05,-2.35+.12*v[2]]); q=ss(k,0,.22); xe=XE[j]; w=ss(k,.22,.55); P=s_*(1-q)+m*q if k<.22 else m*(1-w)+A_([xe,-1.12,-2.74])*w; d=ss(k,.58,.92); c=k>.575
        if on and .50<k<.62: cutn[j]=max(cutn[j],1-abs(k-.56)/.06)
        put(o,P,(0,.6*(1-w)*v[1],0),s=ss(k,0,.06)+1e-3,hide=not on or c); put(a,P+A_([-.25*d+1.6*d,-.0,.38*d]),(0,1.6*d,0),s=1-ss(k,.80,.98)+1e-3,hide=not on or not c); put(b,P+A_([.25*d+1.9*d,0,.05*d]),(0,-1.2*d,0),s=1-ss(k,.80,.98)+1e-3,hide=not on or not c)
    for (a,b,x),c in zip(ED,cutn): put(a,(x+.06*c,-1.05,-3.32),(0,.30*c,0)); put(b,(x-.06*c,-1.05,-3.32),(0,-.30*c,0))
    for e,u,v in DR: k=(f/100.+u)%1; bn=f-100*k; e.location=(-6.4+12.6*k,-1.15,-2.62+.20*np.clip(v[2],-1.2,1.2)+.05*math.sin(f*.08+v[0])); e.rotation_euler=(0,.25*math.sin(f*.05+v[1]*3),0); hide(e,bn<128)
