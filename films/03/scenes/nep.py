# heart wall above, blood vessel below. MODE bnp: the stretched wall lets go of rings of hormone, neprilysin on the vessel lining cuts them (0-179); nep: the drug sits in neprilysin, whole hormones flow on, the vessel opens (0-179)
MD=os.environ.get('MODE','bnp'); r=R3(8); NP=MD=='nep'; collagen(26,(-8,8),(3.,6.),(-7,7),4,r=(.03,.08),col=(.46,.28,.24)); TV=Tube(z=-1.55,n=17,Rc=.36,sp=2.4,q=.72); m_=vmat('myoc',rough=.42,bump=.28,ns=6,coat=.3,mott=.12); G_=grid(150,40); T_=np.linspace(0,2*np.pi,40); MC=[]
for i,(x0,y,z,R) in enumerate(((0,.1,1.95,.46),(.4,.2,2.92,.48),(-.3,.1,3.92,.48),(.2,1.2,2.4,.46),(.1,1.2,3.4,.46))):
    X=np.linspace(-5.6,5.6,150); c0=np.repeat(X,40); rr=np.repeat(R*(1+.06*np.sin(X*1.3+i)),40); V=np.stack([c0,rr*np.cos(np.tile(T_,150)),rr*np.sin(np.tile(T_,150))],1); st=np.exp(-((((c0*3.2+i*.3)%1)-.5)/.13)**2); disc=np.exp(-(((c0+1.1+i*1.7)%4.4-2.2)/.07)**2); C=paint(paint(np.tile(A_([.60,.13,.11]),(len(V),1))*(1+.10*nz(V,1.6,i))[:,None],.55*st,(.33,.05,.06)),.7*disc,(.86,.52,.42)); MC.append((cmesh(f'm{i}',V,G_[:,::-1],C,m_),V,x0,y,z))
hg=glow('anp',(.36,.92,.52),.45); q_=np.arange(13)/13.*2*np.pi; ring=[[.20*math.cos(a),0,.20*math.sin(a)] for a in q_]; tail=[[.27,0,.10],[.345,0,.13],[.42,.0,.10]]; WH=beads(ring+tail,.052,hg,l=2); HA=beads(ring[:7],.052,hg,l=2); HB=beads(ring[7:]+tail,.052,hg,l=2)
ez=F_('nep',(.52,.36,.62),bump=.3,nscale=6,coat=.4); ED=beads([[-.22,0,.02],[.22,0,.02],[-.30,0,.26],[.30,0,.26],[-.31,.02,.50],[.31,.02,.50],[0,.16,.08]],[.18,.18,.17,.17,.15,.15,.18],ez); EX=(-1.5,.35,2.2); E=[inst(ED,s=1.05) for _ in EX]
dg=blob(glow('sac',(.98,.82,.16),.35),6,.19,4); DG=[(inst(dg),i,r.normal(0,1,3)) for i in range(3)] if NP else []
PP=[(inst(WH),inst(HA),inst(HB),i%3,(i//3+.33*(i%3)+.12*r.uniform())/6.,r.normal(0,1,3)) for i in range(18)]; GR=[(inst(ball(hg,2,(.055,)*3)),r.uniform(-3.2,3.2),r.uniform(-.25,.25),r.uniform()) for _ in range(46)]
view=std((.7,-12.0,2.2),(0,0,.55),lens=40); PER=108.
def frame(f):
    ph=(f%40)/40.; pu=float(sm((ph-.05)/.28)*(1-sm((ph-.42)/.36))); sx=ss(f,8,44) if not NP else 1.; o_=ss(f,70,165) if NP else 0.; g=(1+.13*sx)*(1-.035*pu); h=(1-.10*sx)*(1+.04*pu)
    for o,V,x0,y,z in MC: setv(o,V*A_([g,h,h])+A_([x0,y,z]))
    R=1.05+.30*o_; TV.set(lambda x:R*(1+.03*np.sin(x*2.1))+.0*x,f,T=40,v=1.); zb=lambda x:-1.55-float(np.interp(x,TV.x,TV.Rx)); zt=lambda x:-1.55+float(np.interp(x,TV.x,TV.Rx))+.16
    for o,x in zip(E,EX): put(o,(x,-.02,zb(x)+.14))
    for o,i,v in DG: q=ss(f,14+i*10,50+i*10); put(o,A_([EX[i]-3.4+.5*v[0],-.3,-1.4])*(1-q)+A_([EX[i],-.10,zb(EX[i])+.46])*q,(.05*f*(1-q),0,0),hide=f<2)
    for o,x,z,u in GR: put(o,(x*g,-.50,1.95+z*.9),s=.6+.4*sx)      # granules inside the lowest cell, near its surface
    for a,b,c,i,u,v in PP:
        k=(u+f/PER)%1; t0=f-k*PER; on=NP or t0>24; x0=EX[i]; xs=x0-1.5+.3*v[0]; site=A_([x0,-.20,zb(x0)+.62]); blk=NP and (t0+.52*PER)>44+i*10
        if k<.52:
            g_=k/.52; A0,A1,A2=A_([xs,-.66,1.60]),A_([xs+.25,-.75,.55]),A_([xs+.6,-.55,-1.1]); q=sm(g_/.45); p=A0*(1-q)+A1*q if g_<.45 else A1+(A2-A1)*sm((g_-.45)/.30) if g_<.75 else A2+(site-A2)*sm((g_-.75)/.25); put(a,p,(.3*v[0]*(1-g_),(1-g_)*(1.2*v[1]+3*g_),0),s=max(1e-3,min(1.,8*g_))*1.05,hide=not on); put(b,hide=True); put(c,hide=True)
        elif blk: g_=(k-.52)/.48; p=site+A_([5.2*g_,-.10,(.40+.4*R)*sm(g_*2.2)]); put(a,p,(0,2.5*g_,0),s=1.05,hide=False); put(b,hide=True); put(c,hide=True)
        else: g_=(k-.52)/.48; s_=1.05*(1-ss(g_,.55,.95))+1e-3; put(a,hide=True); put(b,site+A_([1.7*g_,-.12,.95*sm(g_*1.5)]),(0,2.5*g_,0),s=s_,hide=not on); put(c,site+A_([2.9*g_,-.06,.42*sm(g_*1.5)]),(0,-3*g_,0),s=s_,hide=not on)
