# small artery with its muscle rings. MODE squeeze: angiotensin one is cut to angiotensin two on the lining (ACE), reaches the muscle, a nerve adds noradrenaline, the vessel tightens (0-160, 120-159 loops); open: the drug sits in the enzyme, angiotensin one passes uncut, the muscle lets go (0-160)
MD=os.environ.get('MODE','squeeze'); collagen(46,(-8,8),(3.2,6.5),(-7,7),4,r=(.03,.09),col=(.52,.32,.27)); TV=Tube(n=30,Rc=.40,sp=2.4,q=.80); r=R3(7)
sm_=F_('smc',(.62,.15,.13),bump=.35,nscale=5,mottled=.25); nu=F_('nuc',(.30,.10,.22),bump=.3); TH_=np.linspace(0,np.pi,44); X0=np.linspace(-6.6,6.6,33); K=[obj(np.zeros((44*17,3)),grid(44,17),sm_) for _ in X0]
ez=F_('ace',(.24,.46,.56),bump=.3,nscale=6,coat=.4); ED=beads([[-.20,0,0],[.20,0,0],[-.27,0,.22],[.27,0,.22],[-.24,.02,.42],[.24,.02,.42],[0,.12,.10]],[.17,.17,.16,.16,.13,.13,.17],ez); EX=(-1.75,.55,2.6); E=[inst(ED,s=1.12) for _ in EX]
dg=blob(glow('drug',(.96,.80,.18),.35),5,.17,4); DG=[(inst(dg),A_([r.uniform(-1,1),-.1,r.uniform(-.2,.2)]),i) for i in range(3)]
def pep(n,m): t=np.arange(n); return beads(np.column_stack([(t-(n-1)/2)*.105,.03*np.sin(t*1.6),.045*np.cos(t*1.6)]),.068,m,l=2)
a1m,a2m=F_('ang1',(.80,.78,.74),coat=.4),glow('ang2',(1.,.42,.10),.55); A10,A8,A2=pep(10,a1m),pep(8,a2m),pep(2,a1m); PP=[(inst(A10),inst(A8),inst(A2),i%3,(i+.5)/15.,r.normal(0,1,3),r.uniform(0,6)) for i in range(15)]
nv=F_('nerve',(.86,.74,.46),bump=.3,coat=.3); tn=np.linspace(-7,7,200); NP_=np.column_stack([tn,-.35+.15*np.sin(tn*.9),.10*np.sin(tn*1.7)]); vb=[-3.3,-.9,1.5,3.6]; nr=.055+sum(.11*np.exp(-((tn-q)/.20)**2) for q in vb); NV=inst(tubedr(NP_,nr,nv,12)); nd=ball(glow('nor',(.62,.36,.95),.5),2,(.060,)*3); ND=[(inst(nd),vb[i%4],r.uniform(),r.normal(0,1,3)) for i in range(44)]
view=std((.9,-10.4,4.6),(0,0,-.35),lens=40)
def frame(f):
    if MD=='squeeze': q=ss(f,46,120); na=ss(f,60,100)
    else: q=1-ss(f,56,146); na=.5
    R=1.50-.86*q; TV.set(lambda x:R*(1+.03*np.sin(x*2.1))+.0*x,f,T=40,v=1.); ph=np.linspace(0,2*np.pi,17); w=.205-.012*q; h=.15+.07*q
    for o,x in zip(K,X0): rr=np.interp(x,TV.x,TV.Rx)+TV.w+h*.75; V=np.stack([x+w*np.cos(ph)[None]*np.sin(TH_)[:,None]**.10+.03*np.sin(5*TH_)[:,None],(rr+h*np.sin(ph)[None])*np.sin(TH_)[:,None],(rr+h*np.sin(ph)[None])*np.cos(TH_)[:,None]],-1).reshape(-1,3); setv(o,V)
    zb=lambda x:-float(np.interp(x,TV.x,TV.Rx)); top=lambda x:-zb(x)+TV.w+2*h
    for o,x in zip(E,EX): put(o,(x,-.02,zb(x)+.12))
    for o,p,i in DG: u=ss(f,8+i*9,40+i*9); s_=A_([EX[i]-3.6*(1-u),-.12,zb(EX[i])+.42*u+(1-u)*(R*.95)])+p*.35*(1-u); put(o,s_,(.05*f*(1-u),0,0),hide=MD!='open' or f<2)
    for a,b,c,i,u,v,ph0 in PP:
        k=(f/80.+u)%1; x0=EX[i]; site=A_([x0,-.14,zb(x0)+.50]); go=0. if MD=='squeeze' else 1.; cut=k>.45; blk=MD=='open' and (f-(k-.45)*80.)>40+i*9; 
        if k<=.45: g=k/.45; st=A_([x0-4.4,-.35,.45*v[1]*R*.5]); p=st*(1-g)+site*g+A_([0,0,.18*math.sin(np.pi*g)]); put(a,p,(.3*v[0],.5*math.sin(ph0+3*g)*(1-g),0),hide=False); put(b,hide=True); put(c,hide=True)
        elif blk: g=(k-.45)/.55; p=site+A_([4.8*g,-.1*g,(.35*R)*sm(g*2)]); put(a,p,(.3*v[0]*g,.4*math.sin(3*g),0),hide=False); put(b,hide=True); put(c,hide=True)
        else:
            g=(k-.45)/.55; tx=x0+.9+.55*v[2]; tg=A_([tx,-.30,-(R+TV.w+h)]); p=site+A_([-.10,0,0]); m_=A_([x0+.55,-.42,zb(x0)+.25]); p=p*(1-sm(g/.35))+m_*sm(g/.35) if g<.35 else m_*(1-sm((g-.35)/.4))+tg*sm((g-.35)/.4); put(a,hide=True); put(b,p,(0,.5*g,0),s=1-.75*ss(g,.85,1.),hide=False); put(c,site+A_([.47+2.6*g,-.1,.05+.5*g]),(0,2*g,0),s=1-ss(g,.6,.95)+1e-3,hide=g>.95)
    zt=1.50+.20+.45-.75*q; NV.location=(0,0,zt)
    for j,(o,x,u,v) in enumerate(ND): k=(f/40.+u)%1; g=sm(k); put(o,(x+.42*v[0]*g,-.38-.05*k,zt-.06-(zt-.06-top(x)+.06)*g),s=1-ss(k,.8,1.)+1e-3,hide=j>na*44)
