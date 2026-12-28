# above the dendritic cell, below the T cell. The T cell rises, its receptor touches the HLA groove with the piece of germ (signal 1), then CD28 takes B7 (signal 2). 0..220
exec(open(HERE+'/lib.py').read()); r=R3(3); UP=Mem(x=(-5.0,5.1),y=(-1.2,3.6),h=.165,r=.085,col=(.90,.64,.36)); LO=Mem(x=(-5.0,5.1),y=(-1.2,3.6),h=.165,r=.085,col=(.46,.58,.76)); ZU,ZL=2.95,-.72
def pro(P,R,m,l=3): return beads(A_(P),A_(R),m,l=l)
gp=glow('pep',(.98,.24,.18),.55)
def groove(cls,ma,mb,pep,s=1.):   # points down: membrane foot at z=0, groove at z=-1.55
    e=empty(); a_=F_(ma[0],ma[1],bump=.3,nscale=7,coat=.35); b_=F_(mb[0],mb[1],bump=.3,nscale=7,coat=.35)
    if cls==2:
        inst(pro([[-.17,0,.35],[-.17,0,.10],[-.18,0,-.12],[-.22,0,-.42],[-.25,.03,-.62],[-.30,0,-.95],[-.42,.04,-1.15],[-.40,-.04,-1.38],[-.30,.08,-1.20]],[.10,.10,.11,.20,.17,.21,.19,.17,.18],a_),par=e); inst(pro([[.17,0,.35],[.17,0,.10],[.18,0,-.12],[.22,0,-.42],[.25,-.03,-.62],[.30,0,-.95],[.42,-.04,-1.15],[.40,.04,-1.38],[.30,.08,-1.20]],[.10,.10,.11,.20,.17,.21,.19,.17,.18],b_),par=e)
    else:
        inst(pro([[-.12,0,.35],[-.12,0,.10],[-.13,0,-.12],[-.20,0,-.45],[-.24,.02,-.66],[-.30,0,-.95],[-.42,.04,-1.15],[-.40,-.04,-1.38],[.10,.08,-1.08],[.36,0,-1.12],[.40,.04,-1.36]],[.10,.10,.11,.20,.18,.21,.19,.17,.20,.20,.17],a_),par=e); inst(pro([[.24,0,-.50],[.28,-.04,-.68]],[.20,.18],b_),par=e)
    if pep is not None: inst(pro([[-.20,-.10,-1.44],[-.07,-.13,-1.50],[.07,-.13,-1.50],[.20,-.10,-1.44]],[.10,.115,.115,.10],pep),par=e)
    e.scale=(s,)*3; return e
G2=(('hiA',(.24,.56,.40)),('hiB',(.55,.76,.42))); G1=(('hcA',(.22,.48,.74)),('hcB',(.62,.78,.90)))
M2=groove(2,*G2,gp); M1=groove(1,*G1,F_('selfp',(.92,.88,.74),coat=.3)); X2=-.40; X1=-2.22
VAR=[((.72,.34,.52),(.88,.62,.70)),((.62,.46,.22),(.86,.74,.46)),((.42,.34,.70),(.68,.62,.88)),((.20,.52,.56),(.52,.80,.80)),((.70,.32,.24),(.90,.60,.48)),((.44,.56,.24),(.74,.82,.50))]
BK=[(groove(1+i%2,('va%d'%i,a),('vb%d'%i,b),F_('selfp'),.92),x,y) for i,((a,b),(x,y)) in enumerate(zip(VAR,((-3.7,1.5),(-2.1,2.1),(-.5,1.7),(1.1,2.2),(2.5,1.6),(3.9,2.1))))]
b7=pro([[0,0,.30],[0,0,.05],[0,0,-.20],[.02,0,-.48],[.0,0,-.80],[-.05,0,-1.02]],[.10,.10,.12,.20,.21,.14],F_('b7',(.86,.42,.62),bump=.3,nscale=7,coat=.35)); B7=[inst(b7),inst(b7)]
TR=empty(); inst(pro([[-.16,0,-.35],[-.16,0,0],[-.17,0,.20],[-.21,0,.48],[-.22,.03,.68],[-.20,0,.98],[-.17,-.04,1.18]],[.09,.09,.10,.19,.18,.20,.15],F_('tca',(.90,.64,.18),bump=.3,nscale=7,coat=.35)),par=TR); inst(pro([[.16,0,-.35],[.16,0,0],[.17,0,.20],[.21,0,.48],[.22,-.03,.68],[.20,0,.98],[.17,.04,1.18]],[.09,.09,.10,.19,.18,.20,.15],F_('tcb',(.98,.82,.44),bump=.3,nscale=7,coat=.35)),par=TR)
cd3=pro([[0,0,-.95],[0,0,-.6],[0,0,-.3],[0,0,.0],[0,0,.28],[.02,0,.48]],[.09,.09,.09,.10,.16,.14],F_('cd3',(.74,.50,.24),coat=.3)); C3=[inst(cd3,(s*.42,.10,0),par=TR) for s in (-1,1)]
cd4_=pro([[0,.0,-.3],[0,0,.0],[.02,0,.35],[.08,0,.70],[.10,0,1.05],[.0,0,1.38],[-.14,0,1.62]],[.10,.10,.15,.16,.16,.16,.14],F_('cd4',(.30,.66,.66),bump=.3,coat=.35)); C4=inst(cd4_)
c28=pro([[0,0,-.6],[0,0,-.3],[0,0,.0],[0,0,.28],[0,0,.55],[0,0,.86],[0,0,1.12]],[.09,.09,.10,.13,.17,.21,.17],F_('c28',(.50,.36,.78),bump=.3,nscale=7,coat=.35)); C28=[inst(c28),inst(c28)]
OT=[(empty(),x,y) for x,y in ((-3.5,.3),(3.6,.2),(2.7,1.9),(-1.9,1.8))]
for e,x,y in OT: [inst(o.data,o.location,par=e) for o in TR.children]
s1,s2=ball(glow('sg1',(1.,.50,.10),.7),2),ball(glow('sg2',(.52,.30,1.),.8),2); SG=[(inst(s1 if i%2 else s2),i%2,r.uniform(),r.normal(0,1,3)) for i in range(84)]; hl=[inst(ball(glow('h%d'%k,c_,.8),3)) for k,c_ in enumerate(((1.,.50,.10),(.52,.30,1.)))]
NU_=inst(ball(F_('nu'),5,(4.2,2.4,2.3),b=.03,fr=3),(.3,1.2,-6.0)); mt_=F_('mit',(.60,.22,.18),bump=.4); [inst(ball(mt_,4,(.52,.27,.25),b=.06,fr=6,seed=i),(x,y,z),(0,q,0)) for i,(x,y,z,q) in enumerate(((-3.4,1.2,4.6,.2),(2.6,1.,4.9,-.4),(.1,1.5,4.5,.5)))]
en=ball(see('ves',(.97,.88,.80),.22,rough=.2,coat=.6),3); pk=ball(gp,2); [(inst(en,(x,.3,z),s=.42),[inst(pk,(x+r.normal(0,.15),.3+r.normal(0,.1),z+r.normal(0,.15)),s=.05) for _ in range(6)]) for x,z in ((-1.4,4.3),(1.5,4.2))]; ac=F_('act',(.62,.44,.40),coat=.2)
AK=[tube(np.column_stack([np.linspace(-6,6,40),0*np.linspace(0,1,40)+r.uniform(.2,3),-1.75-r.uniform(0,.9)+.15*np.sin(np.linspace(0,9,40)+i)]),.022,ac,6) for i in range(26)]
view=std((.7,-11.9,1.3),(-.05,0,.25))
def frame(f):
    a=2*np.pi*f/110; up=ss(f,0,50); zl=ZL-1.9*(1-up); [put(o,(0,0,-1.9*(1-up))) for o in AK]; NU_.location.z=-6.0-1.2*(1-up); wb=.05*math.sin(a); d1=ss(f,34,66); d2=ss(f,84,120); W1=lambda x,y,zz=0:.07*np.sin(x*1.1+a)+.05*np.sin(y*1.4-a)
    UP.go(lambda x,y:ZU+W1(x,y)); LO.go(lambda x,y:zl+W1(x+2,y)+.34)
    zu=lambda x,y:ZU-.34+float(W1(np.float64(x),np.float64(y))); lo=lambda x,y:zl+.34+float(W1(np.float64(x)+2,np.float64(y)))
    put(M2,(X2,-.80,zu(X2,-.8)),(0,.04*math.sin(a),0)); put(M1,(X1,-.70,zu(X1,-.7)),(0,.05*math.sin(a+1),0)); 
    for i,(e,x,y) in enumerate(BK): put(e,(x,y,zu(x,y)),(0,.05*math.sin(a+i),0),s=.92)
    # native gap: groove tip at zu-1.60; receptor tip at lo+1.32. the last bit of the approach is done by stretching both membranes with a gentle dome
    gz=zu(X2,-.8)-1.60; tz=lo(X2,-.8)+1.30; k=d1*(gz-tz); put(TR,(X2,-.82,lo(X2,-.8)+k),(0,-.05*math.sin(a)*(1-d1),0)); put(C4,(X2-.98+.24*d1,-.62,lo(X2-.8,-.6)+k*.6),(0,.10+.12*d1,0))
    for i,o in enumerate(B7): x=1.55+.62*i; put(o,(x-.05*i*d2,-.80,zu(x,-.8)),(0,.05*math.sin(a+2+i),0),s=1.12)
    for i,o in enumerate(C28): x=1.55+.60*i; z0=lo(x,-.8); kk=d2*(zu(x,-.8)-1.12*1.06-(z0+1.32)); put(o,(x+.55*(1-d2),-.82,z0+kk),(0,.12*(1-d2)*math.sin(a*2+i),0),s=1.06)
    for i,(e,x,y) in enumerate(OT): put(e,(x,y,lo(x,y)),(0,.08*math.sin(a+i*2),0))
    for k_,(o,x,z,t) in enumerate(((hl[0],X2,gz-.02,60),(hl[1],1.85,zu(1.8,-.8)-1.24,116))): g=ss(f,t,t+8)*(1-ss(f,t+8,t+34)); put(o,(x,-.55,z),s=A_([.52,.10,.20])*g+1e-4,hide=g<=.01)
    for o,w,u,v in SG:
        t0=70 if w else 124; g=(f-t0)/48.-u; q=g%1; x=X2 if w else 1.85; put(o,(x+v[0]*(.18+.55*q),-1.0+.1*v[1],zl-.45-2.7*q),s=.060*min(1,8*q,5*(1-q))+1e-4,hide=g<0)
