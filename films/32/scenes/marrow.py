# the inside of a bone. MODE=home: empty marrow; donor stem cells arrive by the blood, slip out, settle and grow into all kinds of blood cells. MODE=gvl: donor T cells find the last leukaemia cells. 0..220
exec(open(HERE+'/lib.py').read()); GV=os.environ.get('MODE','home')=='gvl'; r=R3(5); ZV=.35; bn=F_('spb',(.94,.86,.70),bump=.35,nscale=5,rough=.55,coat=.1)
sp=lambda K,n=60:__import__('scipy.interpolate',fromlist=['x']).CubicSpline(np.linspace(0,1,len(K)),A_(K))(np.linspace(0,1,n))
for K,R in (([[-5,0,5.6],[-2.6,.1,4.75],[0,0,5.15],[2.4,.1,4.6],[5,0,5.5]],.62),([[-5,.2,-4.9],[-2.2,0,-4.35],[.4,.1,-4.85],[2.8,0,-4.3],[5,0,-5]],.66),([[-3.9,.3,5.2],[-4.0,.2,2.6],[-3.6,.3,0],[-4.1,.2,-2.6],[-3.7,.3,-4.8]],.50),([[3.8,.3,5.],[4.05,.2,2.4],[3.75,.3,-.2],[4.1,.2,-2.6],[3.8,.3,-4.8]],.50)): P=sp(K); inst(tubedr(P,R*(1+.16*np.sin(np.linspace(0,11,60)+R*9)),bn,24))
for K,R in (([[-3.2,2.6,5],[-1.4,2.8,1.6],[-1.7,2.7,-1.4],[-.4,2.8,-5]],.40),([[1.2,3.,5],[2.2,3.,1.8],[1.2,3.,-1.2],[2.4,3.,-5]],.42),([[-4,3.2,2.3],[-1,3.,1.9],[2,3.1,2.2],[4,3.,1.6]],.32)): inst(tubedr(sp(K),R,bn,18))
TV=Tube(x=(-6,6),z=ZV,y=-.05,wall=.09,n=11,Rc=.34,sp=2.6,q=.6,m=F_('ti3',(.88,.44,.36),bump=.3,coat=.3)); ad=ball(F_('adi',(.96,.84,.48),rough=.25,bump=.05,coat=.5),4,b=.03)
FA=[(inst(ad,(x,.75,z)),x,z,R) for x,z,R in ((-2.6,3.4,.62),(-1.2,2.35,.52),(.9,3.55,.58),(2.7,3.2,.60),(2.0,1.95,.46),(-2.7,-1.7,.56),(-.9,-3.2,.60),(1.1,-1.9,.50),(2.7,-2.9,.62),(-2.9,-3.4,.44),(.1,3.0,.40),(1.9,-3.7,.42))]
sm_=lambda R,s,c,**k:lymphocyte(R,s,col=c,l=4,**k); KD=[]   # kinds of daughter cells
def kid(i,R):
    k=i%6
    if k in(0,3): return inst(rbcd(R*.92))
    if k==1: return neutrophil(R,60+i,l=4).e
    if k==2: return Cell(R,70+i,mem=F_('ery',(.72,.36,.50),bump=.3),cyt=F_('eryc',(.90,.58,.66),rough=.55,coat=.1),nuc=((0,0,.52,.50,0),),l=4).e
    if k==4: return lymphocyte(R*.88,80+i,col=(.40,.58,.80),l=4).e
    return macrophage(R*1.02,90+i,l=4,gran=()).e
SP=[(-2.35,2.2),(.15,1.9),(2.55,2.35),(-1.5,-1.75),(.75,-2.1),(2.6,-1.6)]; sc_=(.92,.78,.42); fr=lambda x,z:abs(z-ZV)>1.05 and abs(x)<3.25+.05*z*0 and -3.75<z<4.15
if not GV:
    ST=[]
    for i,(x,z) in enumerate(SP): c=lymphocyte(.44,40+i,col=sc_,l=4); ST.append((c,x,z,8+11*i))
    PTS=[]; [PTS.extend([(p,i) for p in pack(14,lambda u,w,x=x,z=z:fr(u,w) and np.hypot(u-x,w-z)<1.75 and np.argmin([np.hypot(u-a,w-b) for a,b in SP])==i,(x-1.8,x+1.8),(z-1.8,z+1.8),.66,i+3,P0=[(x,z)])]) for i,(x,z) in enumerate(SP)]
    KI=[(kid(j,.31),A_([p[0],r.uniform(-.75,-.2),p[1]]),i,108+7*np.hypot(p[0]-SP[i][0],p[1]-SP[i][1])*4+r.uniform(0,16),r.uniform(0,6),j) for j,(p,i) in enumerate(PTS)]
else:
    PTS=pack(56,fr,(-3.2,3.2),(-3.7,4.1),.70,3); BL_=[]; [BL_.append(p) for p in PTS if len(BL_)<9 and abs(p[0])<2.3 and p[1]>-3.1 and p[1]<3.5 and all(np.hypot(p[0]-q[0],p[1]-q[1])>1.55 for q in BL_)]; KI=[(kid(j,.31),A_([p[0],r.uniform(-.4,.2),p[1]]),0,0,r.uniform(0,6),j) for j,p in enumerate(PTS) if min(np.hypot(p[0]-q[0],p[1]-q[1]) for q in BL_)>.6]
    BLA=[]
    for j,p in enumerate(BL_): c=Cell(.47,50+j,mem=F_('blm',(.46,.22,.30),bump=.4),cyt=F_('blc',(.66,.42,.50),rough=.55,coat=.1),nuc=((.03,.03,.74,.72,j),),rough=.10,nucm=F_('bln',(.24,.05,.13),bump=.5,nscale=5,coat=.25),l=4); BLA.append((c,A_([p[0],-.75,p[1]]),46+15*j))
    rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); TK=[]
    for j in range(len(BL_)): c=lymphocyte(.40,30+j,col=(.40,.58,.80),l=4); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.40,(0,np.pi/2-a,0),.42,par=c.e) for a in np.arange(10)*2*np.pi/10]; TK.append(c)
    gz=ball(glow('gzm',(.98,.34,.22),.7),2); GZ=[(inst(gz),i%len(BL_),r.uniform(),r.normal(0,1,3)) for i in range(72)]; bb=ball(F_('blc'),2,b=.08); BB=[(inst(bb),j,q*np.pi/4+.2*j,r.uniform(.08,.14)) for j in range(len(BL_)) for q in range(8)]
view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120; TV.set(lambda x:.56+.03*np.sin(x*1.3),f,T=42)
    for o,x,z,R in FA: s=1. if not GV else .72; s=1-.30*ss(f,120,210) if not GV else s; put(o,(x,.75,z+.02*math.sin(a+x)),s=R*s)
    if not GV:
        for c,x,z,t0 in ST:
            k=ss(f,t0-6,t0+34); q=ss(f,t0+38,t0+74); p=A_([-5.4+(x+5.4)*k,-.72,ZV+.10*math.sin(f*.1+x)*(1-q)])*(1-q)+A_([x,-.78,z])*q; dv=ss(f,96,112); c.at(p+.03*A_([math.sin(a+x),0,math.cos(a+z)]),(0,4*(1-k)+.1*math.sin(a+x),0),sc=1+.14*dv*math.sin(f*.16+x)**2)
        for e,p,i,t0,ph,j in KI: k=ss(f,t0,t0+26); s0=A_([SP[i][0],-.60,SP[i][1]]); put(e,s0*(1-k)+p*k+.03*A_([math.sin(a+ph),0,math.cos(a+ph)]),((1.1,.4,ph) if j%6 in(0,3) else (0,.15*math.sin(a+ph),0)),max(k,.001)); hide(e,k<=.02)
        return
    for e,p,i,t0,ph,j in KI: put(e,p+.03*A_([math.sin(a+ph),0,math.cos(a+ph)]),((1.1,.4,ph) if j%6 in(0,3) else (0,.15*math.sin(a+ph),0)),1.)
    for j,((c,p,t0),t) in enumerate(zip(BLA,TK)):
        d=ss(f,t0+40,t0+70); gone=ss(f,t0+62,t0+92); s=(1-.45*d)*(1-gone); c.at(p+.03*A_([math.sin(a+j),0,math.cos(a+j)]),(0,.1*math.sin(a+j),0),sc=max(s,.001)); hide(c.e,s<.02)
        sd=1 if p[0]<.5 else -1; an=(.6+.5*(j%3)) if sd>0 else np.pi-.6-.5*(j%3); tp=p+A_([.82*math.cos(an),-.12,.82*math.sin(an)]); k=ss(f,t0-40,t0); st=A_([4.9 if j%2 else -4.9,-.9,ZV+.1]); md=A_([tp[0]*.6,-.95,ZV]); q=st*(1-k)**2+2*md*k*(1-k)+tp*k*k; lv=ss(f,t0+88,t0+140); t.at(q+A_([.06*lv*sd,0,.12*lv])+.02*A_([math.sin(a+j),0,math.cos(a)]),(0,3*(1-k),0)); hide(t.e,k<=0)
    for o,j,u,v in GZ: c,p,t0=BLA[j]; sd=1 if p[0]<.5 else -1; an=(.6+.5*(j%3)) if sd>0 else np.pi-.6-.5*(j%3); g=(f-t0-10-26*u)/22.; q=min(max(g,0),1); s0=p+A_([.55*math.cos(an),-.35,.55*math.sin(an)]); put(o,s0*(1-q)+(p+A_([.16*v[0],-.32,.16*v[2]]))*q,s=.040*min(1,6*q)*(1-ss(q,.8,1))+1e-4,hide=g<=0 or g>=1)
    for o,j,an,s in BB: c,p,t0=BLA[j]; k=ss(f,t0+44,t0+64); g=ss(f,t0+56,t0+110); R_=.30+.14*k+.55*g; put(o,p+A_([R_*math.cos(an),-.1,R_*math.sin(an)-.15*g]),s=s*k*(1-g)+1e-4,hide=k<=.02 or g>=.98)
