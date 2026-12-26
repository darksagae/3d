# below the skin: a circle of three signals. MODE=on 0..230: dendritic cell -> T cell -> skin -> dendritic cell. MODE=bio 0..230: factory antibodies catch the signals, the skin calms down
exec(open(HERE+'/lib.py').read()); BIO=os.environ.get('MODE','on')=='bio'; r=R3(5); Y0=-1.; W=.46; KX=2*np.pi/2.4
collagen(34,(-5.5,5.5),(1.2,2.6),(-6,2.2),3,r=(.015,.05),col=(.52,.32,.30)); TV=Tube(x=(-6,6),z=-4.05,y=-.05,wall=.08,n=9,Rc=.28,sp=2.6,q=.6,m=F_('ti3',(.88,.44,.36),bump=.3,coat=.3))
KM=[F_(f'kc{i}',c,bump=.25,nscale=5,mottled=.1) for i,c in enumerate(((.66,.40,.38),(.92,.62,.56),(.96,.74,.64)))]; v_,f_=ico(3); bx=np.sign(v_)*np.abs(v_)**.55; bx/=np.abs(bx).max(0); ME=[data(bx*(1+.05*nz(bx,2.2,i+1))[:,None],f_,KM[1 if i<4 else 2]) for i in range(8)]; MB=[data(bx*(1+.05*nz(bx,2.2,i+1))[:,None],f_,KM[0]) for i in range(4)]; NU=ball(F_('nu'),2,b=.05)
SK=[(inst(ME[(c+q)%8]),inst(NU),c,q) for c in range(-10,11) for q in range(-14,9)]; BA=[(inst(MB[j%4]),inst(NU),j) for j in range(-30,31)]; bkp=obj([[-6,-.5,3.3],[6,-.5,3.3],[6,-.5,8],[-6,-.5,8]],[[0,1,2,3]],F_('bkk',(.80,.48,.46),bump=.2,nscale=3,rough=.6,coat=.05)); xs_=np.linspace(-8,8,3000)
D=dendritic(.72,5,La=1.0); DP=A_([-1.75,-.9,-1.75]); T=lymphocyte(.74,31,col=(.40,.58,.80)); TP=A_([1.75,-.9,-1.55]); rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.74,(0,np.pi/2-a,0),.75,par=T.e) for a in np.arange(14)*2*np.pi/14]
G=[(F_('i23',(.98,.52,.14),coat=.4)),(F_('i17',(.96,.34,.62),coat=.4)),(F_('ifb',(.98,.86,.24),coat=.4))]
SG=[beads([[-.07,0,-.02],[.06,0,.05]],[.085,.07],G[0],l=2),beads([[-.07,0,0],[.07,0,0]],[.08,.08],G[1],l=2),beads([[0,0,0]],[.085],G[2],l=2)]
AR=[(A_([-1.05,-1.35,-2.05]),A_([0,-1.35,-2.55]),A_([1.05,-1.35,-1.95])),(A_([2.0,-1.35,-.85]),A_([2.75,-1.35,1.1]),A_([1.55,-1.35,2.55])),(A_([-1.4,-1.35,2.5]),A_([-2.75,-1.35,1.0]),A_([-2.05,-1.35,-.95]))]
bz=lambda K,u:K[0]*(1-u)**2+2*K[1]*u*(1-u)+K[2]*u*u; T0=(22,78,140); PR=62.; NP=18
S=[(inst(SG[k]),k,(j+.0)/NP,r.normal(0,1,3)*A_([.16,.08,.16]),r.uniform(0,6),j) for k in range(3) for j in range(NP)]
AB=[]
if BIO:
    ym=[igY(F_('ab1',(.36,.66,.95),coat=.4),1.35),igY(F_('ab2',(.45,.88,.80),coat=.4),1.35)]
    for k in range(2):
        for j in range(NP): u=.22+.56*((j*7)%NP)/NP; q=bz(AR[k],u)+S[k*NP+j][3]*A_([2.6,1,2.6]); q[1]=-1.42-.05*(j%3); an=r.uniform(0,6.28); AB.append((inst(ym[k]),k,j,u,q,an,A_([(-4.6 if j%2 else 4.6),-1.6,r.uniform(-3,2)])))
NE=[(neutrophil(.30,60+i,l=4),x,t) for i,(x,t) in enumerate(((.3,120),(-.75,138),(.75,156),(-.2,172)))] if not BIO else []
view=std((.4,-13.0,1.1),(0,0,.05))
def cyc_(j,f,t0):   # position 0..1 of particle j that is sent out again and again from frame t0 on; -1 = not yet
    g=(f-t0)/PR-j/NP; return -1 if g<0 else g%1
CT=[]   # catching: first pass of particle j that starts after frame 50+, it stops at its antibody
if BIO:
    for o,k,j,u,q,an,st in AB: t0=-PR*3; n=math.ceil((45+25*k-t0)/PR-j/NP); CT.append(t0+(n+j/NP)*PR+u*PR)
def frame(f):
    a=2*np.pi*f/120; s=ss(f,105,200) if not BIO else 1-.92*ss(f,130,222); zb=lambda x:3.05+(.10+.62*s)*np.cos(KX*x)-.25*s; TV.set(lambda x:.46+.02*np.sin(x*1.3),f,T=42)
    ph=f/120.+ (0 if BIO else 2.2*max(0,(f-105)/60.)**1.5*.5) if not BIO else f/120.+2.6*(min(f,130)/60.+(1-math.exp(-max(0,f-130)/40.))*40/60.)
    for o,n,c,q in SK:
        u=q+ph+.5*(c%2); x=c*W; z=zb(x)-.25+.42*u; h=u<0 or z>7; hide(o,h); hide(n,h)
        if not h: put(o,(x,Y0-.03*(c%2),z),(0,0,0),A_([W*.53,.17,.215])*max(ss(u,.45,1.3),.001)); put(n,(x,Y0-.185,z),s=A_([.10,.05,.10])*max(ss(u,.45,1.3),.001))
    zz=zb(xs_); al=np.r_[0,np.cumsum(np.hypot(np.diff(xs_),np.diff(zz)))]; al-=al[1500]
    for o,n,j in BA:
        x=float(np.interp(j*.33,al,xs_)); h=abs(x)>4.4; hide(o,h); hide(n,h)
        if h: continue
        t=math.atan(-(.10+.62*s)*KX*math.sin(KX*x)); p=A_([x-.12*math.sin(t),Y0-.20,float(zb(x))+.12*math.cos(t)]); put(o,p,(0,-t,0),(.175,.15,.22)); put(n,p+A_([0,-.135,0]),(0,-t,0),(.088,.045,.115))
    dw=ss(f,4,24) if not BIO else 1.; tw=ss(f,70,95) if not BIO else 1-ss(f,140,200); D.at(DP+.03*A_([math.sin(a),0,math.cos(a)]),(0,.05*math.sin(a),0),sc=.90+.12*dw+.03*dw*math.sin(f*.25)); T.at(TP+.03*A_([math.cos(a),0,math.sin(a)]),(0,.07*math.sin(a),0),sc=.86+.17*tw+.03*tw*math.sin(f*.25+1))
    for (o,k,u0,w,q,j) in S:
        if BIO:
            t0=-PR*3
            if k<2:
                tc=CT[k*NP+j]; ab=AB[k*NP+j]
                if f>=tc-.4*PR*ab[3]:   # last flight: bends to its antibody
                    g=min(1,(f-(tc-ab[3]*PR))/(ab[3]*PR)); m=ss(g,.3,1); an=ab[5]; tip=ab[4]+1.35*A_([.13*math.cos(an)+.18*math.sin(an),0,-.13*math.sin(an)+.18*math.cos(an)])+A_([0,-.02,0]); put(o,(bz(AR[k],ab[3]*max(g,0))+w*math.sin(np.pi*min(1,2*ab[3]*max(g,0))))*(1-m)+tip*m,(0,q,0),1.,hide=False); continue
            g=cyc_(j,f,t0)
            if k==2 and f>150 and (f-t0)/PR-j/NP-g>(150-t0)/PR-j/NP: put(o,hide=True); continue
        else: g=cyc_(j,f,T0[k])
        put(o,bz(AR[k],max(g,0))+w*math.sin(np.pi*max(g,0))*1.6,(0,q+f*.05,0),min(1,9*g,9*(1-g))+1e-4,hide=g<=0)
    for i,(o,k,j,u,q,an,st) in enumerate(AB): m=ss(f,8+(j*5)%30,46+(j*5)%30); put(o,st*(1-m)+q*m+.02*A_([math.sin(a+j),0,math.cos(a+j)])*0,(0,an+2.5*(1-m),0),1.)
    for c,x,t0 in NE: k=ss(f,t0,t0+62); g=ss(f,t0-4,t0+10); p=A_([x+.35*math.sin(3*k+x),-1.15,-4.0+6.3*k]); c.at(p,(0,2.5*k,0),sc=max(g,.001)); hide(c.e,g<.01)
