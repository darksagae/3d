# inside a macrophage. 0-110: typhoid sits in a bubble, pushes needles through its wall, lysosomes stay away, the germ divides. 110-230: a T H one cell sends interferon gamma; the lysosomes join, acid and radicals fill the bubble, the germs break up.
exec(open(HERE+'/lib.py').read()); r=R3(5); Y0=-1.; M=Cell(3.05,3,mem=F_('mam',(.70,.46,.60),bump=.35,nscale=5),cyt=F_('mac',(.86,.66,.74),rough=.55,bump=.3,coat=.1),feet=(((.8,-.1,.6),.30,.06),((-.75,0,.62),.26,.05),((.62,0,-.8),.26,.05)),nuc=((-.46,-.56,.34,.24,.4),),rough=.03,l=5); MC=A_([.25,1.55,-1.0]); CF=Y0-.15   # the cut face looks at us
BC=A_([.62,CF-.12,-.55]); wall=ball(see('phw',(.99,.93,.80),.22,rough=.12,coat=.8),5,b=.02); BW=inst(wall); rimm=F_('phr',(.98,.84,.60),coat=.5); t=np.linspace(0,2*np.pi,90); RM=inst(tubed(np.column_stack([np.cos(t),0*t,np.sin(t)]),.030,rimm,8)); INN=inst(ball(F_('phi',(.60,.36,.40),bump=.2,rough=.6),4,(1,.12,1)))
G=[germ(SALM(),L=.40,R=.155,vi=False,fl=0,seed=i) for i in range(4)]; frg=ball(SALM(),2,b=.15); FR=[(inst(frg),i%4,r.normal(0,1,3),r.uniform(.05,.10)) for i in range(48)]
nd=beads([[0,0,0],[0,0,.10],[0,0,.20],[0,0,.30],[0,0,.40]],[.05,.035,.032,.03,.028],glow('ndl',(.55,.90,.98),.35),l=2); ND=[(inst(nd),i*2*np.pi/9+.2) for i in range(9)]; ef=ball(glow('eff',(.45,.85,.98),.5),2); EF=[(inst(ef),i%9,r.uniform(),r.normal(0,1,3)) for i in range(54)]
ly=ball(F_('lys',(.56,.24,.56),bump=.25,coat=.45),4,b=.03); lg=ball(F_('lyg',(.98,.72,.30),coat=.4),2); LY=[]
for i in range(9): a=(4.35+i*5.30/8); e=empty(); inst(ly,s=.27,par=e); [inst(lg,A_([.17*math.cos(q),-.24,.17*math.sin(q)]),s=.045,par=e) for q in (.3,1.6,2.9,4.1,5.3)]; LY.append((e,a,2.02+.22*(i%2),118+5*((i*4)%9)))
ros=ball(glow('ros',(1.,.62,.15),1.4),2); RS=[(inst(ros),r.uniform(),r.uniform(0,2*np.pi),r.uniform(.1,.95),r.uniform(0,6)) for _ in range(80)]
T=lymphocyte(.80,31,col=(.40,.58,.80)); rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.80,(0,np.pi/2-a,0),.8,par=T.e) for a in np.arange(14)*2*np.pi/14]
im=beads([[0,0,0],[.10,0,.04],[-.09,0,.05]],[.095,.08,.08],glow('ifg',(.40,.90,.50),.35),l=2); IG=[(inst(im),i/22.,r.normal(0,1,3)) for i in range(22)]
view=std((.4,-13.0,1.1),(0,0,.05))
def frame(f):
    a=2*np.pi*f/120; M.at(MC+A_([0,0,0]),(0,0,0)); d1=ss(f,22,52); d2=ss(f,66,100); R=.95+.22*d1+.30*d2; jn=ss(f,122,172); kill=ss(f,150,206); put(BW,BC,s=(R,.55,R)); put(RM,BC+A_([0,-.05,0]),s=(R,1,R)); put(INN,BC+A_([0,.10,0]),s=R*.985); INN.color=(1,1,1,1)
    # one germ, then two, then four
    P1=[(-.0,0),(.0,0)]; L_=[(-.52,.30),(.50,.34),(-.46,-.38),(.54,-.32)]
    for i,g in enumerate(G):
        side=1 if i%2 else -1; up=1 if i<2 else -1; x=.50*side*d1; z=.36*up*d2; x_=x*(1-d2)+L_[i][0]*d2; z_=z*(1-d2)+L_[i][1]*d2; s=1.12*(1-.75*kill); put(g,BC+A_([x_,-.14-.01*i,z_+.03*math.sin(a+i)]),(0,.35*math.sin(i*2.1)*d2+.12*math.sin(a+i),0),max(s,.001)); hide(g,kill>.97)
    for o,i,v,s in FR: k=ss(f,150+8*(i%4),196+8*(i%4)); gn=ss(f,204,228); p=BC+A_([L_[i][0],-.18,L_[i][1]])+A_([.24*v[0],-.05,.20*v[2]])*k; put(o,p,s=s*min(1,3*k)*(1-.9*gn)+1e-4,hide=k<=.02)
    n_=ss(f,10,34)*(1-ss(f,112,128))
    for o,q in ND: put(o,BC+A_([(R-.16)*math.cos(q),-.22,(R-.16)*math.sin(q)]),(0,np.pi/2-q,0),max(n_,.001)); hide(o,n_<.02)
    for o,j,u,v in EF: q=ND[j][1]; g=((f-26)/46.-u); w=g%1; p=BC+A_([(R+.25+.62*w)*math.cos(q+.18*v[0]*w),-.24,(R+.25+.62*w)*math.sin(q+.18*v[0]*w)]); put(o,p,s=.045*min(1,8*w,4*(1-w))*n_+1e-4,hide=g<0 or n_<.02)
    for i,(e,q,D0,t0) in enumerate(LY):
        come=ss(f,2+3*i,30+3*i)*.35*(1-ss(f,34,60)); k=ss(f,t0,t0+34); ab=ss(f,t0+26,t0+44); D=D0-come; q_=q+.05*math.sin(a+i); D=D*(1-k)+(R-.02)*k; pz=BC+A_([D*math.cos(q_)*(1-.13*(1-k)*max(0,math.cos(q_))),-.16,D*math.sin(q_)*(1 if math.sin(q_)>0 else 1.0)]); put(e,pz,(0,.3*math.sin(a+i),0),max(1-ab,.001)); hide(e,ab>.98)
    for o,u,q,rr,ph in RS: on=ss(f,140+30*u,150+30*u)*(1-ss(f,212,228)); tw=.6+.4*math.sin(f*.35+ph); put(o,BC+A_([R*.88*rr**.5*math.cos(q),-.30,R*.88*rr**.5*math.sin(q)]),s=.040*on*tw+1e-4,hide=on<.02)
    k=ss(f,92,126); T.at(A_([-4.9,Y0-.3,5.0])*(1-k)+A_([-1.55,Y0-.3,3.15])*k+.03*A_([math.sin(a),0,math.cos(a)]),(0,-1.5*(1-k)+.08*math.sin(a),0)); hide(T.e,k<=0)
    for o,u,v in IG: g=(f-122)/40.-u; q=g%1; p=A_([-1.25+.35*v[0],Y0-.55,2.45])*(1-q)+A_([-.35+.9*v[0],CF-.35,.95+.2*v[2]])*q; put(o,p,v+f*.02,min(1,8*q,5*(1-q))+1e-4,hide=g<0)
