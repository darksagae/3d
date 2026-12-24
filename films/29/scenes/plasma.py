# a B cell holding a germ gets permission from a helper T cell, grows into a plasma cell and pours out antibodies: first IgM (five joined), then IgG, some IgA and IgE. 0..240
exec(open(HERE+'/lib.py').read()); r=R3(5); C0=A_([0,0,.25]); RB=1.12
B=Cell(1.,4,mem=F_('bm',(.62,.48,.74),bump=.3),cyt=F_('bc',(.82,.70,.90),rough=.55,coat=.1),nuc=((0,0,.60,.58,.2),),rough=.05,nucm=F_('ln',(.26,.12,.36),bump=.4,nscale=4,mottled=.35)); BN,BNV=B.nuc[0]; BNC=BNV.mean(0)
# folded factory layers (endoplasmic reticulum), growing in as the cell matures
er=F_('er',(.36,.44,.78),bump=.25,coat=.3); dot=ball(F_('rib',(.22,.24,.52),coat=.3),1); ER=[]; EE=empty(); EE.parent=B.e
for k in range(8):
    R=.42+.075*k; an=np.linspace(-2.05+.05*k,2.05-.05*k,70); P=np.column_stack([-.28+R*1.10*np.cos(an),0*an-.335,R*1.06*np.sin(an)*(1-.05*np.cos(an*5+k))]); k_=(np.hypot(P[:,0],P[:,2])<.90); P=P[k_]
    if len(P)<8: continue
    j=np.split(np.arange(len(P)),np.where(np.diff(np.where(k_)[0])>1)[0]+1); [ER.append(tube(P[q],.021,er,7,par=EE)) for q in j if len(q)>5]; [ER.append(inst(dot,p+[r.uniform(-.02,.02),-.022,r.uniform(-.02,.02)],s=.014,par=EE)) for p in P[::3]]
rcp=igY(F_('bcr',(.95,.66,.24),coat=.3),1.); BR=[(inst(rcp,par=B.e),a) for a in np.arange(16)*2*np.pi/16+.2]
GE=germ(vi=True,L=.36,R=.14,fl=6,seed=3); frag=ball(glow('pep',(.98,.24,.18),.5),2); FR=[(inst(frag,par=B.e),r.normal(0,1,3),r.uniform()) for _ in range(12)]
T=lymphocyte(.92,21,col=(.40,.58,.80)); rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.92,(0,np.pi/2-a,0),par=T.e) for a in np.arange(13)*2*np.pi/13]
sg=ball(glow('sg',(.40,.95,.50),.7),2); SG=[(inst(sg),r.uniform(),r.normal(0,1,2)) for _ in range(24)]
kinds=[(igM(s=1.05),0),(igY(s=1.35),1),(igY(F_('ige',(.90,.36,.30),coat=.3),1.35),2),(igA(s=1.15),3)]; AB=[]; nA=170
for i in range(nA): u=i/nA; k=0 if u<.34 else [1,1,3,1,1,2,1,3][i%8]; AB.append((inst(kinds[k][0]),104+126*u,i*2.39996,r.uniform(.8,1.2),r.uniform(0,6,3),r.normal(0,1),k))
oth=[(lymphocyte(.72,40+i,col=(.62,.48,.74),l=4),A_(p)) for i,p in enumerate(((-3.1,2.2,3.9),(2.9,2.6,3.6),(-2.9,2.4,-3.6),(3.2,2.4,-2.9),(.2,3.0,4.9),(.4,2.8,-4.6)))]; collagen(34,(-8,8),(3.2,5.4),(-6.6,6.6),4)
view=std((.5,-13.0,1.1),(0,0,.0))
def frame(f):
    a=2*np.pi*f/120; m=ss(f,78,128); sc=RB*(1+.42*m); c=C0+A_([0,0,.05*math.sin(a)]); B.at(c,(0,.10*math.sin(a),0),sc=sc); B.deform(lambda V:V*A_([1+.20*m,1,1+.02*math.sin(f*.3)*m*0]))
    q=BNV*A_([1+.0*m,1,1])*(1-.36*m)+A_([-.50*m,-.33*.36*m*.0,.02*m]); q[:,1]+=BNC[1]*.36*m; setv(BN,q)
    EE.scale=(max(m,.01)*1.18,1,max(m,.01)); hide(EE,m<.05)
    lose=1-ss(f,92,126)
    for o,an in BR: d=A_([math.cos(an),0,math.sin(an)]); put(o,d*A_([1+.20*m,0,1])*1.13+A_([0,-.30,0]),(0,np.pi/2-an,0),s=.95*lose+1e-3,hide=lose<.02)
    k=ss(f,0,26); w=ss(f,26,50); dg=ss(f,46,70); p=A_([2.6,-.6,3.9])*(1-k)+(C0+A_([.98,-.45,1.02]))*k; p=p*(1-w)+(C0+A_([.52,-.46,.62]))*w; put(GE,p,(0,-.8+.25*math.sin(f*.09)*(1-k),0),s=max(1-.55*w-.45*dg,.01),hide=dg>.98)
    for o,v,u in FR: g=ss(f,50+10*u,74+14*u); an=np.pi+.9*(u-.5); st=A_([.47+.10*v[0],-.42,.55+.10*v[2]]); e_=A_([1.0*math.cos(an),-.36,1.0*math.sin(an)]); mid=A_([.05+.2*v[0],-.42,.86]); P_=st*(1-g)**2+2*mid*g*(1-g)+e_*g*g; put(o,P_,s=.055*min(1,8*g)*(1-ss(f,112,130))+1e-4,hide=g<=.01 or f>130)
    x=ss(f,34,72); y=ss(f,112,150); T.at(A_([-4.6,0,.6])*(1-x)+A_([-2.18,0,.35])*x+A_([-2.9,.6,.8])*y+A_([0,0,.04*math.cos(a)]),(0,.1*math.sin(a+1)-(1-x),0))
    for o,u,v in SG: g=(f-72)/30.-u*.8; q=min(max(g,0),1); put(o,A_([-1.42,-.42,.35+.28*v[0]])+A_([1.15*q,0,-.1*q+.15*v[1]*q]),s=.052*min(1,6*q,5*(1-q))+1e-4,hide=g<=0 or g>=1)
    for o,t0,an,sp,rt,v,k in AB:
        g=max(f-t0,0); d=1.0*ss(g,0,1)*(.0)+.058*sp*g/(1+.0045*g); e0=A_([1.75*math.cos(an),-.55-.25*(v>0),1.50*math.sin(an)]); D=A_([math.cos(an),-.10*v,1.08*math.sin(an)]); put(o,C0+e0*(.80+.2*min(g/10,1))+D*d,(rt[0]*.25*(k!=0),rt[1]+.012*g*(1 if v>0 else -1),0),s=min(1,g/9)*1.0+1e-4,hide=g<=0)
    for i,(o,p) in enumerate(oth): o.at(p+.06*A_([math.sin(a+i),0,math.cos(a+i)]))
