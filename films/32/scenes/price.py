# the T cells sleep, a virus wakes. One cell swells to a giant with a dark body in a clear ring in its nucleus (owl eye), virus leaves it and the neighbours follow. 0..210
exec(open(HERE+'/lib.py').read()); r=R3(5); em=F_('ep1',(.88,.58,.50),bump=.3); ec=F_('ep2',(.97,.77,.70),rough=.6,bump=.25,coat=.05)
PO=[(0,-.55,1.05,0),(-2.05,.15,.98,92),(2.1,-.25,.98,104),(-1.15,-2.35,.95,120),(1.25,-2.35,.95,999),(-3.15,-1.85,.92,999),(3.2,-2.1,.92,999),(.05,-4.15,.95,999),(-2.3,-4.0,.95,999),(2.4,-4.1,.95,999)]; C=[]
hl=F_('halo',(.93,.86,.94),rough=.5,bump=.1,coat=.1); ib=F_('incl',(.17,.04,.16),bump=.4,nscale=5,coat=.35); vr=ball(F_('cmv',(.80,.24,.42),bump=.5,nscale=9,coat=.4),2,b=.08,fr=8)
for i,(x,z,R,t0) in enumerate(PO):
    c=Cell(R,30+i,mem=em,cyt=ec,nuc=((0,.0,.36,.34,i*.8),),gran=((F_('mit',(.60,.22,.18)),12,.04,.055),),rough=.05); h=inst(ball(hl,4,(.60,.20,.58),b=.03),par=c.e); b=inst(ball(ib,4,(.38,.26,.40),b=.07,fr=3,seed=i),par=c.e); vs_=[(inst(vr,par=c.e),p) for p in pack(26,lambda x,z:.60<np.hypot(x,z)<.86,(-1,1),(-1,1),.13,i+3)]; C.append((c,x,z,R,t0,h,b,vs_))
T=[]; rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],F_('recd',(.62,.56,.40),coat=.2),l=2)
for i,(x,z,R) in enumerate(((-2.35,3.55,.66),(-.35,4.1,.62),(1.75,3.4,.68),(3.3,4.35,.6),(-3.6,4.75,.55),(.55,2.75,.0))):
    if R==0: continue
    c=lymphocyte(R,20+i,col=(.44,.50,.58)); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*R,(0,np.pi/2-a,0),.7,par=c.e) for a in np.arange(11)*2*np.pi/11]; T.append((c,x,z,r.uniform(0,6)))
VR=[(inst(vr),r.uniform(0,2*np.pi),r.uniform(),r.normal(0,1,3),i%5) for i in range(90)]; collagen(40,(-8,8),(1.8,5),(-6.6,6.6),4); view=std((.4,-13.0,1.1),(0,0,.0))
def frame(f):
    a=2*np.pi*f/120
    for i,(c,x,z,R,t0,h,b,vs_) in enumerate(C):
        k=ss(f,t0+8,t0+92) if t0<900 else 0.; g=1+(.52 if i==0 else .22)*k; push=0 if i==0 else .42*ss(f,8,100)*(1 if i<5 else .25); d=A_([x,z+.55]); n=np.hypot(*d)+1e-6; p=A_([x+(d[0]/n)*push,.0 if i else -.25,z+(d[1]/n)*push]); c.at(p+.03*A_([math.sin(a+i),0,math.cos(a+i)]),(0,.03*math.sin(a+i),0),sc=g)
        no,nV=c.nuc[0]; ctr=nV.mean(0); setv(no,(nV-ctr)*(1+.72*k)+ctr); y=-.33*R-.34*R*(1+.72*k)*.76
        hk=ss(k,.25,.7); put(h,(0,y+.10,0),s=R*A_([.80,.8,.80])*max(hk,.001),hide=hk<.02); bk=ss(k,.40,.95); put(b,(0,y-.0,0),s=R*.92*max(bk,.001),hide=bk<.02)
        for j,(o,(u,w)) in enumerate(vs_): q=ss(k,.55+.015*j,.7+.015*j); put(o,(u*R,-.36*R,w*R),s=.052*q+1e-4,hide=q<.02)
    for c,x,z,ph in T: c.at((x+.05*math.sin(a*.5+ph),.0,z+.05*math.cos(a*.5+ph)),(0,.06*math.sin(a*.5+ph),0))
    tg=[1,2,3,1,2]
    for o,an,u,v,j in VR:
        t0=96+58*u; g=(f-t0)/52.; q=min(max(g,0),1); s=A_([1.62*math.cos(an),-.75,-.55+1.55*math.sin(an)]); i=tg[j]; e=A_([PO[i][0]*1.12+.5*v[0]*.6,-.62,PO[i][1]*1.1+.5*v[2]*.6]) if u<.7 else s+A_([2.6*math.cos(an),-.1,2.6*math.sin(an)]); m=(s+e)/2+A_([.5*v[0],-.3,.6*v[2]]); put(o,s*(1-q)**2+2*m*q*(1-q)+e*q*q,v+f*.03,s=.060*min(1,8*q,6*(1-q))+1e-4,hide=g<=0 or g>=1)
