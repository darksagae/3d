# apoptosis: a killer cell touches the middle cell and leaves; the cell shrinks, breaks into sealed parcels with "eat me" marks (red), and a macrophage takes them in. The neighbours stay well. 0..240
r=R3(17); view=std((.5,-13.8,1.4),(0,0,.1),fs=2.2); collagen(70,(-8,8),(2.4,5),(-6.8,6.8),4); mm=F_('hm',(.70,.42,.40),bump=.35); cc=F_('hc',(.90,.70,.64),rough=.55,coat=.1); nk=F_('hn',(.38,.15,.40),bump=.35); gm=F_('mig',(.74,.34,.16),coat=.3)
NB=[]; 
for i,(x,z) in enumerate(((-2.35,1.45),(2.35,1.45),(-2.45,-1.35),(2.4,-1.35),(0,-2.95),(0,3.0),(-3.9,0.05),(3.95,.1),(-2.3,4.2),(2.3,4.2),(-2.3,-4.1),(2.3,-4.1))): c=Cell(1.36,30+i,mem=mm,cyt=cc,nucm=nk,nuc=((.1*(i%3-1),.05,.40,.38,i),),gran=((gm,16,.045,.07),),l=5,rough=.045); NB.append((c,x,z,i))
C0=A_([0,-.1,.05]); MC=Cell(1.36,7,mem=mm,cyt=cc,nuc=(),gran=((gm,16,.045,.07),),l=5,rough=.045); NM=inst(ball(nk,4,(1,.72,.95),b=.04),C0+A_([0,-.42,0]),s=.54); py=F_('pyk',(.15,.03,.17),bump=.25,coat=.35); CR=[(inst(ball(py,3,(1,.6,.45),b=.08,seed=i)),i*2*np.pi/6+.3) for i in range(6)]
TK=Cell(.92,12,mem=F_('tk',(.34,.50,.72),bump=.35,nscale=6),cyt=F_('tkc',(.52,.68,.86),rough=.55,coat=.1),nuc=((-.05,-.12,.60,.58,0),),nucm=F_('tkn',(.20,.16,.40),bump=.4),l=5,rough=.06); rc=beads([[0,0,0],[0,0,-.12],[0,0,-.24]],[.07,.08,.10],F_('fasl',(.86,.62,.18),coat=.4),l=2); FL=[(inst(rc,par=TK.e),x) for x in np.linspace(-.5,.5,5)]
cas=blob(glow('cas',(1.,.62,.14),.9),4,.12,3,l=2); CA=[(inst(cas),r.uniform(0,2*np.pi),r.uniform()**.5,r.uniform(),r.uniform(0,6,3)) for _ in range(16)]
ps=ball(F_('ps',(.90,.10,.14),coat=.5),2); PC=[]
for i in range(9): a=i*2.4; q=0 if i==0 else .42+.62*math.sqrt(i/9); R_=.40+.14*r.uniform(-1,1); c=Cell(R_,60+i,mem=mm,cyt=cc,nucm=py,nuc=((0,0,.42,.36,i),) if i%3!=1 else (),gran=((gm,5,.10,.15),),l=4,rough=.03); mk=[inst(ps,A_([math.cos(b)*R_*1.0,-.10,math.sin(b)*R_*1.0]),s=.045,par=c.e) for b in np.linspace(0,2*np.pi,9)[:-1]+i]; PC.append((c,A_([q*math.cos(a),-.10*(i%3),q*math.sin(a)]),r.uniform(),mk))
MF=macrophage(1.45,3,feet=(((-.8,-.1,-.5),.5,.06),((-.2,0,-1.),.5,.05),((.8,0,.3),.32,.05),((-.9,0,.4),.35,.05)))
def frame(f):
    dead=ss(f,58,118); sp=ss(f,118,152); 
    for c,x,z,i in NB: sq=.10*ss(f,196,239); push=1-.10*ss(f,206,239)*(i<6); c.at((x*push,.05*(i%2),z*push+.03*math.sin(f*.05+i)),(0,.03*math.sin(f*.04+i*2),0))
    t1=ss(f,0,34); t2=ss(f,50,92); tk=A_([.35,-.75,2.0])*1.+A_([2.6,-.9,4.6])*(1-t1)+A_([-3.6,-.8,4.8])*t2; TK.at(tk,(0,.12*math.sin(f*.06),0)); [put(o,(x,-.25,-.86+.12*x*x)) for o,x in FL]
    s=1-.34*dead; bleb=math.sin(f*.45)*.03*dead; p=C0+A_([0,0,.02*math.sin(f*.05)]); MC.at(p,(0,.05*math.sin(f*.07),0)); g=s*(1-.55*sp); MC.e.scale=((s+bleb)*(1-.5*sp),s*(1-.5*sp),(s-bleb)*(1-.5*sp)); hide(MC.e,sp>=.55)
    n=ss(f,66,104); put(NM,p+A_([0,-.42*s,0]),(0,.3,0),s=max(1e-3,.54*(1-.30*n)*(1-ss(n,.7,1.)*.999)),hide=n>=.995 or sp>.5)
    for o,a in CR: k=ss(n,.35,.85); q=.30*s; put(o,p+A_([q*math.cos(a),-.56*s,q*math.sin(a)]),(0,-a+math.pi/2,0),s=max(1e-3,.21*k*(1-ss(sp,.0,.5))),hide=k<=0 or sp>=.5)
    for o,a,q,u,rt in CA: k=ss(f,40+34*u,54+34*u)*(1-ss(f,112+14*u,130+14*u)); an=a+f*.03*(1 if u>.5 else -1); put(o,p+A_([1.12*q*math.cos(an),-.60,1.12*q*math.sin(an)])*A_([s,1,s]),rt+f*.05,s=.62*k+1e-3,hide=k<=0)
    # macrophage comes from the upper right and takes the parcels one after another
    mk_=ss(f,128,172); mp=A_([1.0,-.75,1.55])*1.+A_([3.8,-.2,3.6])*(1-mk_)+A_([-.65,0,-1.05])*ss(f,172,226); MF.at(mp,(0,.10*math.sin(f*.05),0))
    for j,(c,q,u,mks) in enumerate(PC):
        k=ss(sp,.25,.85); e=ss(f,166+6*j,186+6*j); dg=ss(f,188+6*j,214+4*j); w=q*A_([.55+.45*k+.10*ss(f,150,190),1,.55+.45*k+.10*ss(f,150,190)])+A_([0,-.15,0]); tgt=mp+A_([-.35+.62*math.cos(j*1.7),-.62,-.15+.62*math.sin(j*1.7)]); c.at(C0+w+(tgt-C0-w)*e,(0,u*6+f*.008,0),sc=max(1e-3,k*(1-.40*e)*(1-dg))); hide(c.e,k<=.01 or dg>=.99); km=ss(f,136+6*u,152+6*u)
        for o in mks: o.scale=(.045*km+1e-3,)*3; o.hide_render=km<=0 or dg>=.99
