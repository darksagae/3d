# three helpers give three orders. top: TH1 wakes a macrophage, which kills the germs inside it. middle: TH2 brings eosinophils onto a worm. bottom: TH17 calls neutrophils. last, a regulatory T cell calms all. 0..240
exec(open(HERE+'/lib.py').read()); r=R3(5); XH=-1.95; ZS=(3.05,.35,-2.35)
tm3=[(.82,.56,.40),(.46,.68,.48),(.72,.50,.72)]; H=[lymphocyte(.78,12+i,col=c) for i,c in enumerate(tm3)]; TR_=lymphocyte(.86,31,col=(.40,.62,.92))
rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2)
for c,R in [(h,.78) for h in H]+[(TR_,.86)]: [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*R,(0,np.pi/2-a,0),.95,par=c.e) for a in np.arange(12)*2*np.pi/12+.1]
MA=macrophage(1.42,3,gran=((F_('mg',(.52,.30,.50)),20,.035,.07),),nuc=((-.42,-.30,.34,.27,.3),)); M0=A_([1.25,.0,ZS[0]]); ves=ball(see('ves2',(.99,.90,.96),.20,rough=.2,coat=.6),4); GI=[(germ(vi=False,L=.21,R=.085,fl=3,seed=i),inst(ves),A_(p),th) for i,(p,th) in enumerate((((.32,-.50,.42),.5),((.55,-.50,-.22),-.6),((-.22,-.50,.52),1.4),((.10,-.50,-.10),.1)))]
acid=ball(glow('acd',(1.,.62,.20),.6),2); AC=[(inst(acid),i%4,r.uniform(),r.uniform(0,6),r.uniform(.6,1)) for i in range(48)]
# worm: thick ringed tube
u=np.linspace(0,1,260); W0=np.column_stack([-.55+4.6*u,.35+0*u,ZS[1]-.15+.46*np.sin(u*7.5)]); wr=.36*np.clip(np.minimum(u*6,1.0),.0,1)**.5*(1+.045*np.sin(u*150))+.01; wm=F_('wrm',(.88,.70,.58),bump=.3,nscale=6,coat=.5); WO=inst(tubedr(W0,wr,wm,26))
def eos(R,s): return Cell(R,s,mem=F_('eom',(.82,.54,.52),bump=.35),cyt=F_('eoc',(.95,.76,.72),rough=.55,coat=.1),nuc=((-.26,.14,.30,.26,.4),(.28,.14,.30,.26,-.4)),gran=((F_('eog',(.90,.26,.14),coat=.4),46,.05,.08),),nuccol=(.34,.12,.30))
EO=[(eos(.60,50+i),A_(p),t) for i,(p,t) in enumerate((((.55,-.25,ZS[1]+.88),62),((2.35,-.25,ZS[1]+.52),76),((1.35,-.3,ZS[1]-.95),90)))]
eg=ball(F_('eog',(.90,.26,.14),coat=.4),2); EG=[(inst(eg),i%3,r.uniform(),r.normal(0,1,3)) for i in range(54)]
NE=[(neutrophil(.66,60+i),A_(p),t) for i,(p,t) in enumerate((((.35,-.1,ZS[2]+.1),96),((1.75,.0,ZS[2]-.25),110),((2.75,.25,ZS[2]+.55),124)))]
GN=[(germ(ECOL(),L=.20,R=.08,fl=4,seed=70+i),A_(p),i) for i,p in enumerate(((.95,-.9,ZS[2]+.55),(1.35,-.9,ZS[2]-.75),(2.55,-.9,ZS[2]-.45)))]
cols=[(1.,.52,.16),(.40,.95,.50),(.95,.40,.90)]; cy=[ball(glow('ck%d'%i,c,.7),2) for i,c in enumerate(cols)]; CK=[(inst(cy[i%3]),i%3,r.uniform(),r.normal(0,1,3)) for i in range(120)]; cr=ball(glow('ckr',(.30,.60,1.),.8),2); CR=[(inst(cr),r.uniform(),r.uniform(0,2*np.pi),r.uniform(.6,1.),r.normal(0,1)) for i in range(80)]
collagen(56,(-8,8),(2.2,4.8),(-6.6,6.6),4); view=std((.5,-13.0,1.1),(0,0,.0)); TS=(8,58,92); TG=[M0,A_([1.3,0,ZS[1]]),A_([1.5,0,ZS[2]])]
def frame(f):
    a=2*np.pi*f/120; calm=ss(f,205,236)
    for i,h in enumerate(H): on=ss(f,TS[i],TS[i]+18)*(1-calm); h.at((XH+.05*math.sin(a+i),0,ZS[i]+.05*math.cos(a+i)),(0,.14*math.sin(a+i),0),sc=1+.05*on*math.sin(f*.35)**2)
    k=ss(f,40,80); MA.at(M0+A_([0,0,.05*math.sin(a)]),(0,.05*math.sin(a),0),sc=1+.06*k)
    for i,(g,v,p,th) in enumerate(GI): d=ss(f,66+9*i,112+9*i); q=M0+p*1.05+.03*A_([math.sin(f*.06+i),0,math.cos(f*.05+i)]); put(g,q,(0,th+.1*math.sin(f*.05+i),0),s=max(1-d,.01),hide=d>.98); put(v,q,s=A_([.36,.16,.30])*(1-.45*d))
    for o,i,u_,an,rr in AC: t0=50+9*i; g=(f-t0)/26.-u_; q=min(max(g,0),1); d=ss(f,112+9*i,140+9*i); p=GI[i][2]*1.05; rad=(.70*(1-q)+.24*rr*q); put(o,M0+p+A_([rad*math.cos(an+f*.03),-.10,rad*.8*math.sin(an+f*.03)]),s=.036*min(1,5*q)*(1-d)+1e-4,hide=g<=0 or d>.98)
    t=np.linspace(0,1,260); wig=(1-.75*ss(f,120,185)); amp=.16*wig
    WO.location=(.08*math.sin(a)*wig,0,.05*math.cos(a)*wig); WO.rotation_euler=(0,.045*math.sin(a*1.0)*wig,0)
    for i,(c,p,t0) in enumerate(EO): q=ss(f,t0,t0+46); s_=A_([4.6,.6,1.6-.9*i]); c.at((p+s_)*(1-q)+p*q+A_([0,0,.04*math.sin(a+i)]),(0,(1-q)*2.+.1*math.sin(a+i),0))
    for o,i,u_,v in EG: t0=EO[i][2]+48; g=(f-t0)/40.-u_; q=g%1; p=EO[i][1]; w=A_([p[0]+v[0]*.22,-.10,ZS[1]-.05+.40*math.sin((p[0]+.55)/4.6*7.5)+v[2]*.12]); put(o,p+A_([v[0]*.15,-.35,0])*(1-q)+(w-p)*q,s=.050*min(1,6*q,6*(1-q))*(1-calm)+1e-4,hide=g<0 or calm>.98)
    for i,(c,p,t0) in enumerate(NE): q=ss(f,t0,t0+48); c.at((p+A_([4.4,.3,-.8+.6*i]))*(1-q)+p*q+A_([0,0,.05*math.sin(a+i)]),(0,1.6*(1-q)+.12*math.sin(a+i),0)); c.deform(lambda V:V*A_([1+.12*math.sin(f*.12+i)*(1-q),1,1-.08*math.sin(f*.12+i)*(1-q)]))
    for g,p,i in GN: d=ss(f,150+10*i,186+10*i); q=NE[i][1]+A_([.12,-.45,-.1]); put(g,p*(1-d)+q*d+.04*A_([math.sin(f*.07+i),0,math.cos(f*.06+i)]),(0,.8*i+.2*math.sin(f*.05+i),0),s=max(1-.5*d-.45*ss(f,196,232),.01))
    for o,i,u_,v in CK:
        g=(f-TS[i])/46.-u_; q=g%1; s0=A_([XH+.8,-.35,ZS[i]]); e_=TG[i]+A_([-.9 if i==0 else -.2,-.4,0]); on=1-ss(f,196,222); put(o,s0+(e_-s0)*q+A_([0,v[1]*.1,v[2]*(.10+.30*math.sin(np.pi*q))]),s=.050*min(1,6*q,5*(1-q))*on+1e-4,hide=g<0 or on<.02)
    q=ss(f,160,196); TR_.at(A_([-5.2,-.9,-1.0])*(1-q)+A_([-.55,-.9,-1.0])*q+A_([0,0,.04*math.sin(a)]),(0,-1.2*(1-q),0))
    for o,u_,an,rr,v in CR: g=(f-190)/42.-u_*.9; k=g%1; put(o,A_([-.55,-1.0+.2*v,-1.0])+A_([math.cos(an),0,1.25*math.sin(an)])*(.85+2.3*rr*k),s=.050*min(1,6*k,4*(1-k))+1e-4,hide=g<0)
