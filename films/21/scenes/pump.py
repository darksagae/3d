# the sodium pump at work: 3 sodium (gold) out, 2 potassium (violet) in, one ATP each turn; then the ATP ends, it stops, sodium leaks in and water follows, the membrane bulges. 0..240. Outside is above.
r=R3(4); view=std((.7,-13.6,2.0),(0,0,.1),fs=2.); M=Mem(x=(-5.2,5.3),y=(-1.3,4.0),h=.19,r=.10,th=.38); PX=[-2.45,0.,2.45]; pc=F_('pmp',(.34,.52,.66),bump=.25,coat=.35); pc2=F_('pmp2',(.26,.42,.58),bump=.25,coat=.35); chm=F_('chn',(.60,.44,.66),bump=.25,coat=.35)
half=lambda sd,m:beads([[sd*.34,.05,.62],[sd*.44,0,.30],[sd*.46,.1,-.05],[sd*.45,0,-.42],[sd*.38,0,-.80],[sd*.52,.1,-1.12],[sd*.30,.35,.2],[sd*.30,.38,-.5],[sd*.62,.2,.1],[sd*.60,.2,-.35]],[.24,.27,.27,.28,.30,.32,.26,.28,.24,.24],m,l=3)
PU=[(x,inst(half(-1,pc)),inst(half(1,pc2))) for x in PX]; na=ball(F_('na',(.96,.66,.14),bump=.05,coat=.6,rough=.25),3); k_=ball(F_('kk',(.52,.26,.78),bump=.05,coat=.6,rough=.25),3); atp=beads([[0,0,0],[.13,0,.02],[.25,0,-.02],[-.15,0,.03],[-.26,0,.10]],[.095,.075,.075,.10,.08],glow('atp',(1.,.55,.16),1.1),l=2); wt=beads([[0,0,0],[.075,0,.055],[-.075,0,.055]],[.075,.045,.045],see('h2o',(.62,.82,.96),.72,rough=.15,coat=.9),l=2)
CN=[(-1.22,[inst(half(-1,chm),s=.72),inst(half(1,chm),s=.72)]),(1.22,[inst(half(-1,chm),s=.72),inst(half(1,chm),s=.72)])]
N_=[(p,j,inst(na),r.normal(0,1,2)) for p in range(3) for j in range(3)]; K_=[(p,j,inst(k_),r.normal(0,1,2)) for p in range(3) for j in range(2)]; A_t=[(p,inst(atp)) for p in range(3)]
BO=[(inst(na),A_([r.uniform(-4,4),r.uniform(-1.4,2.5),r.uniform(1.15,3.9)]),r.uniform(0,6,3)) for _ in range(48)]; BI=[(inst(k_),A_([r.uniform(-4,4),r.uniform(-1.4,2.5),r.uniform(-4.2,-1.6)]),r.uniform(0,6,3)) for _ in range(44)]
LK=[(inst(na),i%2,r.uniform(),r.normal(0,1,2)) for i in range(60)]; WA=[(inst(wt),r.uniform(-3.6,3.6),r.uniform(),r.uniform(0,6,3),r.uniform(-1.3,1.),i%2) for i in range(150)]
PER=44.; cl=lambda f:float(sum(1-ss(q,104,142) for q in range(int(f))))/PER
def zf(b): return lambda x,y:b*np.exp(-(np.asarray(x)/2.6)**2)*(1-.12*np.asarray(y)*0)
def frame(f):
    b=.95*ss(f,168,238); Z=zf(b); M.go(Z); C=cl(f); live=1-ss(f,112,140)
    for i,(x,a,c) in enumerate(PU):
        u=(C+i*.33)%1; op=ss(u,.36,.46)*(1-ss(u,.82,.94)); z=float(Z(x,0)); ti=.23*(1-2*op); put(a,(x,-.95,z-.17),(0,-ti,0)); put(c,(x,-.95,z-.17),(0,ti,0))   # open below, then open above
        for p,j,o,w in N_:
            if p!=i: continue
            s0=A_([x+.5*w[0]-.0,-1.15,-2.5+.35*w[1]]); s1=A_([x+(j-1)*.17,-1.12,-.42+.16*(j%2)]); s2=A_([x+(j-1)*.17,-1.12,.10+.16*(j%2)]); s3=A_([x+.9*w[0],-1.2,2.2+.4*abs(w[1])]); q=s0+(s1-s0)*ss(u,.02,.24)+(s2-s1)*ss(u,.38,.48)+(s3-s2)*ss(u,.48,.70); g=min(1,ss(u,0,.05),1-ss(u,.66,.72)); put(o,q+A_([0,0,z]),s=.135*g+1e-3,hide=g<=0)
        for p,j,o,w in K_:
            if p!=i: continue
            s0=A_([x+.8*w[0],-1.2,2.1+.4*abs(w[1])]); s1=A_([x+(j-.5)*.24,-1.12,.12]); s2=A_([x+(j-.5)*.24,-1.12,-.45]); s3=A_([x+.8*w[0],-1.2,-2.6-.3*abs(w[1])]); v=(u-.56)%1; q=s0+(s1-s0)*ss(v,.02,.24)+(s2-s1)*ss(v,.28,.40)+(s3-s2)*ss(v,.40,.60); g=min(1,ss(v,0,.05),1-ss(v,.56,.62)); put(o,q+A_([0,0,z]),s=.165*g+1e-3,hide=g<=0)
        o=A_t[i][1]; q=A_([x+1.0,-1.35,-2.7])+(A_([x+.42,-1.42,-1.22])-A_([x+1.0,-1.35,-2.7]))*ss(u,.10,.30); g=ss(u,.06,.14)*(1-ss(u,.38,.46))*live; put(o,q+A_([0,0,z]),(0,u*3,0),s=1.15*g+1e-3,hide=g<=.01)
    for x,(a,c) in CN: z=float(Z(x,0)); g=.05+.10*ss(f,132,156); put(a,(x-g,-.95,z-.17)); put(c,(x+g,-.95,z-.17))
    for o,p,ph in BO: put(o,p+.12*np.sin(f*.05+ph)+A_([0,0,float(Z(p[0],0))]),s=.135)
    for o,p,ph in BI: put(o,p+.12*np.sin(f*.05+ph),s=.165)
    for o,c,u,w in LK:
        k=(f-146)/52.-u*1.25; x=CN[c][0]; z=float(Z(x,0))
        if k<=0: put(o,hide=True); continue
        k=min(k,1.); a=A_([x+.8*w[0],-1.15,2.2+.4*w[1]]); m1=A_([x,-1.12,.75]); m2=A_([x,-1.12,-1.0]); e=A_([x+1.0*w[0],-1.0-.2*abs(w[1]),-2.5+.75*w[1]]); q=a+(m1-a)*ss(k,0,.35)+(m2-m1)*ss(k,.35,.60)+(e-m2)*ss(k,.60,1.); put(o,q+A_([0,0,z*(1-ss(k,.5,.9))])+.04*np.sin(f*.09+w[0]*5),s=.135*ss(k,0,.08)+1e-3,hide=False)
    for o,x0,u,rt,y,c in WA:
        k=(f-160)/50.-u*1.05 if u>.36 else -1; x=CN[c][0]; h0=A_([x0,y,1.2+2.6*((u*7.3)%1)]); z=float(Z(x,0)); base=h0+.12*np.sin(f*.06+rt)+A_([0,0,float(Z(x0,0))])
        if k<=0: put(o,base,rt+f*.02,s=1.15); continue
        k=min(k,1.); m1=A_([x,-1.2,.75+z]); m2=A_([x,-1.2,-1.0+z]); e=A_([x0,-.6+.3*y,-1.6-2.5*((u*7.3)%1)]); q=base+(m1-base)*ss(k,0,.38)+(m2-m1)*ss(k,.38,.60)+(e-m2)*ss(k,.60,1.); put(o,q+.05*np.sin(f*.08+rt),rt+f*.02,s=1.15)
