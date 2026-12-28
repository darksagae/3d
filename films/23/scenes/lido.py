# a pain nerve: the message runs along the membrane as sodium (gold) enters channel after channel; lidocaine (violet) slips inside, plugs the channels from below, and the message stops. 0..220. Outside is above.
r=R3(4); view=std((.7,-13.6,2.0),(0,0,.1),fs=2.); M=Mem(x=(-5.2,5.3),y=(-1.3,4.0),h=.19,r=.10,th=.38); PX=[-3.0,-1.0,1.0,3.0]; c1,c2=F_('ch1',(.34,.56,.60),bump=.25,coat=.35),F_('ch2',(.26,.46,.52),bump=.25,coat=.35)
half=lambda sd,m:beads([[sd*.32,.05,.52],[sd*.38,0,.22],[sd*.38,.1,-.10],[sd*.38,0,-.44],[sd*.36,0,-.74],[sd*.30,.35,.2],[sd*.30,.38,-.45],[sd*.55,.2,.1],[sd*.54,.2,-.35]],[.22,.25,.25,.26,.25,.25,.26,.24,.24],m,l=3)
CH=[(x,inst(half(-1,c1)),inst(half(1,c2)),inst(ball(glow('gl',(1.,.80,.40),1.1),3))) for x in PX]; na=ball(F_('na',(.96,.66,.14),bump=.05,coat=.6,rough=.25),3); ld=beads([[0,0,0],[.12,0,.04],[.22,0,-.05],[-.13,0,-.03],[-.22,0,.07],[.03,0,.13]],[.10,.085,.085,.09,.075,.07],F_('lid_',(.56,.26,.80),bump=.05,coat=.6),l=2)
BO=[(inst(na),A_([r.uniform(-4.2,4.2),r.uniform(-1.4,2.6),r.uniform(1.0,3.9)]),r.uniform(0,6,3)) for _ in range(90)]; PER=46.
FL=[(c,n,j,inst(na),r.normal(0,1,3)) for c in range(4) for n in range(5) for j in range(6)]; LD=[(inst(ld),i%4,r.uniform(),r.uniform(0,6,3),r.uniform(-1,1,3)) for i in range(34)]
CB=[blob(F_('cy%d'%(i%3),((.40,.28,.32),(.32,.28,.38),(.42,.34,.28))[i%3],bump=.2),6,.22,i,l=2) for i in range(9)]; [inst(CB[i%9],(r.uniform(-5,5),r.uniform(1.0,4.2),r.uniform(-5.5,-1.4)),r.uniform(0,6,3)) for i in range(80)]
BK=lambda c:ss(f_[0],112+7*c,130+7*c); f_=[0]
def frame(f):
    f_[0]=f; M.go(lambda x,y:.03*np.sin(np.asarray(x)*1.3+f*.04))
    for c,(x,a,b,g) in enumerate(CH):
        o_=0
        for n in range(5): t=f-6-n*PER-c*8; 
        for n in range(5):
            t=f-6-n*PER-c*8; ok=(1-BK(0)) if n*PER+6>100 else 1.; o_=max(o_,ss(t,0,5)*(1-ss(t,16,24))*(ok if c>0 or BK(0)<1 else (1-BK(0))))
        w=.04+.14*o_; put(a,(x-w,-.95,-.10)); put(b,(x+w,-.95,-.10)); put(g,(x,-1.0,.35),s=(.75*o_+1e-3,.10*o_+1e-3,.42*o_+1e-3),hide=True)
    for c,n,j,o,w in FL:
        t=f-6-n*PER-c*8-j*2.; x=PX[c]; live=1 if n*PER+6<=100 else 0
        if not 0<t<40 or not live: put(o,hide=True); continue
        k=t/40.; s0=A_([x+.8*w[0],-1.25,1.9+.4*w[1]]); m1=A_([x,-1.15,.62]); m2=A_([x,-1.15,-1.0]); e=A_([x+.8*w[0],-1.1,-2.2-.5*abs(w[2])]); p=s0+(m1-s0)*ss(k,0,.3)+(m2-m1)*ss(k,.3,.55)+(e-m2)*ss(k,.55,1.); put(o,p,s=.135*min(1,ss(k,0,.08),1-ss(k,.88,1.))+1e-3,hide=False)
    for i,(o,p,ph) in enumerate(BO): put(o,p+.10*np.sin(f*.05+ph),s=.135)
    for i,(o,c,u,ph,w) in enumerate(LD):
        t0=52+30*u; s0=A_([4.0*w[0],-1.2-.3*abs(w[1]),4.9+w[2]]); k1=ss(f,t0,t0+24); a=A_([3.6*w[0],-1.2,1.0]); b=A_([3.6*w[0],-1.25,-1.5-.9*abs(w[2])]); k2=ss(f,t0+22,t0+46); p=s0+(a-s0)*k1+(b-a)*k2; 
        if i<4: k3=ss(f,100+7*c,126+7*c); q=A_([PX[c],-1.20,-.62]); m=A_([PX[c],-1.3,-1.6]); p=p+(m-p)*ss(k3,0,.5)+(q-m)*ss(k3,.45,1.)
        put(o,p+.05*np.sin(f*.07+ph)*(1 if i>3 else 1-ss(f,112,126)),(0,ph[0]*(0 if i<4 and f>100 else 1),0) if i<4 else ph+f*.012,s=1.15 if i<4 else 1.05,hide=k1<=0)
