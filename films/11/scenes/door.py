# the way out of the cell (0-160). above: inside the cell, below: blood. ferroportin lets iron through, transferrin takes two and leaves. MODE=h: hepcidin comes, plugs the doors, they are pulled in and destroyed, iron stays inside
exec(open(HERE+'/lib.py').read()); HP=os.environ.get('MODE')=='h'; r=R3(4); ZM=.95; MB=Mem(h=.17,r=.088,col=(.84,.52,.42)); ma,mb=F_('fpa',(.90,.52,.14),bump=.3,nscale=7,coat=.4),F_('fpb',(.96,.70,.28),bump=.3,nscale=7,coat=.4)
half=lambda s,m:beads([[s*.34,0,.36],[s*.40,.16,.02],[s*.36,-.12,-.05],[s*.34,0,-.40],[s*.40,.1,-.72],[s*.30,-.05,.62]],[.24,.22,.22,.24,.20,.17],m); HA,HB=half(-1,ma),half(1,mb); DP=[(-2.0,-1.0),(.25,-1.12),(2.35,-.95),(-.9,1.0),(1.5,1.2)]; DO=[]
for x,y in DP: e=empty(); DO.append((e,inst(HA,par=e),inst(HB,par=e),x,y))
hc=beads([[-.16,0,.10],[-.06,0,-.02],[0,0,-.13],[.07,0,-.02],[.16,0,.10],[-.10,.08,.08],[.10,.08,.08],[0,0,.03]],[.10,.10,.11,.10,.10,.08,.08,.09],glow('hep',(.92,.16,.52),.18),l=3); fe=FE(.10); TR=transf(.36); PK=POCK(.36)
HE=[(inst(hc),i,A_([r.uniform(-3,3),-1.2,-3.6-.3*i])) for i in range(5 if HP else 0)]; HF=[(inst(hc,s=.9),r.uniform(-4,4),r.uniform(-.9,1.5),r.uniform(-3.6,-.9),r.uniform(0,6,3)) for _ in range(9 if HP else 0)]
IN=[(inst(fe),r.uniform(-4.2,4.2),r.uniform(-1.3,2.2),r.uniform(2.1,5.2),r.uniform(0,6,3),r.uniform()) for _ in range(90 if HP else 52)]
# carriers: each waits under a door, takes two irons, leaves; period 80 frames, two sets
TC=[(inst(TR),d,k,[inst(fe) for _ in range(2)]) for d in range(5) for k in range(3)]; ves=see('ves',(.90,.60,.50),.30)
VS=[inst(ball(ves,4),s=1e-3) for _ in range(5 if HP else 0)]; BR=[(inst(beads([[0,0,0],[.12,.05,.05]],[.12,.10],ma if i%2 else mb,l=2)),i%5,r.normal(0,1,3)) for i in range(40 if HP else 0)]
view=std((.8,-12.0,2.3),(0,0,.0))
def frame(f):
    pl=[ss(f,14+i*6,48+i*6) if HP else 0 for i in range(5)]; up=[ss(f,66+i*7,120+i*7) if HP else 0 for i in range(5)]
    def zf(X,Y):
        Z=ZM+.04*np.sin(X*.8+f*.04)
        for (e,a,b,x,y),u in zip(DO,up): k=math.sin(np.pi*min(1,u*1.6))*(u<.625); Z=Z+.75*k*np.exp(-((X-x)**2+(Y-y)**2)/.35)
        return Z
    MB.go(zf); PZ=[]
    for i,(e,a,b,x,y) in enumerate(DO):
        z=ZM-.17+.04*math.sin(x*.8+f*.04)+2.5*up[i]; dg=ss(up[i],.72,1.); op=0 if pl[i]>.9 else math.sin(2*np.pi*(f+i*16)/40.)*.5+.5; put(e,(x,y,z),s=max(1e-3,1-dg)); a.rotation_euler=(0,.10*(op*2-1)*(1-pl[i]),0); b.rotation_euler=(0,-.10*(op*2-1)*(1-pl[i]),0); PZ.append(z)
        if HP: sv=ss(up[i],.25,.5)*(1-ss(up[i],.86,1.)); put(VS[i],(x,y,z),s=1.02*sv+1e-3,hide=sv<.02)
    for o,i,s0 in HE:
        e,a,b,x,y=DO[i]; u=ST(cl((f-(8+i*6))/38.)); p=s0*(1-u)+A_([x,y-.12,PZ[i]-.86])*u; put(o,p,(2*(1-u),3*(1-u),0),s=max(1e-3,1-ss(up[i],.72,1.)))
    for o,i,v in BR: u=ss(up[i],.78,1.); x,y=DP[i]; put(o,(x+v[0]*.75*u,y-.2+.2*v[1],ZM-.17+2.5*up[i]+v[2]*.55*u),v*u*2,s=max(1e-3,u*(1-.5*u)),hide=u<.02)
    for o,x,y,z,ph,q in IN: sh=ss(f,60,150)*1. if HP else 0; hidden=HP and q>.45+.55*sh; k=cl((.45+.55*sh-q)*12+1) if HP else 1; put(o,(x+.25*math.sin(f*.05+ph[0]),y,z+.22*math.cos(f*.045+ph[1])),s=max(1e-3,k if q>.45 else 1),hide=hidden and k<=0)
    for o,d,k,fs_ in TC:
        x,y=DP[d]; t=(f+d*17+k*80)%240-80.; stop=pl[d]>.5
        # t -80..0 comes from the left, 0..40 loads, 40..160 leaves to the right
        w=A_([x,y-.10,ZM-1.72]); 
        if t<0: u=ST(cl(1+t/70.)); p=w+A_([-7.5,-.2,-1.2+.25*d])*(1-u); ro=(0,0,.9*(1-u))
        elif t<44: p=w; ro=(0,.08*math.sin(t*.2),0)
        else: u=cl((t-44)/80.); p=w+A_([8.*u*u,-.2*u,-.9*u]); ro=(0,.6*u,.5*u)
        put(o,p,ro,hide=abs(p[0])>6.8); R_=rot(ro)
        for j,q in enumerate(fs_):
            tj=t-(-14+j*22); pk=p+R_@PK[j]
            born=HP and (f-tj)>14+d*6-16   # after the door is plugged no new iron comes through
            if tj<0 or born: put(q,hide=True); continue
            u=cl(tj/26.); a=A_([x,y-.05,ZM+1.15]); m=A_([x,y-.30,ZM-.95]); s1=cl(u/.6); s2=cl((u-.6)/.4); pp=(a*(1-s1)+m*s1)*(1-ST(s2))+pk*ST(s2); put(q,pp,s=min(1,tj/4.+.05),hide=abs(p[0])>6.8)
