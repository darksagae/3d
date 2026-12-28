# from film 53. MODE lev 0-239: levetiracetam sits on SV2A on the vesicles (0-56), then a signal comes and only two of six vesicles release. Also: MODE syn 0-200: signal, calcium, vesicles, glutamate, sodium, astrocyte clears | ssri 0-160: serotonin taken back by pumps, then the pumps are blocked and serotonin stays
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','syn'); q=R3(6); LV=MD=='lev'; SY=MD=='syn' or LV
B=Shell([(.44,6.6),(.46,5.2),(.62,4.2),(1.7,3.2),(2.15,2.2),(2.0,1.25),(1.35,.92),(0,.90)]); S=Shell([(0,-.22),(1.35,-.24),(1.85,-.5),(1.75,-1.15),(.95,-2.0),(.55,-2.6),(.62,-3.6),(1.3,-4.6),(3.6,-5.4)],col=(.72,.58,.72),inn=(.84,.74,.80),seed=4)
gl=molecule('glu',(.98,.55,.10),.040,r=.75,b=.30) if SY else molecule('serotonin',(.30,.78,.62),.036,r=.75,b=.30)
D=[Ves((x,-.02+.12*(i%2),1.26),gl,11,seed=i) for i,x in enumerate((-1.02,-.36,.32,.98,-.70,.66))]; [setattr(v,'t0',56+7*((i*2)%6)) for i,v in enumerate(D)]
[setattr(v,'t0',9e3) for i,v in enumerate(D) if LV and i not in (1,2)]
for i,v in enumerate(D[4:]): v.p=v.p+A_([0,.45,.02])
PT=[]
for _ in range(4000):
    p=A_([q.uniform(-1.75,1.75),q.uniform(-.02,1.3),q.uniform(1.75,3.5)]); r_=float(np.interp(p[2],B.z[::-1],B.r[::-1]))-.40
    if np.hypot(p[0],p[1])<r_ and all(np.linalg.norm(p-a)>.50 for a in PT) and len(PT)<26: PT.append(p)
V2=[Ves(p,gl,7,seed=20+i) for i,p in enumerate(PT)]; mi=F_('mit',(.60,.22,.18),bump=.4); [inst(ball(mi,4,(.50,.26,.24),b=.05,fr=6,seed=i),p,(0,a,0)) for i,(p,a) in enumerate((((.15,.9,3.0),.4),((-.35,.35,-1.0),.2)))]
c1,c2=F_('cc1',(.24,.50,.62),coat=.35),F_('cc2',(.32,.60,.70),coat=.35); CC=[Gate((x,-.06,.90),c1,c2,h=.40,w=.12) for x in (-1.36,-.02,1.34)] if SY else []
r1,r2=F_('gr1',(.70,.30,.52),coat=.35),F_('gr2',(.82,.42,.60),coat=.35); RC=[Gate((x,y,-.18),r1,r2) for x,y in ((-1.26,-.08),(-.42,-.10),(.42,-.10),(1.26,-.08),(-.84,.8),(.0,.85),(.84,.8))]
ca=ball(glow('cai',(.30,.80,1.),1.0),2,(.06,)*3); na=ball(F_('nai',(.94,.90,.30),coat=.4),2,(.062,)*3); r=R3(9)
# astrocyte arms
am=F_('ast',(.36,.60,.44),bump=.3,nscale=4,coat=.25); AS=[]; tp=F_('tpm',(.86,.72,.24),coat=.4)
if SY:
    for sg in (-1,1):
        P=[(sg*4.6,.5,-1.7 if sg<0 else 2.4),(sg*3.4,.35,-.8 if sg<0 else 1.7),(sg*2.6,.2,.05 if sg<0 else .75),(sg*2.32,.1,.38)]; t=np.linspace(0,1,4); Q=_PI(t,A_(P))(np.linspace(0,1,40)); inst(tubedr(Q,np.linspace(.75,.34,40),am,18)); inst(ball(am,4,(.36,.42,.42),b=.06),Q[-1])
        for zz in (.18,.58): AS.append((inst(beads([[0,0,.09],[0,0,-.09],[.09*sg,0,0]],[.12,.12,.12],tp,l=2),(sg*1.98,-.18,zz)),sg))
    AST=[A_([sg*1.90,-.24,zz]) for sg in (-1,1) for zz in (.18,.58)]
    CA=[(inst(ca),i%3,r.uniform(),r.normal(0,1,3)) for i in range(54)]; NA=[(inst(na),i%4,r.uniform(),r.normal(0,1,3),r.uniform(-1,1)) for i in range(64)]
else:
    pm1,pm2=F_('sr1',(.24,.46,.66),coat=.35),F_('sr2',(.34,.56,.74),coat=.35); TP=[Gate((x,-.10,.92),pm1,pm2,h=.42,w=.13) for x in (-1.45,.0,1.45)]; ser=molecule('sertraline',(.93,.93,.90),.062,r=.70,b=.28); SE=[inst(ser) for _ in range(9)]
if LV:
    CA=CA[:30]; NA=[(a,b%2+1,c,d,e) if i<10 else (a,b,99.,d,e) for i,(a,b,c,d,e) in enumerate(NA)]
    svm=beads([[0,0,0],[.055,-.02,.05],[-.05,-.02,.045],[0,-.03,.10]],[.062,.05,.05,.045],F_('sv2',(.88,.74,.22),coat=.4),l=2); lvm=molecule('levetiracetam',(.95,.95,.92),.048,r=.75,b=.30); SV=[(inst(svm),v) for v in D+V2]; LQ=[(inst(lvm),v,q.uniform(0,6,3)) for v in D+V2[:10]]
view=std((.3,-12.6,1.3),(0,0,.55),fs=2.4); lp=cyc.area('sp',(0,-2,6),(0,0,3),.8,0,(1,.85,.5))
rx=[(-1.26,-.12),(-.42,-.14),(.42,-.14),(1.26,-.12)]
def ins(p,sh,mg=.26): i=int(np.argmin(np.abs(sh.z-p[2]))); lim=max(sh.r[i]-mg,.05); return A_([np.clip(p[0],-lim,lim),p[1],p[2]])
def frame(F0):
    f=max(F0-46,0) if LV else F0; c=ss(f,24,60) if SY else ss(f,0,30); view((.3,-12.6+3.6*c,1.3-.3*c),(0,0,.55-.35*c)) if not LV else view((.3,-12.6+3.6*ss(F0,0,40),1.3-.3*ss(F0,0,40)),(0,0,.55-.2*ss(F0,0,40)))
    if SY: zb=7.2-6.6*np.clip((f-2)/38.,0,1); k=(1-ss(f,40,54)); B.band(zb,.55,k); z2=.2-1.*ss(f,104,120)*1-4.4*np.clip((f-118)/50.,0,1); S.band(z2,.55,ss(f,100,112)*(1-ss(f,160,176)))
    o_c=ss(f,34,42)*(1-ss(f,66,76)); [c.open(o_c) for c in CC]
    ld=[ss(f,84+5*(i%4),90+5*(i%4))*(1-ss(f,150+3*i,160+3*i)) for i in range(7)] if SY else [ss(f,40+8*i,48+8*i)*(1-ss(f,72+4*i,80+4*i))+ss(f,96+3*i,104+3*i) for i in range(7)]; ld=ld if SY else [.3*k for k in ld]; [c.open(k) for c,k in zip(RC,[k*(i in (1,2)) for i,k in enumerate(ld)] if LV else ld)]
    for v in V2:
        w=.03*A_([math.sin(f*.07+v.u[0]*9),0,math.cos(f*.06+v.u[1]*9)]); put(v.o,v.p+w); [put(o,v.p+w+d) for o,d in zip(v.l,v.d)]
    n=0
    for i,v in enumerate(D):
        t0=v.t0 if SY else 8+9*i; u=ss(f,t0-16,t0); m_=ss(f,t0,t0+14); c=v.p+A_([0,0,-.16*u]); ree=ss(f,t0+16,t0+44) if 0 else 0
        put(v.o,c+A_([0,0,-.17*m_]),s=(v.R*(1+.55*m_),v.R*(1+.3*m_),v.R*max(1-m_,.02)),hide=m_>.985)
        for j,(o,d) in enumerate(zip(v.l,v.d)):
            n+=1; h=(n*.618)%1; t1=t0+3+9*v.u[j]; a=ss(f,t1,t1+16); jj=(n%4); x_,y_=rx[jj]
            if SY:
                bind=n%3==0; p0=c+d; p1=A_([x_+(.1*(h-.5)*2),y_-.10,.20+.05*(h-.5)]) if bind else A_([-1.6+3.2*h,-.22+.25*((n*.37)%1),.28+.34*((n*.71)%1)]); sd0=p1[0]<0; p1=p1+.05*A_([math.sin(f*.11+n),0,math.cos(f*.13+n)])
                g_=128+44*((n*.29)%1); b_=ss(f,g_,g_+18); p2=AST[(0 if sd0 else 2)+(n%2)]; e_=ss(f,g_+18,g_+27); p=p0*(1-a)+p1*a; p=p*(1-b_)+p2*b_+A_([p2[0]/abs(p2[0])*.42*e_,.12*e_,0]); put(o,p,s=1-.98*e_ if e_>0 else 1,hide=e_>.97)
            else:
                p0=c+d; p1=A_([-1.6+3.2*h,-.25+.25*((n*.37)%1),.20+.36*((n*.71)%1)])+.06*A_([math.sin(f*.11+n),0,math.cos(f*.13+n)]); xt=(-1.45,.0,1.45)[int(np.argmin(np.abs(A_([-1.45,0,1.45])-(-1.6+3.2*h))))]; g_=t1+22+26*((n*.29)%1); go=g_<72; b_=ss(f,g_-6,g_+13)*go; e_=ss(f,g_+11,g_+30)*go; p=p0*(1-a)+p1*a; p=p*(1-b_)+A_([xt,-.22,.66])*b_; p=p*(1-e_)+A_([xt+.5*(h-.5),-.10,1.62+.25*h])*e_; put(o,p)
    if SY:
        for i,(o,c_,u,v) in enumerate(CA): t=36+30*u; w=ss(f,t-14,t); m_=np.clip((f-t)/8.,0,1); e_=ss(f,t+8,t+30); x=(-1.36,-.02,1.34)[c_]; p0=A_([x+.45*np.clip(v[0],-1.5,1.5),-.35-.2*abs(v[1]),.42+.10*np.clip(v[2],-1.5,1.5)]); p=p0*(1-w)+A_([x,-.14,.62])*w; p=p*(1-m_)+A_([x,-.14,1.25])*m_; p=p*(1-e_)+ins(A_([x+.35*v[0],-.10,1.42+.35*abs(v[2])]),B)*e_; put(o,p)
        for i,(o,c_,u,v,h) in enumerate(NA): t=94+52*u; w=ss(f,t-16,t); m_=np.clip((f-t)/9.,0,1); e_=ss(f,t+9,t+34); x=rx[c_][0]; p0=A_([-2.9+5.8*((i*.618)%1),-.55+1.9*((i*.37)%1),.36+.55*((i*.71)%1)-.25]); p0=p0 if abs(p0[0])<1.9 else p0+A_([0,-.35,-.9*((i*.83)%1)]); p0=p0+.05*A_([math.sin(f*.05+i),0,math.cos(f*.06+i)]); p=p0*(1-w)+A_([x,-.18,.14])*w; p=p*(1-m_)+A_([x,-.18,-.62])*m_; p=p*(1-e_)+ins(A_([(x+.3*v[0])*.85,-.10,-.95-.6*abs(v[2])]),S)*e_; put(o,p)
        lp.data.energy=0
    else:
        for i,c in enumerate(TP): bl=ss(f,80+4*i,92+4*i); c.open((.5+.5*math.sin(f*.35+i))*(1-bl)*ss(f,20,30))
        for i,o in enumerate(SE): a=ss(f,48+3*(i%3),84+4*(i%3)); sg=-1 if i%2 else 1; h=A_([sg*(3.4+.3*i),-.7,.3+.3*(i%4)]); t=A_([(-1.45,0,1.45)[i],-.34,.60]) if i<3 else A_([sg*(2.05+.10*i),-.5,-.5+.45*((i*3)%5)]); put(o,h*(1-a)+t*a+A_([0,-.4*math.sin(np.pi*a),0])+(.05*A_([math.sin(f*.06+i),0,math.cos(f*.05+i)]) if i>2 else 0),A_([.3,f*.02*(1-a)+i,.2*i]))
    if LV:
        for o,v in SV+[(None,None)]*0:
            c=A_(v.o.location); m_=ss(f,v.t0,v.t0+14) if hasattr(v,'t0') else 0; put(o,c+A_([.02,-v.R*(1-.4*m_),.05]),s=max(1-m_,.02),hide=m_>.985)
        for i,(o,v,h) in enumerate(LQ):
            a=ss(F0,4+2*i,30+2*i); b=ss(F0,22+2*i,50+2*i); sg=1 if v.p[0]>0 else -1; h0=A_([sg*(4.6-1.4*a),-.9,v.p[2]+.5*math.sin(h[0])]); m_=ss(f,v.t0,v.t0+10) if hasattr(v,'t0') else 0; t=A_(v.o.location)+A_([.02,-v.R-.13,.09]); dr=A_([.12*sg,-.35,-.12])*ss(f,v.t0,v.t0+30) if hasattr(v,'t0') else 0; put(o,h0*(1-b)+t*b+dr,h*(1-b)+A_([.4,.3,0])*b+A_([.02,.02,.01])*F0*(1-b))
