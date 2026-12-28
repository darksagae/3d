# one tubule cell in section: urine side above, blood side below. MODE: prox, tal, dct, cd, water
# prox, tal, dct: 0..119 loop, gates work; 120..240 the drug arrives and jams them.  cd, water: 0..60 channels are set into the wall, 124..243 loop, 244..323 they are taken away
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','tal'); r=R3(6); INS=MD in('cd','water'); ZB=-2.75
TINT=dict(prox=(.40,.20,.13),tal=(.38,.10,.11),dct=(.40,.22,.09),cd=(.36,.24,.11),water=(.34,.22,.14))[MD]; LUM=(.20,.115,.035)
X=np.linspace(-8,8,160); Z=np.linspace(-12,10,300); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); n1=nz(q,.8,3,20); z_=q[:,1]+.12*n1; w1,w2=sm((z_-.0)/.7+.5),sm((z_-ZB)/.7+.5); c=A_(LUM)*w1[:,None]+A_(TINT)*(w2*(1-w1))[:,None]+A_([.22,.035,.035])*(1-w2)[:,None]; cmesh('bed',np.column_stack([q[:,0],5.2+0*n1,q[:,1]]),grid(160,300)[:,::-1],np.clip(c*(1+.10*n1)[:,None],0,1),vmat('bed',rough=.9,bump=.35,ns=1.6,coat=0,mott=.25))
MC=dict(prox=(.86,.48,.32),tal=(.80,.34,.32),dct=(.86,.54,.26),cd=(.84,.60,.32),water=(.84,.60,.32))[MD]; M1=Mem(h=.17,r=.088,col=MC); M2=Mem(y=(-1.3,2.6),h=.17,r=.088,col=MC,tails=True)
for o,*_ in M2.o: o.location.z+=ZB
mi=F_('mit',(.62,.24,.18),bump=.4); [inst(ball(mi,4,(.62,.36,.33),b=.06,fr=6,seed=i),p,(0,a,0)) for i,(p,a) in enumerate((((-2.3,2.0,-1.3),1.3),((.35,2.4,-1.6),1.7),((2.5,2.0,-1.35),1.4),((-.9,3.0,-1.1),1.5),((1.5,3.1,-1.2),1.2)))]
if MD=='prox':   # brush border behind the front row
    for x in np.arange(-4.6,4.7,.46):
        for y in (2.1,2.7,3.4): h=1.5+.22*math.sin(x*5+y*3); P=np.column_stack([np.full(16,x+.1*math.sin(y*7)),np.full(16,y),np.linspace(0,h,16)]); inst(tubedr(P,.15*np.sqrt(np.clip(1-np.linspace(0,1,16)**10,.02,1)),F_('mv',MC,bump=.2,nscale=9),10))
# particles
SP=lambda n,c,s,**k:ball(F_(n,c,**{**dict(rough=.28,coat=.4,mottled=.04,bump=.08),**k}),3,(s,)*3 if np.isscalar(s) else s)
NA,KA,CL,WA=SP('na',(.98,.80,.10),.105),SP('ka',(.62,.30,.86),.135),SP('cl',(.30,.76,.40),.145),data(np.vstack([ico(2)[0]*.085,ico(2)[0]*.050+[.075,0,.055],ico(2)[0]*.050+[-.075,0,.055]]),np.vstack([ico(2)[1]+k*len(ico(2)[0]) for k in range(3)]),F_('wat',(.36,.66,.98),rough=.12,coat=.8,mottled=.03))
a=np.arange(6)*np.pi/3; GL=beads(np.vstack([np.column_stack([np.cos(a)*.115,0*a,np.sin(a)*.115]),[[.20,.02,.13]]]),[.075]*6+[.06],F_('glu',(.97,.97,.95),coat=.5,rough=.25,mottled=.03,bump=.05),j=0)
# gate proteins: two halves that rock
def prot(kind,x,y):
    e=empty((x,y,0)); g=[]; add=lambda s_,P,R,m:g.append((inst(beads(P,R,m,j=.07),par=e),s_))
    if kind=='sglt': A,B=F_('p1',(.10,.44,.46),bump=.3,coat=.35),F_('p2',(.22,.62,.60),bump=.3,coat=.35); [add(s_,[[s_*.31,0,.16],[s_*.36,.05,-.12],[s_*.33,0,-.42],[s_*.42,.18,.02],[s_*.30,.24,-.25]],[.21,.22,.20,.19,.2],A if s_<0 else B) for s_ in (-1,1)]
    if kind=='nkcc': A,B=F_('p3',(.20,.22,.60),bump=.3,coat=.35),F_('p4',(.36,.42,.80),bump=.3,coat=.35); [add(s_,[[s_*.38,0,.20],[s_*.46,.05,-.14],[s_*.40,0,-.46],[s_*.66,.12,.12],[s_*.68,.12,-.34],[s_*.50,-.02,.50],[s_*.56,.05,-.78],[s_*.38,.02,-.92]],[.23,.25,.23,.21,.21,.17,.22,.18],A if s_<0 else B) for s_ in (-1,1)]
    if kind=='ncc': A,B=F_('p5',(.34,.44,.10),bump=.3,coat=.35),F_('p6',(.56,.66,.22),bump=.3,coat=.35); [add(s_,[[s_*.31,0,.18],[s_*.35,.05,-.14],[s_*.31,0,-.44],[s_*.46,.10,.34],[s_*.40,.05,-.74]],[.20,.22,.20,.15,.18],A if s_<0 else B) for s_ in (-1,1)]
    if kind=='enac': A,B=F_('p7',(.78,.30,.06),bump=.3,coat=.35),F_('p8',(.94,.52,.14),bump=.3,coat=.35); [add(s_,[[s_*.26,0,-.02],[s_*.25,.03,-.34],[s_*.34,0,.34],[s_*.46,.04,.62],[s_*.34,.02,.86],[s_*.20,.22,.60]],[.17,.17,.19,.20,.17,.17],A if s_<0 else B) for s_ in (-1,1)]
    if kind=='romk': A=F_('p9',(.42,.20,.50),bump=.3,coat=.35); [add(s_,[[s_*.25,0,.06],[s_*.24,.03,-.30],[s_*.32,0,-.60]],[.17,.17,.17],A) for s_ in (-1,1)]
    if kind=='aqp': A,B=F_('pa',(.12,.36,.66),bump=.3,coat=.35),F_('pb',(.30,.56,.82),bump=.3,coat=.35); [add(s_,[[s_*.23,0,.12],[s_*.21,.0,-.18],[s_*.23,0,-.46],[s_*.50,.10,.08],[s_*.50,.10,-.38],[s_*.30,.36,-.1]],[.155,.14,.155,.17,.17,.18],A if s_<0 else B) for s_ in (-1,1)]
    if kind=='pump': A,B=F_('pc',(.52,.14,.16),bump=.3,coat=.3),F_('pd',(.74,.28,.26),bump=.3,coat=.3); e.location.z=ZB; [add(s_,[[s_*.33,0,.16],[s_*.36,.05,-.14],[s_*.32,0,-.44],[s_*.44,.08,.46],[s_*.30,.02,.66]],[.21,.22,.20,.21,.17],A if s_<0 else B) for s_ in (-1,1)]
    if kind=='leave': A=F_('pe',(.44,.46,.50),bump=.3,coat=.3); e.location.z=ZB; [add(s_,[[s_*.28,0,.10],[s_*.29,.03,-.20],[s_*.28,0,-.46]],[.18,.18,.18],A) for s_ in (-1,1)]
    return e,g
KD=dict(prox='sglt',tal='nkcc',dct='ncc',cd='enac',water='aqp')[MD]; GX=((-2.25,-.95),(-.05,-1.0),(2.05,-.9),(-1.15,1.05),(1.1,1.2)) if KD!='nkcc' else ((-1.95,-.95),(.25,-1.0),(2.45,-.9),(-.95,1.25),(1.45,1.4))
if MD=='cd': GX=((-2.35,-.95),(-.95,-1.0),(1.75,-.95),(-1.65,1.05),(.9,1.2))
G=[(*prot(KD,x,y),x,y) for x,y in GX]; RK=prot('romk',.42,-1.0) if MD=='cd' else None
PX=(-1.55,1.35) if MD!='water' else (); PU=[(*prot('pump',x,-.95),x) for x in PX]; LV=[prot('leave' if MD!='water' else 'aqp',x,-1.0) for x in ((-.1,2.7) if MD!='water' else (-2.0,-.2,1.6))]
if MD=='water':
    for e,g in LV: e.location.z=ZB
CARGO=dict(prox=[(NA,-.13),(GL,.10)],tal=[(NA,-.20),(KA,.21),(CL,-.075),(CL,.075)],dct=[(NA,-.12),(CL,.11)],cd=[(NA,0)],water=[(WA,0)])[MD]
isout=lambda me:me in(CL,GL,KA)
NJ=3 if MD!='water' else 8; J=[(inst(me),i,j,k,dx,me,r.normal(0,1,3)) for i in range(5) for j in range(NJ) for k,(me,dx) in enumerate(CARGO)]
KG=.45; T1=120.
if INS: TIN=[-99,18,30,10,24] if MD=='cd' else [12,20,30,16,26]; TOUT=[999,254,268,250,264] if MD=='cd' else [252,260,270,254,264]; TPL=[302]*5 if MD=='cd' else [999]*5
else: TIN=[-99]*5; TOUT=[999]*5; TPL=[152,160,168,164,172]
def pres(i,f): return ss(f,TIN[i],TIN[i]+26)*(1-ss(f,TOUT[i],TOUT[i]+30))
def openat(i,t): return t<TPL[i]-3 and TIN[i]+27<=t<TOUT[i]-2
KX=[(inst(KA),i/6.,r.normal(0,1,3)) for i in range(6)] if MD=='cd' else []
# free particles drifting with the urine (they never cross) ; below: salt in the tissue
mixl=dict(prox=[NA,WA,GL,WA],tal=[WA,WA,NA,CL],dct=[WA,NA,CL,WA],cd=[WA,WA,NA,WA],water=[WA,WA,WA,WA])[MD]; FR_=[(inst(mixl[i%4]),r.uniform(-5.5,5.5),r.uniform(-.6,3.2),r.uniform(1.3,5.6),r.uniform(0,6,3),1+(i%3==0)) for i in range(58 if MD!='water' else 80)]
SAL=[(inst([NA,CL][i%2]),r.uniform(-5.5,5.5),r.uniform(-.8,2.6),r.uniform(-5.6,ZB-.75),r.uniform(0,6,3),1) for i in range(46 if MD=='tal' else 40 if MD=='water' else 14)]
RB=[(inst(rbcd(.62)),x,y,z,r.uniform(0,6,3)) for x,y,z in ((-5.,1.8,-5.1),(-2.6,2.6,-4.8),(-.3,1.7,-5.3),(1.9,2.7,-4.9),(4.2,1.9,-5.2))]
# drugs and hormones
def cen(me): V=A_([v_.co for v_ in me.vertices]); me.vertices.foreach_set('co',(V-(V.max(0)+V.min(0))/2).astype(np.float32).ravel()); return me
dm=F_('drug',(.92,.10,.42),rough=.25,coat=.6,mottled=.05); DR=[inst(cen(blob(dm,6,.23,4+i))) for i in range(5)]; DP=[A_([r.uniform(-1.6,1.2),-.35,0]) for _ in range(5)]
if INS: ve=see('ves',(.96,.86,.62),.26,rough=.2,coat=.6); VE=[inst(ball(ve,4),s=.72) for _ in range(5)]; hm=glow('horm',(1.,.62,.16) if MD=='cd' else (1.,.42,.62),.5); HO=[inst(blob(hm,5,.17,3+i)) for i in range(3)]
if MD=='cd': rc=F_('rcp',(.46,.50,.66),bump=.3,coat=.3); RE=[inst(beads([[-.26,0,0],[-.12,.05,-.26],[.16,.04,-.26],[.28,0,.0],[0,.22,-.05]],[.20,.21,.20,.19,.2],rc),p) for p in ((-2.5,-.85,-1.55),(.45,-.9,-1.75),(2.35,-.8,-1.5))]
if MD=='water': rc=F_('rcp',(.40,.62,.42),bump=.3,coat=.3); RE=[inst(beads([[-.28,0,.0],[-.30,.05,-.34],[.28,0,0],[.30,.05,-.34],[0,.25,-.15]],[.19]*5,rc),(x,-1.0,ZB)) for x in (-1.1,.7,2.6)]
view=std((.7,-12.0,2.1),(0,0,.15),fs=30)
def frame(f):
    cy=2*np.pi*f/120.
    for i,(e,g,x,y) in enumerate(G):
        p=pres(i,f); lk=ss(f,TPL[i]-6,TPL[i]); w=math.sin(2*np.pi*((f+i*24)/40.))*(1-lk)*(p>.98); e.location=(x+(1-p)*.25*math.sin(i*2.),y+(1-p)*.5,-1.55*(1-p)); amp=.13 if MD not in('water','cd') else .03
        for o,s_ in g: o.rotation_euler=(0,s_*amp*w,0)
        if INS: q=1-ss(p,.72,.97); put(VE[i],A_(e.location)+A_([0,0,-.12]),s=max(.80*q,1e-3),hide=q<.02)
    for j,(e,g,x) in enumerate(PU):
        for o,s_ in g: o.rotation_euler=(0,s_*.11*math.sin(2*np.pi*(f/40.+j*.5)),0)
    for o,i,j,k,dx,me,v in J:
        u=f/T1+(j+i*.2+.37*(i%2))/NJ+ .016*k; n=math.floor(u); kk=u-n; tg=(n+KG)*T1-(u*T1-f); x,y=G[i][2:4]; ok=openat(i,tg); wob=.10*np.sin(2*np.pi*kk*3+v)
        if MD=='water': dx=0
        st=A_([x-2.2+.5*v[0],y-.25+.25*v[1],6.0]); mo=A_([x+dx*2.4,y-.32,1.15 if MD!='cd' else 1.35])
        if ok:
            if kk<.36: s=kk/.36; p=st*(1-s)+mo*s+wob*math.sin(np.pi*s)
            elif kk<.54: s=(kk-.36)/.18; p=mo*(1-s)+A_([x+dx*2,y-.30,-.85])*s; p[0]=x+dx*(2.4-1.4*math.sin(np.pi*s)); p[1]-=.02
            else:
                tx=(PX[0] if x<0 else PX[1]) if (me is NA and PX) else ((-.1 if x<1. else 2.7) if MD!='water' else (-2.0,-.2,1.6)[i%3]); a0=A_([x+dx*2,y-.30,-.85]); a1=A_([tx,-1.32,ZB+.75]); a2=A_([tx,-1.32,ZB-.75]); a3=A_([tx+.7*v[0],-1.1+.3*v[1],-6.2]); s=(kk-.54)/.46
                p=a0*(1-s/.45)+a1*s/.45 if s<.45 else (a1*(1-(s-.45)/.2)+a2*(s-.45)/.2 if s<.65 else a2*(1-(s-.65)/.35)+a3*(s-.65)/.35); p=p+wob*(.8*(s<.4)*math.sin(np.pi*s/.4))
        else: s=kk; k0=.30; a=st*(1-min(s,k0)/.36)+mo*min(s,k0)/.36; p=a+wob*.8*math.sin(np.pi*min(1,s/.36)) if s<k0 else a+wob*.8*math.sin(np.pi*k0/.36)+A_([(s-k0)/.7*(5.6-a[0]),0,.55*math.sin((s-k0)*4)])
        put(o,p,(kk*5+v[0],kk*3,v[1]))
    for o,a,v in KX:   # potassium: from the blood through the pump, up the cell, out into the urine; it stays in the blood when no sodium is coming in
        u=f/T1+a; kk=u%1; tg=f+(.24-kk)*T1; ok=44<=tg<258 or (tg<44 and a in(0,.5)); W_=[(0,(-1.2+.3*v[0],-1.1,-6.4)),(.18,(1.35,-1.32,-3.7)),(.24,(1.35,-1.32,ZB)),(.30,(1.35,-1.32,-1.85)),(.46,(.42,-1.36,-.85)),(.54,(.42,-1.32,.45)),(.66,(.9,-1.2,1.5+.3*v[1])),(1.,(5.8,-1.,2.2+.5*v[1]))]
        if not ok: W_=[(0,(-1.2+.3*v[0],-1.1,-6.4)),(.18,(1.35+.2*v[0],-1.32,-3.9)),(.5,(3.2,-1.2,-4.1)),(1.,(6.,-1.,-4.6))]
        t=[w[0] for w in W_]; put(o,[np.interp(kk,t,[w[1][d] for w in W_]) for d in range(3)],s=.95)
    for o,x,y,z,ph,sp in FR_: X_=(x+5.5+11*sp*f/120.*1.)%11-5.5; put(o,(X_,y,z+.14*math.sin(cy+ph[0])),ph+.4*np.sin(cy+ph))
    for m_,(o,x,y,z,ph,sp) in enumerate(SAL): t=x+5.5+11*f/120.; X_=t%11-5.5; gone=MD=='tal' and f>150 and (t%11)<11*(f-150)/120. and ph[0]>1.4; put(o,(X_,y,z+.12*math.sin(cy+ph[1])),ph,hide=gone)
    for o,x,y,z,rt in RB: X_=(x+6+12*f/120.)%12-6; put(o,(X_,y,z+.1*math.sin(cy+rt[0])),RB[0][4]+.3*np.sin(cy+rt))
    for i,o in enumerate(DR):   # the drug comes down the tube and sits in the mouth of the gate
        t1=TPL[i]; x,y=G[i][2:4]; u=ss(f,t1-44,t1); top={'sglt':.42,'nkcc':.40,'ncc':.42,'enac':.95,'aqp':0}[KD]; use=t1<900 and (MD!='cd' or i==0); p=(A_([x-1.5+DP[i][0]*.6,y-.5,6.2])*(1-u)+A_([x,y-.16,top])*u)+A_([.25*math.sin(u*7),0,0])*(1-u); put(o,p,(3*(1-u)+i,2*(1-u),0),s=1.12 if KD=='nkcc' else .95,hide=not use or f<t1-44)
    if MD=='cd':
        for i,(o,e) in enumerate(zip(HO,RE)):   # aldosterone reaches its receptor from the blood; spironolactone takes the place
            b=A_(e.location)+A_([.0,-.12,.10]); u=ss(f,-14+i*5,14+i*6); q=ss(f,236+i*5,250+i*5); put(o,(b+A_([.5,-.1,-4.4]))*(1-u)+b*u+A_([(.9)*q,-.1,-4.6*q*q]),(u*3,u*2,0),s=.95,hide=False)
            o2=DR[2+i]; u=ss(f,222+i*5,252+i*5); put(o2,(b+A_([-.7,-.15,-4.6]))*(1-u)+b*u,(3*u+i,u,0),s=.72,hide=f<222)
    if MD=='water':
        for i,(o,e) in enumerate(zip(HO,RE)): b=A_(e.location)+A_([0,-.1,-.42]); u=ss(f,-14+i*4,12+i*5); q=ss(f,236+i*5,260+i*5); put(o,(b+A_([.6,-.1,-3.2]))*(1-u)+b*u+A_([.8*q,-.1,-3.4*q]),(u*3,u*2,0),s=1.05)
