# membrane of a heart muscle cell. MODE act: noradrenaline lands on the beta receptors, a signal spreads, calcium runs in, the threads slide more (0-199); block: a beta blocker takes its place, the cell calms, two receptors come back (0-219)
MD=os.environ.get('MODE','act'); M_=Mem(h=.17,r=.088,col=(.80,.40,.32)); r=R3(5); BL=MD=='block'
ra,rb_=F_('ra',(.30,.52,.42),bump=.3,nscale=7,coat=.35),F_('rb',(.42,.66,.52),bump=.3,nscale=7,coat=.35); pa,pb=F_('ca',(.36,.44,.60),bump=.3,nscale=7,coat=.35),F_('cb',(.50,.58,.72),bump=.3,nscale=7,coat=.35)
REC=[(-2.45,-.95),(-.55,-.92),(-1.55,1.2),(.45,1.3)]; NEW=[(-1.50,-.98),(.38,-1.0)]; CH=[(1.55,-.90),(2.75,-.85),(2.35,1.3)]
def receptor(x,y):       # seven rods through the membrane around one pocket
    e=empty((x,y,-.17))
    for q in range(7): a=q/7*2*np.pi+.2; R=.27; inst(beads([[R*math.cos(a+.10*j),R*math.sin(a+.10*j),.55-.275*j] for j in range(5)],[.115,.125,.125,.125,.115],ra if q%2 else rb_,l=2),par=e)
    return e
RR=[receptor(*p) for p in REC]; RN=[receptor(*p) for p in NEW] if BL else []; C=[]
for x,y in CH:
    e=empty((x,y,-.17)); H=[]
    for q in range(4): a=np.pi/4+q*np.pi/2; h=empty(); h.parent=e; inst(beads([[.33*math.cos(a),.33*math.sin(a),zz] for zz in (.46,.16,-.16,-.48)]+[[.50*math.cos(a+.25),.50*math.sin(a+.25),zz] for zz in (.60,.05,-.55)],[.19,.20,.20,.18,.17,.19,.17],pa if q%2 else pb),par=h); H.append((h,a))
    C.append((e,H,x,y))
nm=glow('nor',(.62,.36,.95),.5); NO=beads([[0,0,0],[.13,.02,.03],[-.12,0,.05],[.22,0,-.05]],[.10,.09,.08,.07],nm,l=2); bm_=glow('bb',(.98,.80,.18),.35); BB=beads([[0,0,0],[.15,0,.03],[-.15,0,.03],[.28,.03,.12],[-.28,0,.12],[.02,.05,.14]],[.115,.11,.11,.095,.095,.09],bm_,l=2); ca=ball(F_('cal',(.16,.55,.98),rough=.2,coat=.7,mottled=.05),3,(.10,)*3); sg=ball(glow('sig',(.72,.95,.30),.7),2,(.062,)*3)
N=[(inst(NO),i,r.normal(0,1,3)) for i in range(4)]; NF=[(inst(NO),r.uniform(),r.uniform(-1.2,2.8),r.uniform(1.5,4.4),r.uniform(0,6,3)) for _ in range(8)]; B=[(inst(BB,s=1.1),i,r.normal(0,1,3)) for i in range(4)] if BL else []; BF=[(inst(BB,s=1.1),r.uniform(),r.uniform(-1.2,2.8),r.uniform(1.4,4.),r.uniform(0,6,3)) for _ in range(6)] if BL else []
SG=[(inst(sg),i%4,j%3,(k+.5)/11,r.normal(0,1,3)) for i in range(4) for j in range(3) for k in range(11)]; I=[(inst(ca),i,(k+.5)/9,r.normal(0,1,3),(k*.382)%1) for i in range(3) for k in range(9)]; FR=[(inst(ca),r.uniform(0,1),r.uniform(-1.3,3.2),r.uniform(.8,4.6),r.uniform(0,6,3)) for _ in range(46)]
act=F_('act',(.86,.52,.26),bump=.25,nscale=9,coat=.25); myo=F_('myo',(.52,.10,.12),bump=.3,nscale=8,coat=.25); at=tubed(np.array([[x_,0,0] for x_ in np.linspace(0,2.6,12)]),.055,act,10); mt=tubed(np.array([[x_,0,0] for x_ in np.linspace(-1.15,1.15,12)]),.10,myo,12); TH=[]
for x0 in (-3.1,0.,3.1):
    for z0,y0 in ((-2.9,.2),(-3.5,.5),(-4.1,.3)): TH.append((inst(mt),x0,z0,y0,0)); [TH.append((inst(at),x0,z0+dz,y0,s)) for s in (-1,1) for dz in (-.20,.20)]
view=std((.9,-12.2,2.9),(.0,0,-.40),lens=39)
lev=(lambda f:ss(f,34,80)) if not BL else (lambda f:1-.80*ss(f,62,120))      # strength of the signal
PH=np.cumsum([(1+.45*float(lev(q)))/40. for q in range(260)])
def frame(f):
    L=float(lev(f)); p_=PH[int(f)]%1; pu=float(sm(p_/.34)*(1-sm((p_-.42)/.42))); d=.62*(.30+.70*L)*pu
    for o,x0,z0,y0,s in TH: put(o,(x0+(0 if s==0 else s*(.12+d)),y0,z0),(0,0,0 if s>=0 else np.pi))
    for e,H,x,y in C:
        o_=.10*(.25+.75*L)*(1+0*pu)
        for h,a in H: h.location=(o_*math.cos(a),o_*math.sin(a),0)
    for o,i,v in N:
        x,y=REC[i]; sit=A_([x,y-.10,.50]); far=A_([x+1.2*v[0],y-.4,3.0+.4*v[1]])
        q=ss(f,8+i*7,34+i*7) if not BL else 1-ss(f,36+i*7,66+i*7); put(o,far*(1-q)+sit*q+A_([0,0,2.2*(1-ss(f,0,12))*(not BL)]),(v[0]*(1-q),v[1]*(1-q)+.12*math.sin(f*.2+i),0),s=(1-ss(f,66+i*7,84+i*7)+1e-3) if BL else 1.,hide=BL and f>84+i*7)
    for o,i,v in B: x,y=REC[i]; q=ss(f,46+i*7,78+i*7); a=ss(f,22,46); far=A_([x+1.0-.5*v[0],y-.5,2.7+.3*v[1]+2.6*(1-a)]); put(o,far*(1-q)+A_([x,y-.10,.52])*q,(v[0]*(1-q),(1-q)*f*.05,0),hide=f<22)
    for S,(fr) in ((NF,1.),(BF,ss(f,20,60))):
        for o,x,y,z,ph in S: q=(x+f/150.)%1; put(o,(-5.2+10.4*q,y,z+.12*math.sin(2*np.pi*f/50+ph[0])),ph+f*.02,s=max(1e-3,min(1,12*q,12*(1-q))*fr))
    for o,x,y,z,ph in FR: q=(x+f/160.)%1; put(o,(-5.2+10.4*q,y,z+.12*math.sin(2*np.pi*f/40+ph[0])),ph,s=max(1e-3,min(1,12*q,12*(1-q))))
    for o,i,j,u,v in SG:       # signal: from under the receptor to the calcium channel
        k=(u+f/52.)%1; t0=f-k*52; on=(u*7.3+i*.31+j*.17)%1<float(lev(max(t0,0))) and (t0>40+i*7 or BL); x,y=REC[i]; X_,Y_=CH[j]; q=sm(k); p=A_([x,y-.1,-.85])*(1-q)+A_([X_,Y_-.1,-.95])*q+A_([.12*v[0],-.10*abs(v[1]),-.75*math.sin(np.pi*k)*(1+.35*v[2])]); put(o,p,s=max(1e-3,min(1,7*k,7*(1-k))),hide=not on)
    for o,i,u,v,w in I:
        e,H,x,y=C[i]; k=(u+f/64.)%1; t0=f-k*64; on=w<.14+.86*float(lev(max(t0+18,0)))
        if k<.45: q=sm(k/.45); p=A_([x+.9*v[0]*(1-q),y-.5*(1-q)*abs(v[1]),2.4-1.75*q])
        elif k<.60: p=A_([x,y-.02,.65-1.55*(k-.45)/.15])
        else: q=(k-.60)/.40; p=A_([x-1.6*q*abs(v[0])+.3*v[1]*q,y-.3*q,-.90-2.3*q])
        put(o,p,v,s=max(1e-3,min(1.,9*k,7*(1-k))),hide=not on)
    for i,e in enumerate(RN): q=ss(f,140+i*18,184+i*18); e.location=(NEW[i][0],NEW[i][1],-.17-2.3*(1-q)); e.scale=(max(1e-3,float(ss(f,132+i*18,150+i*18))),)*3; hide(e,f<132+i*18)
