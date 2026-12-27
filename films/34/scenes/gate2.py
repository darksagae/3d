# three more stories in the proximal cell of gate.py. MODE: bicarb, secrete, mannitol. 0..119 loop; 120..240 the change
MD2=os.environ.get('MODE','bicarb'); os.environ['MODE']='prox'; exec(open(HERE+'/scenes/gate.py').read()); base=frame; q_=R3(21)
def way(k,W): t=[w[0] for w in W]; return A_([np.interp(k,t,[w[1][d] for w in W]) for d in range(3)])
wob_=lambda v,k:A_([.09*math.sin(2*np.pi*k*3+v[0]),0,.09*math.sin(2*np.pi*k*2+v[1])])
if MD2=='bicarb':
    for e,g,*_ in G: hide(e,1)
    gl=[o for o,x,y,z,ph,sp in FR_ if o.data is GL]; A,B=F_('x1',(.50,.26,.52),bump=.3,coat=.35),F_('x2',(.72,.46,.72),bump=.3,coat=.35); XG=[]
    for x,y in ((-1.9,-1.0),(1.25,1.2),(-3.0,1.1)):
        e=empty((x,y,0)); XG.append([(inst(beads([[s_*.30,0,.18],[s_*.34,.05,-.14],[s_*.30,0,-.44],[s_*.44,.1,.02]],[.2,.21,.19,.18],m,j=.07),par=e),s_) for s_,m in ((-1,A),(1,B))])
    ca=F_('ca',(.22,.50,.34),bump=.35,coat=.3,nscale=5); EZ=[A_([.55,-1.0,.72]),A_([1.15,-1.0,-1.35])]
    for p in EZ: inst(beads([[-.34,.05,0],[-.26,.1,-.30],[.0,.12,-.38],[.28,.1,-.28],[.36,.05,.02],[0,.36,-.05]],[.22,.22,.22,.22,.21,.30],ca),p)
    cb,ox=F_('hc',(.22,.22,.26),coat=.4),F_('ho',(.20,.72,.74),coat=.5,rough=.25); v,f_=ico(2); a=np.arange(3)*2*np.pi/3+.5
    def mol(P,R,ms): e=empty(); [inst(ball(m,2,(r_,)*3),p,par=e) for p,r_,m in zip(P,R,ms)]; return e
    BI=[mol([[0,0,0]]+[[.12*math.cos(t),0,.12*math.sin(t)] for t in a],[.085]+[.088]*3,[cb]+[ox]*3) for _ in range(5)]; CO=[mol([[0,0,0],[-.15,0,0],[.15,0,0]],[.09,.085,.085],[cb,ox,ox]) for _ in range(5)]
    hp=F_('hp',(.98,.98,.98),coat=.6,rough=.2); HP=[inst(ball(hp,2,(.075,)*3)) for _ in range(5)]; NN=[inst(NA) for _ in range(5)]; W2=[inst(WA) for _ in range(5)]; VV=q_.normal(0,1,(5,3)); OUT=A_([2.7,-1.32,ZB])
    DG=[inst(cen(blob(dm,6,.21,9+i))) for i in range(2)]
    def frame(f):
        base(f%120)
        for o,*_ in J: o.hide_render=True
        for o in gl: o.hide_render=True
        for j,g in enumerate(XG):
            for o,s_ in g: o.rotation_euler=(0,s_*.12*math.sin(2*np.pi*(f/24.+j*.3))*(1-ss(f,185,215)*(j==0)),0)
        for i in range(5):
            u=f/120.+i/5.; n=math.floor(u); k=u-n; tc=(n+.30-i/5.)*120; ok=tc<150; v=VV[i]; st=A_([-1.6+.9*v[0],-1.1+.2*v[1],5.8]); E0,E1=EZ[0]+A_([0,-.2,.12]),EZ[1]+A_([0,-.2,.12]); m=ss(k,.29,.335); m2=ss(k,.55,.595); w=wob_(v,k)
            if ok:
                put(BI[i],way(k,[(0,st),(.29,E0),(.34,E0)]) + w*(k<.27) if k<.5 else way(k,[(.55,E1),(.60,E1),(.78,OUT+A_([0,0,.9])),(.86,OUT+A_([0,0,-.7])),(1,(3.4+.4*v[0],-1.2,-6.4))]),(0,k*6+v[0],0),s=max(1-m if k<.5 else m2,1e-3)); hide(BI[i],(k<.5 and m>=1) or (k>=.5 and m2<=0))
                put(CO[i],way(k,[(.29,E0),(.36,E0+A_([.1,-.1,-.25])),(.42,(.95,-1.25,.25)),(.48,(1.05,-1.25,-.55)),(.55,E1),(.6,E1)]),(0,.4+k*3,0),s=max(m*(1-m2),1e-3)); hide(CO[i],m<=0 or m2>=1)
                put(W2[i],way(k,[(.29,E0),(.36,E0+A_([.35,-.1,.3])),(.6,E0+A_([1.8+.3*v[0],-.1,1.1+.4*v[1]])),(1,(6.2,-1,2.+.6*v[1]))])+w*(k>.36),(k*4,0,0),s=max(m,1e-3)*1.1,hide=m<=0)
            else:
                put(BI[i],way(k,[(0,st),(.26,E0+A_([-.2+.2*v[0],-.1,.75+.15*v[1]])),(.40,E0+A_([.4,-.1,.9+.2*v[1]])),(1,(6.2,-1,2.0+.7*v[1]))])+w,(0,k*6+v[0],0),s=1.); hide(BI[i],False); hide(CO[i],True); W2[i].hide_render=True
            # acid: inside enzyme -> exchanger -> urine -> outer enzyme (phase runs on from the token before it)
            pk=(k+0.)%1; X0=A_([-1.9,-1.32,0]); inok=tc<150 if pk<.31 else (n+.58-i/5.)*120<150+.28*120+1 and ok
            hpw=[(.0,(-1.55,-1.32,1.0)),(.22,E0+A_([-.3,-.05,.15])),(.29,E0),(.31,E0)] if pk<.5 else [(.58,E1),(.64,E1+A_([-.35,-.1,.1])),(.86,X0+A_([.12,0,-.95])),(.95,X0+A_([.12,0,.35])),(1,(-1.55,-1.32,1.0))]
            hs=(1-m) if pk<.5 else m2; put(HP[i],way(pk,hpw)+(w*.6 if .02<pk<.24 or .66<pk<.82 else 0),s=max(hs,1e-3),hide=hs<=0 or not inok)
            # sodium comes in when acid goes out
            s0=[(0,X0+A_([-.12,0,-.75])),(.14,(-1.6,-1.32,-1.6)),(.22,(PX[0],-1.32,ZB+.7)),(.30,(PX[0],-1.32,ZB-.7)),(.5,(-1.9+.5*v[0],-1.2,-6.4))] if pk<.6 else [(.6,(-2.8+.6*v[1],-1.1,5.8)),(.86,X0+A_([-.15,0,1.0])),(1,X0+A_([-.12,0,-.75]))]
            go=(n+(1 if pk>=.6 else 0)-i/5.)*120<150+.45*120; put(NN[i],way(pk,s0) if go or pk<.6 else way(pk,[(.6,(-2.8+.6*v[1],-1.1,5.8)),(1,(6,-1,3.))]),hide=(.5<pk<.6) or (pk<.6 and not go))
        for i,o in enumerate(DG): u=ss(f,122-0*i,150+i*14); p0=(A_([-1.8,-1.4,5.9]),A_([4.2,-1.3,-6.0]))[i]; put(o,p0*(1-u)+(EZ[i]+A_([0,-.24,.12]))*u+A_([.25*math.sin(u*6)*(1-u),0,0]),(3*(1-u)+i,2*(1-u),0),s=1.05,hide=f<121)
if MD2=='mannitol':
    mm=F_('man',(.95,.56,.74),coat=.5,rough=.25,bump=.08); MA=beads([[(-1)**i*.05,0,.15*(i-2.5)] for i in range(6)]+[[.16*(-1)**i,.02,.15*(i-2.5)] for i in range(6)],[.095]*6+[.06]*6,mm,j=.03); AQ=[prot('aqp',x,-1.05) for x in (-1.2,.98)]; NW=9; TW=[(inst(WA),j,i,q_.normal(0,1,3)) for j in range(2) for i in range(NW)]
    MM=[]
    for i in range(22):
        e=empty(); inst(MA,par=e); sh=q_.normal(0,1,(8,3)); sh/=np.linalg.norm(sh,axis=1)[:,None]; [inst(WA,p*A_([.40,.36,.62]),q_.uniform(0,6,3),1.25,par=e) for p in sh]; MM.append((e,-5.5+11*((i*.382)%1),q_.uniform(-.8,2.2),1.0+4.3*((i*.7549+.2)%1),q_.uniform(0,6,3)))
    def frame(f):
        base(f%120)
        for o,j,i,v in TW:
            x=(-1.2,.98)[j]; u=f/120.+(i+j*.5)/NW; n=math.floor(u); k=u-n; tg=(n+.45-(i+j*.5)/NW)*120; w=wob_(v,k); st=A_([x-1.5+.5*v[0],-1.2,5.9])
            if tg<172+abs(v[2])*14: p=way(k,[(0,st),(.36,(x,-1.33,.95)),(.52,(x,-1.33,-.75)),(.70,(x+.3+.2*v[0],-1.33,ZB+.6)),(.82,(x+.3+.2*v[0],-1.33,ZB-.6)),(1,(x+.6*v[0],-1.2,-6.3))])+w*(k<.33 or k>.88)
            else: p=way(k,[(0,st),(.34,(x+.8,-1.3,1.7+.4*abs(v[1]))),(1,(6.2,-1.2,2.4+.6*v[1]))])+w
            put(o,p,(k*5,v[0],0),s=1.15)
        for e,x0,y,z,ph in MM:
            t=x0+5.5+11*(f-120)/120.; X_=t%11-5.5; put(e,(X_,y,z+.14*math.sin(2*np.pi*f/120+ph[0])),ph+.5*np.sin(2*np.pi*f/120+ph)); hide(e,t<11 or f<120)
if MD2=='secrete':
    view((.7,-12.0,1.0),(0,0,-1.55)); hide(LV[0][0],1); D=lambda x,z:A_([x,-1.0,z]); oc,od=F_('o1x',(.62,.40,.12),bump=.3,coat=.35),F_('o2x',(.84,.62,.26),bump=.3,coat=.35); OX=.35
    for z,tw in ((ZB,1),(0,-1)): [inst(beads([[s_*.33,0,.20],[s_*.38,.05,-.14],[s_*.34,0,-.46],[s_*.54,.1,.1],[s_*.52,.1,-.36]],[.21,.22,.20,.19,.18],m,j=.07),(OX+(.55 if z==0 else 0),-1.0,z)) for s_,m in ((-1,oc),(1,od))]
    alb=F_('alb',(.90,.42,.10),bump=.35,coat=.3,nscale=5); AM=beads([[-.38,0,.10],[-.12,.05,-.20],[.18,0,-.18],[.42,0,.12],[.0,.22,.05]],[.27,.26,.26,.27,.26],alb); FM=cen(blob(dm,6,.19,5)); NA_=6; r2=R3(5); VS=r2.normal(0,1,(12,3))
    AL=[(inst(AM),i) for i in range(NA_)]; FU=[(inst(FM),i) for i in range(NA_)]; wm=F_('wac',(.36,.42,.16),bump=.3,coat=.3); WS=[(inst(cen(blob(wm,5,.20,30+i))),i,r2.normal(0,1,3)) for i in range(16)]; ap=OX+.55
    def frame(f):
        base(f%120)
        for o,*_ in J: o.hide_render=True
        for (o,i),(d,_) in zip(AL,FU):   # albumin drifts by in the blood and hands its drug to the door
            u=f/120.+i/NA_; n=math.floor(u); k=u-n; tg=(n+.42-i/NA_)*120; v=VS[(n*0+i)]; z=-4.35-.22*(i%3); X_=-5.8+11.6*k; a=A_([X_,-1.1-.12*(i%2),z+.12*math.sin(2*np.pi*k*2+v[0])]); put(o,a,(.3*v[0]+.4*math.sin(2*np.pi*k),.4*math.sin(2*np.pi*k+1),0),s=.95)
            ride=a+A_([.02,-.30,.24]); ok=tg<140 or i==4
            if not ok: put(d,ride,(i,0,0),s=.95); continue
            # the free drug: leaves at k=.42, is out in the urine at k=1.42 -> two copies are avoided by finishing before k=1
            x0=-5.8+11.6*.42; a0=A_([x0,-1.4,z+.24]); s=(k-.42)/.58
            put(d,ride if k<.42 else way(s,[(0,a0),(.20,(OX,-1.34,ZB-.85)),(.36,(OX,-1.34,ZB+.75)),(.52,(ap,-1.34,-.85)),(.66,(ap,-1.34,.75)),(.80,(ap+.8,-1.3,1.7)),(1,(6.0,-1.2,2.6))]),(i+s*5*(k>=.42),s*3*(k>=.42),0),s=.95)
        for o,i,v in WS:   # waste acids crowd at the door and use it one after the other
            a=ss(f,122+i*3,160+i*3); an=math.pi*(.12+.76*((i*.618)%1)); rd=.72+.42*(i%3); h=A_([OX-rd*math.cos(an)*1.25,-1.35+.10*v[1],ZB-.62-rd*.72*math.sin(an)]); st=A_([-6.2-.5*abs(v[0]),-1.2,-4.6+.5*v[1]]); p=st*(1-a)+h*a+.05*A_([math.sin(f/9.+i),0,math.cos(f/11.+i)])
            if i<5: t0=162+i*15; s=(f-t0)/52.; p=p if s<0 else way(min(s,1),[(0,p),(.25,(OX,-1.34,ZB-.75)),(.45,(OX,-1.34,ZB+.75)),(.62,(ap,-1.34,-.85)),(.76,(ap,-1.34,.75)),(1,(ap+2.4,-1.3,2.6))])
            put(o,p,(i+f*.02,i,0),hide=f<122)
