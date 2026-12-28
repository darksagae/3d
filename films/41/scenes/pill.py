# a capsule taken with one sip sticks where the great artery presses on the tube; it dissolves and burns a hole. 0-130. Later, with plenty of water, a capsule slides past and the wall has healed. 140-220
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-13.4,1.6),(0,0,-.40),fs=2.8); E=Eso((-9.5,7.2)); backwall(); z=E.z; Z=E.Z; U=E.U; ZP=-.25; UP=.42; R0=1.32
am=F_('aor',(.72,.13,.11),bump=.25,coat=.5); t=np.linspace(0,1,80); AP=np.c_[np.interp(t,[0,.5,1],[5.2,2.45,2.35])*0+2.55+2.2*(1-sm(t/.5))*0,.4+0*t,np.linspace(-9.5,7.5,80)]; AP[:,0]=2.72-.42*np.exp(-((AP[:,2]-ZP)/1.5)**2)+.0; AO=inst(tubed(AP,.80,am,28))
def half(col1,col2):
    e=empty()
    for sg,c in ((1,col1),(-1,col2)): th=np.linspace(0,1,30); P=np.c_[0*th,0*th,sg*(.0+.62*th)]; inst(tubedr(P,(.27 if sg>0 else .255)*np.sqrt(np.clip(1-np.clip((th-.58)/.42,0,1)**2,0,1))+.004,c,24),par=e)
    return e
c1,c2=F_('cap1',(.20,.50,.62),rough=.18,bump=.02,coat=1.,mottled=.03),F_('cap2',(.95,.80,.30),rough=.18,bump=.02,coat=1.,mottled=.03); K1=half(c1,c2); K2=half(c1,c2)
pw=ball(F_('pwd',(.96,.84,.26),coat=.3),2); PW=[(inst(pw),r.normal(0,1,3),r.uniform(),r.uniform(.03,.07)) for _ in range(150)]; wt=ball(see('wat',(.62,.82,1.),.55,rough=.05,coat=1.),3); WA=[(inst(wt),r.uniform(-1,1),r.uniform(-.7,.4),r.uniform(),r.uniform(.10,.20)) for _ in range(190)]
def frame(f):
    pul=1+.03*max(0,math.sin(2*np.pi*f/20.))**2; d=ss(f,46,118); ul=ss(f,54,124)*(1-ss(f,134,158)); R=R0-.10*np.exp(-((z-ZP)/1.)**4); ind=.34*np.exp(-((U-1.35)/.42)**2-((Z-ZP)/1.15)**2)*(2*pul-1); q=R[None]-E.folds(.06,10)-ind*E.ET
    rr=np.sqrt(((U-UP)*1.25)**2+((Z-ZP)*.78)**2)+.09*E.N1+.04*E.N2; red=sm((.35+.75*ul-rr)/.35)*ul; hole=sm((.16+.36*ul-rr)/.10)*ul; q=q+hole*.17*E.ET-.06*np.exp(-((rr-.60)/.14)**2)*ul; c=paint(E.base(),red.ravel()*.85,(.78,.18,.14)); c=paint(c,hole.ravel()*.9,(.90,.78,.46)); c=paint(c,(np.exp(-((rr-.50)/.07)**2)*ul*.8).ravel(),(.56,.05,.05)); E.go(q,c,out=R+.47)
    a=ss(f,2,38); w=A_([R0*.70*math.sin(UP),R0*.70*math.cos(UP)-.10,ZP]); put(K1,A_([-.1*(1-a),-.2,7.8])*(1-a)+w*a,(0,.9*(1-a)-.25,0),s=1.); s=1-d; K1.scale=(max(s**.5,1e-3),)*3; [hide(o,d>.97) for o in K1.children]
    for o,n,u,sz in PW: k=ss(f,48+58*u,60+58*u); b=ss(f,96+34*u,128+20*u); p=w+n*A_([.20,.08,.30])*(.6+k)+A_([0,-.12,-.35*k]); put(o,p,s=sz*k*(1-b)+1e-3,hide=k<=0 or b>=1)
    t2=(f-166)/40.; put(K2,(-.12,-.45,7.8-16.5*max(0,t2)*(.6+.4*max(0,t2))),(0,.25+.6*max(0,t2),0),hide=f<166 or t2>1.05); [hide(o,f<166 or t2>1.05) for o in K2.children]
    for o,x,y,u,s_ in WA: k=(f-148-46*u)/26.; put(o,(x*.95,y,7.9-17*(.55*k+.45*k*k)),s=s_,hide=k<0 or k>1)
