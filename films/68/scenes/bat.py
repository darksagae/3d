# the forest at dusk. A fruit bat hangs and eats, its saliva runs over the fruit (0-60); the fruit falls (62-92); on the ground: saliva with virus on the bite (96-140); a small antelope comes and takes it (130-199)
exec(open(HERE+'/lib.py').read()); r=R3(6); GZ=-10.6; S=smin
def bodyf(P):
    d=_ell(P,(0,0,1.25),(.80,.66,1.55)); d=S(d,_ell(P,(0,-.10,-.10),(.66,.60,.62)),.25); Q=np.abs(P*[1,0,0])+P*[0,1,1]; d=S(d,_cap(Q,(.32,.0,2.4),(.26,.0,3.50),.20,.10),.18); return d+.018*nz(P,7,3)
def headf(P):
    Q=np.abs(P*[1,0,0])+P*[0,1,1]; d=_ell(P,(0,-.42,-.92),(.50,.56,.50)); d=S(d,_cap(P,(0,-.75,-1.02),(0,-1.32,-1.16),.33,.19),.16); d=S(d,_ell(P,(0,-1.46,-1.08),(.13,.09,.09)),.07); d=S(d,_ell(Q,(.52,-.14,-1.34),(.17,.09,.36)),.08); d=S(d,_ell(Q,(.24,-.92,-.86),(.16,.14,.14)),.06); return np.maximum(d,-_ell(P,(0,-1.36,-1.27),(.30,.40,.035)))
def wingf(P):   # folded wings, like a coat, with the long finger bones showing
    Q=np.abs(P*[1,0,0])+P*[0,1,1]; d=_ell(Q,(.80,-.10,1.05),(.33,.66,1.72)); d=S(d,_cap(Q,(.82,-.42,-.55),(.98,-.30,2.55),.13,.09),.10)
    for y0,y1 in ((-.62,-.35),(-.30,-.10),(.10,.15),(.42,.35)): d=S(d,_cap(Q,(1.04,y0*.8,-.40),(.80,y1,2.75),.055,.04),.07)
    return S(d,_cap(Q,(.80,-.50,-.62),(.74,-.72,-.82),.07,.03),.06)
fu=vmat('fur',rough=.75,bump=.9,ns=26,coat=0,mott=.25); lt=vmat('lth',rough=.40,bump=.35,ns=9,coat=.25,mott=.12); BT=empty(); BH=empty(); BH.parent=BT
v,f=sdfmesh(bodyf,[-1.2,-1,-1],[1.2,1,3.8],.05); o=cmesh('bb',v,f,paint(np.tile(A_([.17,.085,.042]),(len(v),1)),sm((.55-v[:,2])/.8),(.62,.36,.13))*(1+.16*nz(v,14,2))[:,None],fu); o.parent=BT
v,f=sdfmesh(headf,[-.9,-1.8,-1.9],[.9,.4,-.2],.035); n_=normals(v,f); c=np.tile(A_([.24,.12,.055]),(len(v),1))*(1+.14*nz(v,12,4))[:,None]; c=paint(c,sm((-v[:,1]-1.22)/.10),(.06,.035,.03)); c=paint(c,(np.abs(v[:,0])>.40)*(v[:,2]<-1.12)*(v[:,1]>-.6),(.10,.055,.045)); o=cmesh('bh',v,f,c,fu); o.parent=BH
v,f=sdfmesh(wingf,[-1.5,-1.2,-1.1],[1.5,1.,3.2],.05); o=cmesh('bw',v,f,np.tile(A_([.075,.045,.040]),(len(v),1))*(1+.15*nz(v,3,2))[:,None],lt); o.parent=BT
for g in (1,-1): inst(ball(F_('beye',(.20,.07,.02),rough=.06,bump=0,coat=1.),3),(g*.33,-.98,-.88),s=.115,par=BH); [inst(tubedr([(g*.26+dx,.02,3.45),(g*.26+dx,-.20,3.72),(g*.26+dx,-.13,3.98),(g*.26+dx,.10,4.02)],A_([.05,.045,.035,.012]),F_('clw',(.07,.045,.04),coat=.4),8),par=BT) for dx in (-.10,0,.10)]
bk_=F_('bark',(.16,.095,.055),rough=.8,bump=.7,nscale=7,mottled=.35,coat=0); inst(tubedr(sp([(-6,.5,3.0),(-2,.1,3.72),(0,0,3.80),(3,.1,4.1),(7,.8,4.9)],80),np.linspace(.24,.17,80),bk_,14)); inst(tubedr(sp([(1.6,.05,3.95),(2.4,-.2,3.0),(2.5,-.3,1.9)],30),np.linspace(.09,.03,30),bk_,8))
lf=[F_(f'lea{k}',c,rough=.45,bump=.2,nscale=4,mottled=.3,coat=.25) for k,c in enumerate(((.06,.17,.05),(.10,.25,.07),(.04,.11,.035)))]; LB=[ball(m,3,(.62,.05,.24),b=.06,fr=2) for m in lf]
for k in range(120): inst(LB[k%3],(r.uniform(-6,6),r.uniform(3.5,10),r.uniform(-8,8)),r.uniform(0,6,3),r.uniform(.8,1.9))
for k in range(16): inst(LB[k%3],(r.uniform(-3.5,3.5),r.uniform(-.1,.8),4.3+r.uniform(-.2,.9)),r.uniform(0,6,3),r.uniform(.7,1.1))
fm=F_('mang',(.90,.52,.12),rough=.32,bump=.15,mottled=.35,coat=.5)
def fruit(bite=True):   # a ripe fruit with a bite taken out
    def fn(P): d=_ell(P,(0,0,0),(.52,.42,.42)); return np.maximum(d,-S(S(_ell(P,(-.42,-.16,.10),(.26,.24,.22)),_ell(P,(-.30,-.30,-.08),(.20,.20,.18)),.04),_ell(P,(-.30,-.22,.28),(.17,.17,.15)),.04)) if bite else d
    v,f=sdfmesh(fn,[-.65,-.6,-.6],[.65,.6,.6],.022); e=np.linalg.norm(v/A_([.52,.42,.42]),axis=1); c=mix((.86,.34,.07),(.40,.52,.10),np.clip(.4+.5*nz(v,1.6,3),0,1)); c=paint(c,sm((.965-e)/.02),(.98,.70,.22)); return cmesh('fr',v,f,c,vmat('frm',rough=.28,bump=.2,ns=9,coat=.55,mott=.05)),v,e
FR,fv,fe=fruit(); bi=np.where(fe<.95)[0]; fn_=None; sv=ball(see('sal',(.92,.95,.97),.42,rough=.04,coat=1.),2); SA=[(inst(sv,par=FR),k) for k in range(34)]; tm=[thread_me(.26,.011,k+1,col=(.95,.62,.14),sc=(1.,.86,.42),hook=k%2==0) for k in range(3)]; TH=[(inst(tm[k%3],par=FR),r.uniform(0,6,3),r.uniform()) for k in range(26)]
ps=[fv[i]*1.0 for i in r.choice(bi,60)]; 
for (o,k),p in zip(SA,ps): o.location=tuple(p+A_([-.01,-.02,.01])); o.scale=(r.uniform(.025,.055),)*3
DRP=[(inst(sv),k/8.,r.normal(0,1,3)) for k in range(8)]
gx=np.linspace(-9,9,150); gy=np.linspace(-9.7,14,150); gX,gY=np.meshgrid(gx,gy,indexing='ij'); q=np.column_stack([gX.ravel(),gY.ravel()]); gc=mix((.13,.070,.038),(.21,.12,.06),np.clip(.5+.5*nz(q,2.5,3),0,1)); cmesh('gr',np.column_stack([q,GZ+.06*nz(q,1.4,4)+.03*nz(q,5,5)]),grid(150,150)[:,::-1],gc,vmat('grm',rough=.9,bump=.8,ns=10,coat=0,mott=.3)); dl=[ball(F_(f'dl{k}',c,rough=.6,bump=.3,nscale=5,mottled=.3,coat=.05),2,(.50,.22,.02),b=.12,fr=2) for k,c in enumerate(((.30,.15,.05),(.22,.11,.05),(.36,.24,.07),(.12,.17,.05)))]; [inst(dl[k%4],(r.uniform(-5,5),r.uniform(-3,9),GZ+.10+.05*r.uniform()),(r.normal(0,.2),r.normal(0,.2),r.uniform(0,6)),r.uniform(.5,1.1)) for k in range(150)]
def deer(P):
    Q=np.abs(P*[1,0,0]*0+P*[0,1,0])+P*[1,0,1]; d=_ell(P,(1.15,0,1.05),(.74,.50,.56)); d=S(d,_cap(P,(.80,0,.90),(-.12,0,.24),.40,.215),.25); d=S(d,_ell(P,(-.22,0,.20),(.17,.19,.17)),.08); d=S(d,_cap(P,(1.5,0,1.0),(3.6,.2,2.3),.52,.95),.35); d=S(d,_ell(P,(4.6,.2,2.5),(1.6,.95,1.05)),.4); d=S(d,_ell(Q,(1.62,.62,1.62),(.18,.12,.52)),.08); d=S(d,_ell(Q,(.92,.40,1.22),(.17,.10,.13)),.06); return np.maximum(d,-_ell(P,(-.18,0,.09),(.42,.40,.022)))
v,f=sdfmesh(deer,[-.6,-1.3,-.4],[6.4,1.4,3.8],.055); c=np.tile(A_([.40,.185,.075]),(len(v),1))*(1+.12*nz(v,10,4))[:,None]; c=paint(c,sm((.30-v[:,2]-.25*v[:,0])/.10)*(v[:,0]>-.05),(.78,.66,.50)); c=paint(c,sm((-.02-v[:,0]+.25*(v[:,2]-.2))/.08),(.05,.035,.03)); c=paint(c,np.exp(-((v[:,1])/.14)**2)*(v[:,2]>.9)*(v[:,0]<1.3)*(v[:,0]>.1)*.7,(.16,.08,.04)); c=paint(c,np.exp(-(((v[:,0]-.70)/.10)**2+((v[:,2]-.98)/.05)**2))*.8,(.06,.03,.02)); DE=cmesh('de',v,f,c,fu); 
for g in (1,-1): inst(ball(F_('beye'),4),(.90,g*.44,1.20),s=.13,par=DE); inst(tubedr([(1.35,g*.18,1.50),(1.55,g*.20,1.85),(1.80,g*.22,2.15)],A_([.075,.055,.012]),F_('horn',(.05,.04,.035),coat=.3),10),par=DE)
world(col=(.16,.17,.22),k=.9,bg=(.030,.048,.052)); cyc.area('k',(-6,-9,8),(0,0,1),4,1500,(1,.88,.72)); cyc.area('r',(6,5,8),(0,0,1),4,1300,(.55,.70,1)); cyc.area('k2',(-5,-8,GZ+9),(0,0,GZ),4,1300,(1,.90,.76)); cyc.area('r2',(6,6,GZ+8),(0,0,GZ),4,900,(.60,.74,1)); c_=kit.camera(44)
MO=A_([.34,-1.66,-1.42]); LD=A_([-.45,-1.5,GZ+.44])
def frame(f):
    ch=math.sin(f*.55)*(1-ss(f,56,64)); BT.rotation_euler=(.03*math.sin(f*.06),.05*math.sin(f*.05),0); BT.location=(0,0,0); BH.rotation_euler=(.05*ch,0,.10*math.sin(f*.08)*ss(f,60,80)); BH.location=(0,0,.02*ch)
    t=max(0,f-62)/30.; fall=min(1,t)**2; bn=.35*math.sin(math.pi*min(1,max(0,(f-92)/14.)))*(f<106); tk=ss(f,166,199); p=lerp(MO+A_([0,0,.03*ch]),A_([-.45,-1.5,GZ+.44]),fall)+A_([-.25*ss(f,92,112)*0,0,bn]); 
    dx=lerp(5.2,.0,ss(f,118,158)); hd=ss(f,160,176); DE.location=(.10+dx+.10*math.sin(f*.09)*(1-hd)+.12*0,-1.5,GZ+.30+.35*(1-hd)+.04*math.sin(f*.5)*hd+.45*tk); DE.rotation_euler=(0,-.10*(1-hd)+.12*tk,0); 
    if tk>0: p=p+A_([0,0,.45*tk])
    put(FR,p,(.15+fall*6.283*1.0,.2,.10)); 
    for (o,rt,q_),pp in zip(TH,ps[34:]+ps): put(o,pp+A_([-.03,-.05,.02]),rt+f*.02,1.,hide=False)
    for o,q_,v in DRP: b=((f/26.)+q_)%1; put(o,MO+A_([-.10+.10*v[0]*.5,-.05,-.40-3.2*b*b]),s=.045*min(1,b*6),hide=f>58 or b<.02)
    z=ss(f,62,98); z2=ss(f,98,126); cy=lerp(.75,GZ+1.15,z); D=12.6-3.4*z2+2.6*ss(f,130,164); T=A_([.10*(1-z2)+(-.35+.75*ss(f,130,164))*z2,-.6*z,cy-.35*z2*(1-ss(f,130,164))]); kit.look(c_,(T[0]-1.6,T[1]-D,T[2]+1.0+.8*z),tuple(T)); c_.data.dof.use_dof=True; c_.data.dof.focus_distance=D-.6; c_.data.dof.aperture_fstop=3.5
