# one small airway, cut across; the open end faces us. Breathing repeats every 60 frames. MODE: calm loop 0..119 | attack 0..120, loop 121..240 | saba 0..110, loop 120..179 | ics 0..130, loop 130..189
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','attack'); r=R3(4)
KM=dict(calm=[(0,0),(1,0)],attack=[(0,0),(8,0),(58,1),(400,1)],saba=[(0,1),(14,1),(66,0),(400,0)],ics=[(0,0),(400,0)])[MD]; KE=dict(calm=[(0,0),(1,0)],attack=[(0,0),(38,0),(100,1),(400,1)],saba=[(0,1),(400,1)],ics=[(0,1),(12,1),(112,.04),(400,.04)])[MD]; KU=dict(calm=[(0,0),(1,0)],attack=[(0,0),(62,0),(118,1),(400,1)],saba=[(0,1),(14,1),(66,.45),(400,.45)],ics=[(0,.45),(6,.45),(98,0),(400,0)])[MD]
E0=empty((-.25,0,.75)); E0.rotation_euler=(-.16,0,math.radians(-33)); NT=240; T_=np.linspace(0,2*np.pi,NT); LEN=7.5
ZN=[(0,.055),(.055,.17),(.17,.74),(.74,.90),(.90,1.)]; U_=np.r_[np.linspace(0,.17,16)[:-1],np.linspace(.17,.74,42)[:-1],np.linspace(.74,.90,20)[:-1],np.linspace(.90,1,8)]; NU=len(U_)
def radii(m,e):   # base radii: lumen edge, end of lining, end of soft layer, end of muscle, outside
    RM=2.02-.56*m; W=.44+.46*e; return RM-W,RM-W+.19,RM,RM+.25+.13*m,RM+.25+.13*m+.13
def fold(th,m,e): return (.030+.075*m+.02*e)*np.cos(9*th+.6*np.sin(2*th))+(.012+.03*m)*np.cos(5*th+1.)
def rad(th,u,m,e): R=radii(m,e); fo=fold(th,m,e); return np.interp(u,[0,.17,.74,.90,1.],R)+fo*np.interp(u,[0,.17,.74],[1,.9,0])
Tg,Ug=np.meshgrid(T_,U_,indexing='ij'); t,u=Tg.ravel(),Ug.ravel(); cs=np.column_stack([np.cos(t)*2,np.sin(t)*2,u*3]); n1,n2=nz(cs,3,3,30),nz(cs,9,4,40)
c=np.tile(A_([.93,.72,.64]),(len(t),1))*(1+.05*n1+.05*n2)[:,None]
ep=u<.17; cel=np.abs(((t/(2*np.pi)*72)%1)-.5); c[ep]=A_([.90,.50,.46]); c=paint(c,ep*(cel>.42),(.70,.30,.30)); k_=np.floor(t/(2*np.pi)*72); gob=np.abs(np.sin(k_*2.7))>.86; c=paint(c,ep*gob*(cel<.36)*(u<.12),(.90,.88,.62)); c=paint(c,ep*(((cel-.0)/.26)**2+((u-.125)/.026)**2<1),(.42,.16,.36))
mu_=(u>.74)*(u<.90); c=paint(c,mu_,(.66,.13,.12)); c=paint(c,mu_*(np.sin(u*230+np.sin(t*14)*1.2)>.55)*.6,(.86,.36,.30)); c=paint(c,u>=.90,(.90,.66,.52)); hgt=.03*n2*(u>.17)*(u<.74)+.05*mu_-.035*(cel>.42)*ep
FC=cmesh('face',np.zeros((NT*NU,3)),grid(NT,NU),np.clip(c,0,1),vmat('face',rough=.42,bump=.28,ns=7,coat=.35)); FC.parent=E0
ny=34; Y=np.linspace(0,1,ny)**1.2*LEN; Yg,Tq=np.meshgrid(Y,T_,indexing='ij'); lin=F_('lin',(.88,.46,.42),bump=.35,nscale=5,coat=.7); LU=obj(np.zeros((ny*NT,3)),grid(ny,NT),lin); LU.parent=E0; out=F_('out',(.86,.62,.48),bump=.35,nscale=3,mottled=.15); OU=obj(np.zeros((ny*NT,3)),grid(ny,NT)[:,::-1],out); OU.parent=E0
wob=lambda y,th:1+.035*np.sin(y*1.3+1)*sm(y/1.)+.02*np.sin(y*2.1+th*2)*sm(y/1.)
ms=F_('mus',(.70,.13,.11),bump=.45,nscale=9,mottled=.25,coat=.3); NB=9; BD=[obj(np.zeros((100*13,3)),grid(100,13),ms) for _ in range(NB)]; b13=np.linspace(0,2*np.pi,13); th=np.linspace(0,2*np.pi,100)
for o in BD: o.parent=E0
# small vessels in the soft layer (cut open, with red cells), and immune cells that leave them
VS=[(a,.42+.1*math.sin(i*3)) for i,a in enumerate(np.linspace(.3,2*np.pi+.3,8)[:-1])]; vw=F_('vw',(.80,.28,.24),bump=.2); vd=F_('vd',(.26,.02,.02),rough=.6); q=np.linspace(0,2*np.pi,30); VO=[]
for a,u0 in VS: e=empty(); e.parent=E0; inst(tubed(np.column_stack([np.cos(q)*.125,0*q-.05,np.sin(q)*.125]),.030,vw,8),par=e); inst(ball(vd,3,(.115,.03,.115)),(0,-.02,0),par=e); [inst(rbcd(.055),(.05*math.cos(b),-.07,.05*math.sin(b)),(b*2,b,0),par=e) for b in (0,2.1,4.2)]; VO.append((e,a,u0))
eoM=F_('eo',(.95,.52,.42),bump=.3,nscale=8); eoN=F_('eon',(.40,.14,.42)); me=data(np.vstack([ico(3)[0]*.115]),ico(3)[1],eoM); mn=beads([[-.035,-.085,.02],[.045,-.085,-.02]],[.045,.045],eoN,l=2); EO=[]
for i in range(20): e=empty(); e.parent=E0; inst(me,par=e); inst(mn,par=e); a,u0=VS[i%7]; EO.append((e,a,u0,a+r.uniform(-.42,.42),r.uniform(.24,.70),r.uniform(0,.5)))
# mucus: a sticky layer that leaves only a slit
mu=see('muc',(.88,.88,.62),.72,rough=.12,coat=1.); nm=20; MI=obj(np.zeros((nm*NT,3)),grid(nm,NT),mu); MF=obj(np.zeros((NT*14,3)),grid(NT,14),mu); MI.parent=MF.parent=E0; v14=np.linspace(0,1,14)
def slit(th,U): return (1-U)+U*(.20+.17*np.abs(np.cos(th-.5))**1.5+.05*np.sin(3*th+1))
# air, drugs
o2=O2(.052); n2=ball(F_('n2',(.80,.86,.92),rough=.3,mottled=.05,coat=.3),2,(.045,)*3); AIR=[(inst([o2,n2][i%2]),r.uniform(0,2*np.pi),r.uniform(0,1)**.5,r.uniform(-4.2,LEN-1.5),r.uniform(0,6,3)) for i in range(120)]
for a in AIR: a[0].parent=E0
dc=dict(saba=(.92,.10,.42),ics=(.10,.72,.74)).get(MD); DR=[]
if dc: dm=glow('drg',dc,.35); dme=blob(dm,5,.075,3,l=2); DR=[(inst(dme),r.uniform(0,2*np.pi),r.uniform(0,.8)**.5,r.uniform(.2,4.),r.uniform(0,26 if MD=='saba' else 46),r.uniform(0,6,3)) for i in range(46)]; [setattr(d[0],'parent',E0) for d in DR]
bk=obj(A_([[-12,7.5,-14],[12,7.5,-14],[12,7.5,14],[-12,7.5,14]],float),A_([[0,1,2,3]]),F_('bk',(.30,.10,.10),bump=.6,nscale=1.2,mottled=.4,coat=0,rough=.9)); view=std((.3,-13.2,1.8),(0,0,.35),fs=30)
def frame(f):
    br=math.sin(2*np.pi*f/60.); m,e,U=lerp(f,KM),lerp(f,KE),lerp(f,KU); op=1+.030*br*(1-.6*m); P=rad(t,u,m,e)*op; h=hgt+.10*np.interp(u,[0,.17,.45,.74],[0,.3,1,.3])*e; setv(FC,np.column_stack([np.cos(t)*P,-h,np.sin(t)*P]))
    R0=(rad(T_,0*T_,m,e)*op); RL=R0[None]*wob(Yg,Tq); setv(LU,np.stack([np.cos(Tq)*RL,Yg-.0,np.sin(Tq)*RL],-1).reshape(-1,3)); Ro=radii(m,e)[4]*op*wob(Yg,Tq*0)*np.where(Yg<0.01,1,1-.0*m); setv(OU,np.stack([np.cos(Tq)*Ro,Yg,np.sin(Tq)*Ro],-1).reshape(-1,3))
    for i,o in enumerate(BD):
        y0=.52+i*.78; yy=y0+.26*np.sin(th+i*1.1); R=radii(m,e)[4]*op*wob(yy,0)-.04; w,hh=.25-.02*m,.10+.06*m; C=np.stack([np.cos(th)*R,yy,np.sin(th)*R],-1); N=np.stack([np.cos(th),0*th,np.sin(th)],-1); setv(o,(C[:,None]+N[:,None]*(np.sin(b13)[None,:,None]*hh)+A_([0,1,0])[None,None]*(np.cos(b13)[None,:,None]*w)).reshape(-1,3))
    for o,a,u0 in VO: R=float(rad(A_([a]),A_([u0]),m,e)[0])*op; o.location=(math.cos(a)*R,-.03-.10*e,math.sin(a)*R); o.scale=(1+.25*e,)*3
    for i,(o,a,u0,a1,u1,d) in enumerate(EO):
        k=float(sm((e*1.5-d)/1.)); R=float(rad(A_([a+(a1-a)*k]),A_([u0+(u1-u0)*k]),m,e)[0])*op; aa=a+(a1-a)*k; o.location=(math.cos(aa)*R,-.02-.13*e-.05*k,math.sin(aa)*R); o.scale=(max(.40+.75*k,.01),)*3; hide(o,k<.03)
    sl=slit(T_,U); Ym=np.linspace(0,LEN*.8,nm); Yk,Tk=np.meshgrid(Ym,T_,indexing='ij'); Rm=R0[None]*wob(Yk,Tk)*slit(Tk+.5*np.sin(Yk*.9),U)-.004; setv(MI,np.stack([np.cos(Tk)*Rm,Yk+.02,np.sin(Tk)*Rm],-1).reshape(-1,3)); Rf=R0[:,None]*(sl[:,None]+(1.0-sl[:,None])*v14[None])-.003; bul=.10*np.sin(np.pi*v14)[None]*U*(1+.4*np.sin(T_*5)[:,None]); setv(MF,np.stack([np.cos(T_)[:,None]*Rf,.0-bul,np.sin(T_)[:,None]*Rf],-1).reshape(-1,3)); MI.hide_render=MF.hide_render=U<.004
    free=float(R0.min()); amp=2.3*(1-.78*max(U,.75*m)); sq=float(lerp(max(U,.0),[(0,1),(1,.30)]))
    for o,a,q_,y,rt in AIR:
        yy=y+amp*(-math.cos(2*np.pi*f/60.)); lim=free*.88*sq if yy>-.4 else free*.88*(sq+(1.5-sq)*sm((-.4-yy)/2.2)); x=lim*q_; put(o,(math.cos(a)*x,yy,math.sin(a)*x),rt+.5*np.sin(2*np.pi*f/60.+rt),hide=yy<-4.6)
    for o,a,q_,y,t0,rt in DR:   # the drug arrives with the breath and settles on the wall
        k=float(np.clip((f-t0)/34.,0,1)); s=sm(k); yy=-7*(1-s)+y*s; R1=float(np.interp(yy,[0,LEN],[1,1]))*(np.interp(a%(2*np.pi),T_,R0)*np.interp(a%(2*np.pi),T_,slit(T_,U))-.05); R2=free*.5*q_*sq; g=sm((k-.65)/.35) if yy>0 else 0; x=R2*(1-g)+R1*g; fade=1-sm((f-t0-52)/30.); put(o,(math.cos(a)*x,yy,math.sin(a)*x),rt+k*4,s=max(fade,1e-3),hide=fade<=.01 or f<t0)
