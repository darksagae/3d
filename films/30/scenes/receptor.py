# above: thyroid cell, the antibody presses the receptor and hormone pours out (Graves). below: nerve and muscle, the antibody covers the receptor and the messenger finds no place (myasthenia). 0..200
exec(open(HERE+'/lib.py').read()); r=R3(4); ZT,ZM,YF=3.0,-3.05,-.85
TM=Mem(x=(-4.6,4.7),y=(-1.2,2.4),h=.165,r=.085,col=(.86,.52,.40)); MM=Mem(x=(-4.6,4.7),y=(-1.2,2.4),h=.165,r=.085,col=(.74,.30,.28))
pro=lambda P,R,m:beads(A_(P),A_(R),m,l=3)
# thyroid receptor: seven rods through the wall and a curved hand outside
tr1=pro([[x,y,z] for x,y in ((-.16,-.05),(0,-.10),(.16,-.05),(-.10,.12),(.10,.12)) for z in (.08,-.12,-.32,-.48)],[.085]*20,F_('ts7',(.30,.44,.74),bump=.2,coat=.35)); hand=pro([[0,0,.18],[-.10,0,.34],[-.26,0,.50],[-.34,0,.72],[-.28,0,.94],[-.12,0,1.06],[.08,0,1.06],[.24,0,.95]],[.13,.14,.15,.155,.155,.15,.145,.13],F_('tsh',(.42,.60,.88),bump=.25,coat=.35)); lamp=ball(glow('lmp',(1.,.55,.16),.8),3)
XT=(-2.55,-.85,.85,2.55); TR=[]; ab=igY(F_('igg',(.92,.74,.20),coat=.3),2.0)
for i,x in enumerate(XT): e=empty(); inst(tr1,par=e); h=inst(hand,par=e); TR.append((e,h,inst(lamp,par=e),inst(ab),x,14+10*[1,0,3,2][i]))
[(inst(tr1,(x,1.3,ZT)),inst(hand,(x,1.3,ZT))) for x in (-3.5,-1.7,0,1.7,3.4)]
ho=beads([[-.07,0,0],[.07,0,0],[0,0,.07]],[.075,.075,.055],glow('t4',(1.,.50,.12),.45),l=2); HO=[(inst(ho),i%4,r.uniform(),r.normal(0,1,3)) for i in range(88)]; FA=[(inst(ab),A_([r.uniform(-3.3,3.3),r.uniform(.2,1.8),r.uniform(4.9,6.)]),r.uniform(0,6,3)) for _ in range(5)]
# nerve ending: rounded bulb with vesicles, cut open
nm=F_('nvm',(.90,.76,.42),bump=.25,coat=.25); nc=F_('nvc',(.98,.90,.66),rough=.6,bump=.2,coat=.05); t=np.linspace(0,np.pi,120); prof=lambda t:np.stack([2.35*np.sign(np.cos(t))*np.abs(np.cos(t))**.55,-1.55*np.abs(np.sin(t))**.55],-1); E=prof(t); E[[0,-1],1]=0; w=np.linspace(0,1,24); FC=np.stack([E[:,0][:,None]*np.ones(24)[None],np.full((120,24),YF),E[:,1][:,None]*(1-w)[None]-.30*E[:,1][:,None]*w[None]],-1)
Z0N=-.18; o=obj(FC.reshape(-1,3)+A_([0,0,Z0N]),grid(120,24),nc); ph=np.linspace(0,np.pi,30); V=np.stack([E[:,0][:,None]*np.ones(30)[None],YF+1.7*np.sin(ph/2)[None]*np.ones((120,1)),E[:,1][:,None]*np.cos(ph/2)[None]],-1); obj(V.reshape(-1,3)+A_([0,0,Z0N]),grid(120,30),nm); obj(V.reshape(-1,3)+A_([0,0,Z0N]),grid(120,30)[:,::-1],nm); tube(np.column_stack([E[:,0],0*t+YF,E[:,1]+Z0N]),.05,nm,8); tube(np.column_stack([E[:,0],0*t+YF,-.30*E[:,1]+Z0N]),.05,nm,8)
V2=np.stack([E[:,0][:,None]*np.ones(30)[None],YF+1.7*np.sin(ph/2)[None]*np.ones((120,1)),-.30*E[:,1][:,None]*np.cos(ph/2)[None]],-1); [obj(V2.reshape(-1,3)+A_([0,0,Z0N]),G__,nm) for G__ in (grid(120,30),grid(120,30)[:,::-1])]
u_=np.linspace(0,1,60); inst(tubedr(np.column_stack([1.5+u_*5,YF+.35+.3*u_,Z0N+.02+1.15*u_**1.3]),.36-.05*u_,nm,18)); my=F_('mye',(.96,.93,.84),coat=.3); [inst(tubedr(np.column_stack([1.5+v_*5,YF+.35+.3*v_,Z0N+.02+1.15*v_**1.3]),.50*np.clip(1-np.abs(2*(v_-v_[0])/(v_[-1]-v_[0])-1)**8,.02,1)**.5,my,18)) for v_ in (np.linspace(.32,.62,30),np.linspace(.65,.99,30))]
ax=np.column_stack([np.linspace(0,-5.5,40),np.full(40,YF+.5),Z0N+.1+.16*np.sin(np.linspace(0,3,40))]); 
vs=ball(see('vsc',(.98,.94,.84),.34,rough=.2,coat=.6),3); ac=ball(glow('ach',(.24,.86,.94),.5),2); VS=[]
for x,z in pack(20,lambda x,z:abs(x)<2.0 and -1.15<z<.0,(-2,2),(-1.2,0),.40,4): p=A_([x,YF-.05,z+Z0N]); inst(vs,p,s=.165); [inst(ac,p+r.normal(0,.055,3)+[0,-.03,0],s=.035) for _ in range(6)]
mt_=F_('mit',(.60,.22,.18),bump=.4)
# muscle receptor: five parts round a pore
ar=pro([[.17*math.cos(q),.17*math.sin(q),z] for q in np.arange(5)*2*np.pi/5+.3 for z in (-.42,-.20,.04,.28,.50)],[.10,.10,.105,.125,.12]*5,F_('acr',(.52,.40,.80),bump=.25,coat=.35)); XM=(-2.7,-1.62,-.54,.54,1.62,2.7); AR=[(inst(ar),x) for x in XM]; [inst(ar,(x,y,ZM)) for x in np.arange(-3.6,3.7,.9) for y in (.7,1.6)]
AB=[(inst(ab),i,36+9*[2,0,4,1,5,3][i]) for i in range(6)]; AC=[(inst(ac),r.uniform(),r.uniform(-1.9,1.9),r.normal(0,1,3)) for _ in range(120)]
fil=F_('act',(.62,.30,.28),coat=.2); [tube(np.column_stack([np.linspace(-6,6,30),np.full(30,y),np.full(30,z)]),.045,fil,7) for z in np.arange(-4.25,-6.3,-.22) for y in (-.8,.2)]
view=std((.4,-13.0,1.1),(0,0,.25))
def frame(f):
    a=2*np.pi*f/100; W=lambda x,y:.05*np.sin(x*1.1+a)+.03*np.sin(y*1.5-a); TM.go(lambda x,y:ZT+W(x,y)); MM.go(lambda x,y:ZM+W(x+1,y)); w1=lambda x:float(W(np.float64(x),np.float64(YF))); w2=lambda x:float(W(np.float64(x+1),np.float64(YF)))
    for i,(e,h,l,b,x,t0) in enumerate(TR):
        k=ss(f,t0,t0+34); pr=ss(f,t0+30,t0+46); z=ZT+w1(x); put(e,(x,YF,z)); put(h,(0,0,-.10*pr),(0,.28*pr,0)); put(l,(0,-.02,-.62),s=(.10+.02*math.sin(f*.3+i))*pr+1e-3,hide=pr<.02)
        put(b,A_([x+.10,YF-.02,z+1.62-.10*pr])+A_([.9*(-1)**i,-.3,2.4])*(1-k),(0,np.pi+.10-.9*(1-k)*(-1)**i,0),hide=f<t0-1 and False)
    for o,i,u,v in HO:
        t0=TR[i][5]+48; g=(f-t0)/66.-u; q=g%1; x=TR[i][4]; put(o,(x+v[0]*(.10+.42*q),YF-.1+.15*v[1],ZT-.75-1.65*q),v*2+f*.03,s=min(1,7*q,5*(1-q))+1e-4,hide=g<0)
    for o,p,rt in FA: put(o,p+.15*A_([math.sin(a+rt[0]),0,math.cos(a+rt[1])]),rt+.2*math.sin(a))
    for o,x in AR: put(o,(x,YF,ZM+w2(x)))
    for o,i,t0 in AB: k=ss(f,t0,t0+36); x=XM[i]; put(o,A_([x,YF-.02,ZM+w2(x)+.98])+A_([3.6*(1 if x>0 else -1),-.3,.25])*(1-k),(0,np.pi+.10*math.sin(a+i)+1.3*(1-k),0),s=.86*min(1,.0001+k*6))
    for o,u,x0,v in AC:   # messenger: finds the pore while it is free, later slides away
        T_=54.; n_=math.floor(f/T_+u); q=(f/T_+u)%1; tb=(n_-u)*T_; j=int(np.argmin(np.abs(A_(XM)-x0))); free=tb+.6*T_<[b[2] for b in AB if b[1]==j][0]+18; x1=XM[j]; z0=Z0N-1.60; zr=ZM+(.62 if free else 1.36); q1=min(q/.62,1); q2=max(0,(q-.62)/.38)
        p=A_([x0+(x1+.08*v[0]-x0)*q1,YF-.12,z0+(zr-z0)*q1]); p=p+(A_([0,.12,-1.0*q2]) if free else A_([(1 if v[0]>0 else -1)*.55*q2,-.35*q2,.42*math.sin(np.pi*q2*.6)])); put(o,p,s=.052*min(1,9*q,5*(1-q))+1e-4)
