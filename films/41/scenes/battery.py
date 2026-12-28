# a button battery stuck in a child's oesophagus, windpipe on the left, great artery on the right. Where it touches, the wall burns deeper and deeper. 0-145. Then it is lifted out and the burn is seen. 150-200
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-13.4,1.6),(0,0,-.40),fs=2.8); E=Eso((-9.5,7.2)); backwall(); z=E.z; Z=E.Z; U=E.U; ZB=.35; RB=1.18
met=F_('met',(.78,.79,.80),rough=.22,bump=.03,coat=1.,mottled=.05); met2=F_('met2',(.62,.63,.66),rough=.28,bump=.03,coat=1.,mottled=.05); pl=F_('gsk',(.12,.13,.16),rough=.5)
def lathe(P,m,n=96): P=A_(P,); a=np.arange(n+1)/n*2*np.pi; V=np.stack([np.outer(P[:,0],np.cos(a)),np.repeat(P[:,1][:,None],n+1,1),np.outer(P[:,0],np.sin(a))],-1).reshape(-1,3); return data(V,grid(len(P),n+1),m)
e=empty(); inst(lathe([[0,-.17],[.80,-.17],[.86,-.15],[.88,-.10],[.88,-.03]],met2),par=e); inst(lathe([[.87,-.05],[.96,-.055],[1.0,-.05]],pl),par=e); inst(lathe([[.98,-.06],[1.10,-.055],[RB-.02,-.03],[RB,.02],[RB,.17],[RB-.04,.21],[0,.21]],met),par=e)
# windpipe with cartilage rings, artery with its pulse
def pipe(x,R,m): u=np.linspace(-1.75,1.75,120); zz=np.linspace(-9.5,7.6,300); A,B=np.meshgrid(u,zz,indexing='ij'); return A,B,obj(np.stack([x+R*np.sin(A),.35-R*np.cos(A),B],-1).reshape(-1,3),grid(120,300)[:,::-1],m)
A,B,TR=pipe(-3.15,.92,F_('trm',(.80,.50,.46),bump=.3,coat=.4)); setv(TR,np.stack([-3.15+(.92+.10*np.clip(np.sin(B*5.2),-.2,1))*np.sin(A),.35-(.92+.10*np.clip(np.sin(B*5.2),-.2,1))*np.cos(A),B],-1).reshape(-1,3)); vc=TR.data; tm=vmat('trv',rough=.4,bump=.2,ns=6,coat=.4); vc.materials.clear(); vc.materials.append(tm); vc.color_attributes.new('c','FLOAT_COLOR','POINT'); setc(TR,paint(np.broadcast_to(A_([.72,.36,.34]),(A.size,3))*1.,sm((np.sin(B*5.2)+.1)/.5).ravel(),(.88,.84,.80)))
A2,B2,AO=pipe(3.05,.86,F_('aor',(.72,.13,.11),bump=.25,coat=.5))
lq=ball(see('alk',(.72,.90,1.),.55,rough=.05,coat=1.),2); q=R3(3); BU=[(inst(lq),q.uniform(0,6.28),q.uniform(),q.uniform(.03,.08),q.uniform(0,6)) for _ in range(120)]
def frame(f):
    a=ss(f,0,24); zb=ZB+(1-a)*7.4; b=ss(f,26,145); up=ss(f,154,190); lf=7.6*up; put(e,(0,-.42,zb+lf),(.35*math.sin(np.pi*up),(1-a)*1.5,.10*math.sin(3*a)))
    R=1.12+.06*np.exp(-((z-zb-lf)/1.2)**4)*a+0*z+.20*np.exp(-((z-zb-lf)/1.15)**4); d=np.sqrt((U*1.12)**2*.62+((Z-ZB)*.80)**2); wob=.16*E.N1+.07*E.N2; ed=(.55+1.35*b); burn=sm((ed-d-wob)/.55)*(b>0); deep=sm((ed*.72-d-wob)/.30)*ss(f,60,140); deep=np.where(np.abs(U)>1.0,deep,deep)
    q_=R[None]-E.folds(.05,9)*(1-burn)-burn*.09*E.ET*(1-deep)+deep*(.20+.08*E.N2)*E.ET; c=paint(E.base(),burn.ravel()*.9,(.70,.12,.09)); c=paint(c,(sm((ed*.9-d-wob)/.3)*ss(f,40,110)*.8).ravel(),(.58,.50,.40)); c=paint(c,(deep*.95).ravel(),(.13,.09,.08)); E.go(q_,c,out=R+.47+.10*b*np.exp(-((z-ZB)/1.4)**2))
    p=1+.045*max(0,math.sin(2*np.pi*f/20.))**2; setv(AO,np.stack([3.05+.86*p*np.sin(A2),.35-.86*p*np.cos(A2),B2],-1).reshape(-1,3))
    for o,an,u,s,ph in BU: t=(f/38.+u); k=t%1; put(o,((RB+.02+.10*k)*math.cos(an)*1.0,-.30+.12*math.sin(ph),zb+(RB+.04)*math.sin(an)+.55*k),s=s*min(1,5*k,4*(1-k))*ss(f,24,50)*(1-ss(f,144,156))+1e-3,hide=f<24 or f>156)
