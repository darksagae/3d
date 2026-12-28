# the aorta, opened at the front. MODE young (elastic, swells with each beat, loop 0-39) ; stiff (0-119 collagen replaces the elastic sheets, the wall stops moving, 120-159 loop) ; tear (dissection 0-200) ; bulge (aneurysm 0-200)
MD=os.environ.get('MODE','young'); r=R3(4); NX,NA=220,50; X=np.linspace(-7,7,NX); AA=np.linspace(-.12,np.pi+.12,NA); Xg,Ag=np.meshgrid(X,AA,indexing='ij'); G=grid(NX,NA); LAY=6      # six elastic sheets
view=std((1.0,-13.6,4.0),(0,0,-.30),lens=40,fs=2.); cyc.area('fr',(0,-9,3),(0,0,0),6,380,(1,.93,.88))
inn=F_('intima',(.80,.40,.32),bump=.14,nscale=3,coat=.4); ela=F_('elas',(.88,.68,.30),bump=.12,nscale=5,coat=.35); med=F_('media',(.62,.17,.15),bump=.3,nscale=6,mottled=.25); adv=F_('adv',(.76,.58,.48),bump=.5,nscale=4); colm=F_('col',(.84,.76,.70),bump=.3,nscale=5)
I=obj(np.zeros((NX*NA,3)),G,inn); O_=obj(np.zeros((NX*NA,3)),G[:,::-1],adv); MW=obj(np.zeros((NX*NA,3)),G,med)
NR=34; Vm=vmat('cut',rough=.5,bump=.14,ns=6,coat=.2,mott=.05); C=[cmesh(f'cut{k}',np.zeros((NX*NR,3)),grid(NX,NR) if k else grid(NX,NR)[:,::-1],np.zeros((NX*NR,3)),Vm) for k in (0,1)]
Rc=.21; me=rbcd(Rc); CE=[]
for _ in range(92 if MD!='bulge' else 118):      # the same group every 2 units, so one beat closes the loop
    q_=(r.uniform(0,2),r.uniform(0,2*np.pi),math.sqrt(r.uniform(0,1)),r.uniform(0,6,3),r.uniform())
    CE+=[(inst(me),q_[0]+2*j-7,*q_[1:]) for j in range(7)]
FA=[(r.uniform(-7,7),r.uniform(0,1),r.uniform(.5,1.5)) for _ in range(120)]; nW=nz(np.column_stack([np.repeat(X,NR),np.tile(np.linspace(0,1,NR)*5,NX)]),1.6,3)
def wallcol(fr,brk,col_,x):          # colours over the wall from the inside (0) to the outside (1)
    c=np.tile(A_([.60,.16,.14]),(len(fr),1))*(1+.10*nW)[:,None]; c=paint(c,col_*(.45+.35*nW),(.84,.74,.68)); wv=.012*np.sin(x*3.+fr*20)*(1-.8*col_)
    for i in range(LAY):
        b=.14+.105*i; gap=(np.sin(x*2.3+i*2.1)+.6*np.sin(x*5.1+i*4.))/1.6; keep=1-sm((brk*1.9-1.0-gap)/.12)*1.; c=paint(c,np.exp(-((fr+wv-b)/.017)**2)*keep,(.93,.74,.30))
    c=paint(c,1-sm((fr-.045)/.03),(.86,.48,.40)); c=paint(c,sm((fr-.78)/.04),(.80,.64,.54)); c=paint(c,(fr>.80)*(np.sin(fr*160+3*np.sin(x*2))>.55)*.5,(.90,.80,.72)); return c
def wave(x,f): p=(f/40.-x/40.)%1; return np.where(p<.22,sm(p/.22),1-sm((p-.22)/.70))      # pressure pulse, runs along the vessel
def frame(f):
    R0,W0=1.75,.62; col_=0.; brk=0.; sw=.20; fl=1.
    if MD=='stiff': k=ss(f,6,112); col_=k; brk=k; sw=.20*(1-.86*k); W0=.62+.16*k; R0=1.75+.10*k
    if MD=='tear': col_=.35; brk=.75; sw=.07; R0,W0=1.55,.80
    if MD=='bulge': col_=.45; brk=.55+.5*ss(f,0,120); sw=.05; R0,W0=1.10,.50
    x=X; R=R0+sw*wave(x,f); W=np.full(NX,W0)*(1-.35*sw*wave(x,f)); split=np.zeros(NX); a0=.45; lift=0*x
    if MD=='bulge': g=ss(f,8,170); b=np.exp(-((x-.2)/1.75)**2)*g; R=R+1.65*b; W=W*(1-.52*b)
    if MD=='tear':
        t=ss(f,16,34); L=6.8*ss(f,30,165); X0=-2.6; along=sm((x-X0+.75)/1.3)*(1-sm((x-(X0-.6+L))/2.0)); split=1.05*along*ss(f,24,120)*(1+.10*(wave(x,f)-.4)); split=np.minimum(split,1.05)
    # upper half is where the false channel opens
    ang=np.repeat(AA[None],NX,0); up=.5+.5*np.cos(ang); up=sm(up*1.35-.12)
    Ri=R[:,None]-.80*split[:,None]*up; P=lambda q:np.stack([Xg,q*np.sin(Ag),q*np.cos(Ag)],-1).reshape(-1,3)
    shift=(lambda q:np.where(q<X0,-.16*np.exp((q-X0)/.5),.62*np.exp(-(q-X0)/1.2))*t) if MD=='tear' else (lambda q:0*q)
    PI_=P(Ri); PI_[:,0]+=shift(Xg.ravel())*(sm((np.cos(Ag)-.1)/.4)).ravel(); setv(I,PI_); setv(O_,P((R+W)[:,None]+.28*split[:,None]*up)); setv(MW,P((R+W*(a0+.03))[:,None]+.28*split[:,None]*up))
    for k in (0,1):      # cut edges: k=1 upper, k=0 lower
        s=split if k else 0*split; fr=np.linspace(0,1,NR); sp=int(a0*NR); gapz=np.where(np.arange(NR)>=sp,1.,0.); ri=R-.80*s; th=W
        z=ri[:,None]+th[:,None]*fr[None]+gapz[None]*((.80+.28)*s)[:,None]; sg=1 if k else -1
        xx=np.repeat(x[:,None],NR,1); xx=xx+(shift(x)[:,None]*(1-gapz)[None] if k else 0); setv(C[k],np.stack([xx,np.full((NX,NR),-.02),sg*z],-1).reshape(-1,3)); c=wallcol(np.tile(fr,NX),np.repeat(np.full(NX,brk),NR),np.full(NX*NR,col_),np.repeat(x,NR)); 
        if k: q=np.repeat(s,NR)*np.exp(-((np.tile(np.arange(NR),NX)-sp+.5)/1.0)**2); c=paint(c,np.clip(q*3,0,1),(.20,.02,.02))
        setc(C[k],c)
    if MD=='tear': FL.show(f,x,R,W,split,a0,t)
    adv_=f/40.*2.0-.22*math.sin(2*np.pi*f/40.+.6)      # blood moves on with a push at each beat
    for i,(o,u,a,q,rt,h) in enumerate(CE):
        px=(u+7+adv_*(7./7.))%14-7; Rl=float(np.interp(px,x,R)); s_=float(np.interp(px,x,split)); sl=1.
        if MD=='bulge': b=max(0,Rl-R0-.2); 
        y=Rl*.90*q*math.sin(a); z=(Rl-.22)*q*math.cos(a); 
        if s_>0 and z>0: z*=max(.25,(Rl-.80*s_-.22)/(Rl-.22))
        put(o,(px,abs(y)*.9+.12,z),rt+px*.6,s=min(1.,3*(px+7),3*(7-px))+1e-3)
class FalseLumen:
    def __init__(s):
        s.B=[(inst(me),r.uniform(0,1),r.uniform(0,1),r.uniform(0,1),r.uniform(0,6,3)) for _ in range(560)]
    def show(s,f,x,R,W,split,a0,t):
        L=6.8*ss(f,30,165); X0=-2.6
        for o,u,v,w,rt in s.B:
            k=(u+f/110.)%1.; px=X0+.15+(L-.1)*k; sp=float(np.interp(px,x,split)); Rl=float(np.interp(px,x,R)); lo=Rl-.80*sp+a0*float(np.interp(px,x,W)); ga=1.08*sp
            ok=ga>.34 and v<min(1,L/6.); z=lo+.17+(ga-.34)*w if ga>.34 else lo; e_=1-sm(k/.10); z=z-(.95*e_); put(o,(px,.06+1.1*v*v*.8,z*(1-.10*v)),rt+px*.8,s=min(1,10*k,10*(1-k))*min(1.,(ga-.34)*6+.02) if ok else 1e-3,hide=not ok)
if MD=='tear':
    FL=FalseLumen(); i0=int(np.searchsorted(X,-2.6)); 
    def drop(o,bad):     # take away the row of faces where the inner layer tears
        F=np.array([p.vertices[:] for p in o.data.polygons]); V=np.empty(len(o.data.vertices)*3); k=bad(F); import bmesh; b=bmesh.new(); b.from_mesh(o.data); b.faces.ensure_lookup_table(); bmesh.ops.delete(b,geom=[b.faces[i] for i in np.where(k)[0]],context='FACES_ONLY'); b.to_mesh(o.data); b.free()
    drop(C[1],lambda F:((F//NR).min(1)==i0-1)&((F//NR).max(1)==i0)&((F%NR).max(1)<=int(.45*NR)))
    drop(I,lambda F:((F//NA).min(1)==i0-1)&((F//NA).max(1)==i0)&((F%NA).max(1)<NA//2-4))
