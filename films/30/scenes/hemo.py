# the wrong blood group: IgM and complement cover the red cells, make holes; they swell and burst, and haemoglobin runs out. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(5); RB=1.28; X0=_Xr/np.abs(_Xr[:,:2]).max(); ax=int(np.argmin(np.ptp(X0,axis=0))); X0=X0[:,[i for i in range(3) if i!=ax]+[ax]]   # flat axis last
cells=[((-1.55,0,3.05),(1.15,.25,0),0),((1.55,.3,2.35),(1.45,-.5,.4),26),((-1.35,.2,.05),(1.75,.35,.2),14),((1.35,-.1,-.65),(1.2,.15,.6),40),((-1.2,.1,-2.9),(1.4,-.3,.1),54),((1.9,.5,-3.35),(1.7,.4,0),64)]
rbm=RBCM(); gm=see('ghost',(.80,.34,.30),.30,rough=.35,coat=.4); im=igM(s=.62); c3=beads([[0,0,.02],[.07,0,.11],[-.05,.04,.13],[.0,-.05,.20]],[.085,.08,.08,.08],F_('c3b',(.30,.66,.92),bump=.2,coat=.4),l=2); mc=F_('mac',(.86,.30,.46),bump=.2,coat=.4); hb=beads([[.05,0,.05],[-.05,0,.05],[.05,0,-.05],[-.05,0,-.05]],.058,F_('hb',(.72,.05,.05),coat=.4),l=2)
hole=ball(F_('hole',(.05,.01,.015),rough=.9,coat=0,mottled=0),3,(1,1,.25)); rg=tubed(np.column_stack([np.cos(np.linspace(0,2*np.pi,22)),np.sin(np.linspace(0,2*np.pi,22)),0*np.linspace(0,1,22)]),.30,mc,7)
C=[]; surf_=lambda X,f_:X
def shape(X,k):   # k 0 disc .. 1 sphere
    n=X/np.linalg.norm(X,axis=1)[:,None]; return X*(1-k)+n*.86*k
tree=X0
for j,(p,rt,t0) in enumerate(cells):
    e=empty(p); e.rotation_euler=rt; o=obj(X0*RB,_Fr,rbm); o.parent=e; g=obj(X0*RB,_Fr,gm); g.parent=e; M=rot(e.rotation_euler); face=(X0@M.T)[:,1]; q=np.where(face<-.05)[0]; q=r.permutation(q); sel=[]
    for i in q:
        if all(np.linalg.norm(X0[i]-X0[s])>.30 for s in sel): sel.append(i)
        if len(sel)>=30: break
    A=[(inst(im,par=e),i,t0+4+40*r.uniform(),r.normal(0,1,3)) for i in sel[:13]]; B=[(inst(c3,par=e),i,t0+38+34*r.uniform(),r.normal(0,1,3)) for i in sel[13:26]]; H=[(inst(hole,par=e),inst(rg,par=e),i,t0+74+5*w) for w,i in enumerate(sel[26:30])]
    L_=[(inst(hb),w%max(1,len(H)),r.uniform(),r.normal(0,1,3)) for w in range(46)]; C.append((e,A_(p),o,g,A,B,H,L_,t0))
bg=Drift(9,(-9,9),(4.5,8),(-6,6),1.1,.045,3); FR=[(inst(im),A_([r.uniform(-3.6,3.6),r.uniform(1.4,2.6),r.uniform(-5.4,5.4)]),r.uniform(0,6,3)) for _ in range(20)]
view=std((.4,-13.0,1.0),(0,0,.0))
def frame(f):
    a=2*np.pi*f/120; bg.go(f)
    for o,p,rt in FR: put(o,p+.2*A_([math.sin(f*.03+rt[0]),0,math.cos(f*.03+rt[1])]),rt+f*.01)
    for j,(e,p,o,g,A,B,H,L_,t0) in enumerate(C):
        k=ss(f,t0+78,t0+108); b=ss(f,t0+104,t0+134); e.location=tuple(p+.06*A_([math.sin(a+j),0,math.cos(a+1.7*j)])); X=shape(X0,k*.9)*RB*(1+.04*k-.10*b)*(1+.10*b*np.sin(X0[:,:1]*7+j)*np.sin(X0[:,1:2]*6)); nrm=X/np.linalg.norm(X,axis=1)[:,None]
        setv(o,X*.985*max(1-1.0*b,.001)**.35); setv(g,X); o.hide_render=b>.985; g.hide_render=b<.02; M=A_(e.rotation_euler.to_matrix())
        N=lambda i:(lambda v:v/np.linalg.norm(v))(np.cross(X[_nb[i][0]]-X[i],X[_nb[i][1]]-X[i])*_sg[i])
        def at(o_,i,off,sc_,hid=False): n=N(i); put(o_,X[i]+n*off,s=sc_,hide=hid); o_.rotation_euler=Vector(n).to_track_quat('Z','Y').to_euler()
        for o_,i,t,v in A: w=ss(f,t,t+26); at(o_,i,.07+2.2*(1-w),min(1,8*w)*1.0+1e-4,w<=0)
        for o_,i,t,v in B: w=ss(f,t,t+22); at(o_,i,.02+1.8*(1-w),min(1,8*w)*.95+1e-4,w<=0)
        for h_,r_,i,t in H: w=ss(f,t,t+12); at(r_,i,.045+.5*(1-w),.13*min(1,3*w)+1e-4,w<=0); at(h_,i,.02,.12*ss(f,t+8,t+16)*(1+.6*k)+1e-4,f<t+8)
        for o_,w,u,v in L_: h=H[w]; g_=(f-h[3]-14-46*u)/60.; q=min(max(g_,0),1.6); n=M@N(h[2]); s_=A_(e.location)+M@X[h[2]]; put(o_,s_+n*1.7*q**.8+v*.35*q+A_([0,-.1*q,0]),v*2+f*.03,s=min(1,8*q)*(1-ss(q,1.2,1.6))+1e-4,hide=g_<=0 or g_>1.6)
# two neighbours of every vertex, and a sign so that the normal points outward
_nb={}; 
for T in _Fr:
    for i_ in range(len(T)): _nb.setdefault(int(T[i_]),(int(T[(i_+1)%len(T)]),int(T[i_-1])))
_sg={}
for i_,(p_,q_) in _nb.items(): v_=np.cross(X0[p_]-X0[i_],X0[q_]-X0[i_]); ref=X0[i_]*A_([.3,.3,3.]); _sg[i_]=1. if v_@ref>=0 else -1.
for i_ in range(len(X0)):
    if i_ not in _nb: _nb[i_]=_nb[0]; _sg[i_]=_sg[0]
