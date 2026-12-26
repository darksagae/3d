# along the tube to the womb. no MODE 0..240: the embryo divides (2,4,8,16, hollow ball), hairs beat, it reaches the womb (150) and sinks into the lining (178-230), hCG goes out. MODE=blocked 0..200: egg on one side, sperm on the other, a scar between, no hairs
exec(open(HERE+'/lib.py').read()); BL=os.environ.get('MODE')=='blocked'; r=R3(10); RT=empty(); XS=4.6; XE=9.2
pl=lambda x:.16*np.sin(x*3.1)+.10*np.sin(x*7.3+1)
if BL: h=lambda x:np.maximum(1.30*(1-np.exp(-((x-XS)/1.25)**2)*1.02),.0)+.0; top=lambda x:.70+h(x)*(1+.0*x)+pl(x)*np.clip(h(x),0,1)*(1-.6*np.exp(-((x-XS)/2.6)**2)); bot=lambda x:.70-h(x)-pl(x+1.7)*np.clip(h(x),0,1)*(1-.6*np.exp(-((x-XS)/2.6)**2)); X0,X1=-4.8,13.
else: s_=lambda x:sm(np.clip((x-XE)/2.0,0,1)); top=lambda x:.70+1.15*(1-.18*np.clip(x/9,0,1))+pl(x)*(1-s_(x))+4.4*s_(x); bot=lambda x:.70-1.15*(1-.18*np.clip(x/9,0,1))-pl(x+1.7)*(1-s_(x))-.62*s_(x)+.04*np.sin(x*2)*s_(x); X0,X1=-4.8,19.
def col(x,z,d):
    q=np.column_stack([x,z]); n=nz(q,1.4,3); n2=nz(q,7,4); dt=np.where(z>.70,z-top(x),bot(x)-z); c=mix((.76,.36,.33),(.90,.54,.48),np.clip(.5+.5*n,0,1))*(1+.05*n2)[:,None]; w=np.sin(dt*8+1.2*n); c=paint(c,(w>.88)*.5*(dt>.8),(.97,.76,.68)); c=paint(c,dt<.62+.1*n,(.97,.74,.68)); c=paint(c,dt<.30,(.94,.62,.62)); ce=((x*3.4)%1)-.5; c=paint(c,(dt<.30)*(np.abs(ce)>.45),(.72,.32,.38)); c=paint(c,(np.abs(dt-.17)<.075)*(np.abs(ce)<.24),(.34,.12,.32))
    if BL: g=np.exp(-((x-XS)/1.5)**2)*np.clip(1.3-np.abs(z-.7)/2.6,0,1); f_=.5+.5*np.sin(z*9+2.4*np.sin(x*2.1)+2*n); c=c*(1-g)[:,None]+g[:,None]*mix((.88,.82,.76),(.98,.95,.90),f_)
    else:
        U=s_(x); lo=(z<.7)&(U>.6); dz=bot(x)-z; e=mix((.96,.68,.62),(.88,.48,.48),np.clip(.5+.5*n,0,1)); c=np.where((lo&(dz<2.3))[:,None],e,c); xx=x-XE; gx=(xx/1.0)%1-.5; am=.13*np.sin(z*5.2+np.floor(xx/1.)*2.1); d_=np.abs(gx*1.0-am); on=lo&(dz<2.15)&(dz>.0); w_=.10+.03*np.sin(z*11); c=paint(c,on*(d_<w_+.075),(.70,.30,.46)); c=paint(c,on*(d_<w_),(.99,.88,.74)); ax_=np.abs(((xx+.5)%1-.5)-.09*np.sin(z*8.)); c=paint(c,on*(ax_<.042),(.76,.10,.08)); c=paint(c,lo&(dz<.07),(.70,.30,.46))
    return c
hole=lambda x,z:(z<top(x))&(z>bot(x)); se=section((X0,X1),lambda x,y:0*x+8.5,-7.5,col,y=-.35,nx=1500 if not BL else 1200,nz_=760,back=3.,hole=hole); [setattr(o,'parent',RT) for o in se]
xx=np.linspace(X0,X1,700); yy=np.linspace(-.35,2.2,26); Xm,Ym=np.meshgrid(xx,yy,indexing='ij'); Xm,Ym=Xm.ravel(),Ym.ravel(); lm=F_('lum',(.95,.58,.56),bump=.40,nscale=4,coat=.55)
for fn,fl in ((top,1),(bot,0)): Zm=fn(Xm); mid=.70 if BL else Zm; k=np.clip((Ym+.35)/2.55,0,1); hh=(np.abs(top(Xm)-bot(Xm))/2).clip(0,1.3); Zm=Zm+(-1 if fl else 1)*hh*(1-np.sqrt(np.clip(1-k**2.4,0,1)))+.07*np.sin(Xm*5+Ym*4)*k; o=obj(np.column_stack([Xm,Ym,Zm]),grid(700,26) if fl else grid(700,26)[:,::-1],lm); o.parent=RT
cl=tubedr(np.column_stack([0*np.linspace(0,1,8),0*np.linspace(0,1,8),np.linspace(0,.24,8)]),np.linspace(.017,.007,8),F_('cil',(.98,.84,.76),coat=.4),5); CI=[]
for x in np.arange(X0+.2,(X1 if BL else XE+.7),.105):
    for fn,s in ((top,-1),(bot,1)):
        if top(x)-bot(x)<.5: continue
        for y in (-.30,-.05):
            if BL and r.uniform()<np.exp(-((x-XS)/3.4)**2)*1.15: continue
            sl=(fn(x+.02)-fn(x-.02))/.04; CI.append((inst(cl,(x+r.uniform(-.03,.03),y,float(fn(x))),par=RT),x,s,math.atan(sl),r.uniform(-.2,.2)))
bw_=cmesh('bkw',A_([[X0,2.0,-3],[X1,2.0,-3],[X0,2.0,8],[X1,2.0,8]],float),A_([[0,1,3,2]]),np.tile(A_([.56,.20,.21]),(4,1)),vmat('bkm',rough=.6,bump=.2)); bw_.parent=RT
view=std((.5,-13.0,1.6),(0,0,.45),fs=2.8)
def cil(f):
    for o,x,s,a,p in CI: b=.55*math.sin(f*.42-x*2.6+p)+.18; o.rotation_euler=(0 if s>0 else math.pi,(-a+b) if s>0 else (a+b)*1.,0)
if BL:
    EG=Egg(.50,3,corona=58); ME=spermd(.85); SP=[(inst(ME[0]),r.uniform(),r.uniform(-1,1,4),i) for i in range(30)]
    def frame(f):
        cam=0.6+3.9*ss(f,8,120); RT.location=(-cam,0,0); cil(f); x=-.2+2.75*ss(f,0,96); EG.at((x-cam,.15,.62+.05*math.sin(f*.06)),(0,.35*ss(f,0,96)+.03*math.sin(f*.05),0))
        for o,u,v,i in SP: t0=20+60*u; k=ss(f,t0,t0+70); xs=12.2+1.5*abs(v[3]); x1=XS+1.15+1.5*abs(v[0]); hh=float(h(x1))*.72; z=.70+(1.0*v[1])*(1-k)+np.clip(v[1],-1,1)*hh*k; x_=xs*(1-k)+x1*k+.07*math.sin(f*.13+i)*k; beat(o,ME,f,i*.21,1.2); put(o,(x_-cam,-.05+.25*v[2],z+.05*math.sin(f*.2+i*2)),(0,math.pi+.30*math.sin(f*.09+i)*k+.5*v[3]*k,0))
else:
    zo=see('zona',(.86,.92,.98),.24,rough=.10,coat=.8); E=empty(); ZN=inst(ball(zo,5,(.74,)*3,b=.01),par=E); bm=F_('bls',(.98,.78,.58),bump=.2,nscale=5,coat=.35); im_=F_('icm',(.90,.50,.46),bump=.3,coat=.3); nn=F_('nu',(.34,.12,.30)); N=32; q=R3(2)
    ax=[A_([1,0,.15]),A_([.1,.3,1.]),A_([.2,1.,-.2]),A_([1,.3,-.8]),A_([-.5,.6,1.])]; ax=[w/np.linalg.norm(w) for w in ax]; RR=[.56,.42,.335,.265,.215,.165]; DS=[.33,.26,.20,.16,.12]
    pos=[np.zeros((N,3)) for _ in range(6)]
    for s in range(1,6):
        P=pos[s-1].copy()
        for i in range(N): b=(i>>(5-s))&1; g=i>>(6-s); d=ax[s-1]*(1 if g%2==0 else 1)+.35*A_([math.sin(g*2.1),math.cos(g*1.7),math.sin(g*.9)])*(s>1); d/=np.linalg.norm(d); P[i]=P[i]+(1 if b else -1)*DS[s-1]*d
        u=[tuple(w) for w in P.round(5)]; 
        for _ in range(60):   # keep the cells apart and inside the coat
            U_=A_(list(dict.fromkeys(u))); D=U_[:,None]-U_[None]; L=np.linalg.norm(D,axis=2)+np.eye(len(U_))*9; M=(D/L[...,None]*np.clip(1.55*RR[s]-L,0,1)[...,None]*.25).sum(1); V=U_+M; ln=np.linalg.norm(V,axis=1); V=V*np.minimum(1,(.70-RR[s])/np.maximum(ln,1e-6))[:,None]; mp={k_:tuple(v_) for k_,v_ in zip(dict.fromkeys(u),V)}; u=[mp[k_] for k_ in u]
        pos[s]=A_(u)
    od=np.argsort(np.linalg.norm(pos[5]-A_([-.4,0,.1]),axis=1)); BP=np.zeros((N,3)); IC=od[:8]
    for j,i in enumerate(IC): BP[i]=A_([-.36,.10,.02])+A_([.13*math.cos(j*2.4)*(j%3)*.55,.10*(j%2),.17*math.sin(j*2.4)*(.4+.3*(j%3))])
    for j,i in enumerate(od[8:]):
        if j<16: a=j/16*2*np.pi; BP[i]=A_([.60*math.cos(a),-.06,.60*math.sin(a)])
        else: a=(j-16)/8*2*np.pi; BP[i]=A_([.40*math.cos(a),.42,.40*math.sin(a)])
    v,f_=ico(4); CE=[(inst(ball(im_ if i in IC else bm,4,b=.03,seed=i),par=E),inst(ball(nn,3),par=E)) for i in range(N)]; bw=v*.655; k=bw[:,1]>-.02; ds=np.linspace(0,2*np.pi,61); dq=np.linspace(0,1,8); Dq,Ds=np.meshgrid(dq,ds,indexing='ij'); DK=inst(data(np.column_stack([.60*(Dq*np.cos(Ds)).ravel(),.13-.0*Dq.ravel(),.60*(Dq*np.sin(Ds)).ravel()]),grid(8,61),F_('blw',(.97,.80,.70),bump=.3,coat=.3)),par=E); WL=inst(data(bw,f_[k[f_].all(1)][:,::-1],F_('blw',(.97,.80,.70),bump=.3,coat=.3)),par=E)
    TS=[22,52,80,104,124]; hc=blob(F_('hcg',(.30,.66,.40),coat=.4,rough=.3),5,.055,4); HC=[(inst(hc),r.uniform(),r.normal(0,1,3)) for _ in range(46)]; XI=12.6
    def frame(f):
        px=-.4+12.4*np.interp(f,[0,20,140,168],[0,.09,.86,1.]); px=float(np.interp(f,np.arange(0,240),np.convolve(np.pad(-.4+13.*np.interp(np.arange(0,240),[0,150,176],[0,.90,1.]),12,mode='edge'),np.ones(25)/25,'valid'))); cam=px; RT.location=(-cam,0,0); cil(f)
        im=ss(f,182,232); flo=float(bot(px)); z=.70+.06*math.sin(f*.07); land=ss(f,150,180); z=z*(1-land)+(flo+.60)*land-1.02*im; tw=ss(f,124,146); hat=ss(f,158,176); E.location=(0,-.30-.27*land,z); E.rotation_euler=(0,-1.35*land+.25*math.sin(f*.03)*(1-land)+f*.012*(1-land),0); g=1+.12*tw; E.scale=(g,)*3; ZN.scale=(1+.25*hat,)*3; hide(ZN,hat>.6)
        ZN.active_material.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=.24*(1-min(1,hat*1.7)); WL.scale=(max(tw,1e-3),)*3; hide(WL,tw<.05); DK.scale=(max(tw,1e-3),)*3; hide(DK,tw<.9)
        P=pos[0]; R_=RR[0]
        for s,t in enumerate(TS): w=ss(f,t-9,t+9); P=P*(1-w)+pos[s+1]*w; R_=R_*(1-w)+RR[s+1]*w
        for i,(o,n_) in enumerate(CE):
            p=P[i]*(1-tw)+BP[i]*tw; rad=p/(np.linalg.norm(p)+1e-6); an=math.atan2(p[2],p[0]); 
            if i in IC: s=(R_*(1-tw)+.15*tw,)*3
            else: s=(R_*(1-tw)+.075*tw,R_*(1-tw)+.12*tw,R_*(1-tw)+.135*tw)
            put(o,p,(0,-an*tw,0),s); put(n_,p+A_([0,-s[1]*.80,0]),(0,-an*tw,0),A_(s)*A_([.42,.42,.42]))
        for o,u,v_ in HC: t0=196+40*u; k=(f-t0)/40.; d=A_([.55*v_[0]*.8+np.sign(v_[0])*.35,0,-.35-.7*abs(v_[2])*.7]); put(o,A_([0,-.62,z])+d*(.6+1.6*max(0,k)),v_*2,s=float(ss(k,0,.2)*(1-ss(k,.75,1)))+1e-3,hide=k<0 or k>1)
