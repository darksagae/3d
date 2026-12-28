# womb opened from the front, with tubes and ovaries. no MODE: loop 120. MODE=copper 0..160: the device goes in folded (0-46), arms open, copper leaves, sperm come up from the cervix and die
exec(open(HERE+'/lib.py').read()); CU=os.environ.get('MODE')=='copper'; r=R3(4); from scipy.interpolate import CubicSpline as CS; RT=empty()
def cap(p,a,b,ra,rb): p=p-A_(a); d=A_(b)-A_(a); t=np.clip((p@d)/(d@d),0,1); return np.linalg.norm(p-t[:,None]*d,axis=1)-(ra+(rb-ra)*sm(t))
def smin(a,b,k): h=np.clip(.5+.5*(b-a)/k,0,1); return b*(1-h)+a*h-k*h*(1-h)
def outer(p): d=smin(cap(p,(-.55,1.95),(.55,1.95),.98,.98),cap(p,(0,1.7),(0,-.55),1.15,.56),.5); d=smin(d,cap(p,(0,-.7),(0,-1.55),.60,.70),.25); return smin(d,np.minimum(cap(p,(-1.1,2.35),(-1.75,2.50),.34,.13),cap(p,(1.1,2.35),(1.75,2.50),.34,.13)),.22)
def cav(p): x,z=np.abs(p[:,0]),p[:,1]; w=np.interp(z,[-2.6,-2.2,-1.55,-1.1,-.75,-.3,.4,1.3,2.0,2.22,2.36],[.08,.09,.15,.17,.075,.09,.17,.42,.80,1.02,0]); return x-w
def vag(p): x,z=np.abs(p[:,0]),p[:,1]; return x-np.interp(z,[-6,-4.5,-2.3,-1.5,-1.15,-1.0],[.62,.66,.90,.98,.90,0]) 
X=np.linspace(-1.95,1.95,330); Z=np.linspace(-6.,3.2,760); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); P=np.column_stack([Xg.ravel(),Zg.ravel()]); do,dc,dv=outer(P),cav(P),vag(P); vw=(dv<.24)&(P[:,1]<-1.0)&(do>0); vl=(dv<0)&(P[:,1]<-1.05)&(do>0); n=nz(P,1.6,3); n2=nz(P,7,4)
M=(do<0)|vw; c=mix((.74,.32,.30),(.88,.50,.44),np.clip(.5+.5*n,0,1))*(1+.05*n2)[:,None]; wv=np.sin(do*30+2.2*n); c=paint(c,(wv>.80)*.45,(.96,.70,.62)); c=paint(c,(do>-.045)*(do<0),(.96,.82,.78)); lin=(dc<.16)&(P[:,1]>-.75)&(do<0); c=paint(c,lin,mix((.96,.62,.56),(.86,.34,.34),np.clip((dc)/.16,0,1))); cx=(dc<.07)&(P[:,1]<=-.75)&(do<0); c=paint(c,cx,(.97,.72,.66)); hol=(dc<0)&(do<0); c=paint(c,hol,(.40,.10,.12)); c=paint(c,vw,(.90,.56,.54)); ru=np.sin(P[:,1]*15+1.6*n); c=paint(c,vl,mix((.62,.24,.26),(.84,.46,.44),np.clip(.5+.5*ru,0,1)))
Y=np.where(hol,.22*np.clip(-dc/.10,0,1),0.)+np.where(vl,.38*np.clip(-dv/.3,0,1),0.)-.05*np.where(vl,ru,0); g=grid(330,760); f_=g[M[g].all(1)]; V=np.column_stack([P[:,0],Y,P[:,1]]); fc=cmesh('utf',V,f_,c,vmat('utm',rough=.42,bump=.20,ns=4,coat=.35)); fc.parent=RT
de=np.where(vw&(do>0),np.clip(.24-dv,0,.24)*2.,np.clip(-do,0,1.1)); Vb=np.column_stack([P[:,0],.02+1.05*np.sqrt(np.clip(1-(1-np.clip(de/1.05,0,1))**2,0,1)),P[:,1]]); b=cmesh('utb',Vb,f_[:,::-1],np.tile(A_([.88,.58,.52]),(len(P),1)),vmat('utc',rough=.36,bump=.2,coat=.5)); b.parent=RT
tm=F_('tub',(.90,.52,.48),bump=.30,nscale=5,coat=.45); fm=F_('fim',(.95,.50,.50),bump=.3,coat=.5); om=F_('ova',(.95,.84,.78),bump=.45,nscale=4,coat=.4); lg=see('blg',(.92,.62,.56),.30,rough=.4,coat=.3)
for s in (-1,1):
    p=A_([[1.55,.05,2.47],[2.0,.0,2.72],[2.5,-.05,2.70],[2.86,-.12,2.25],[2.86,-.20,1.72]])*[s,1,1]; w=CS(np.linspace(0,1,5),p)(np.linspace(0,1,120)); u=np.linspace(0,1,120); inst(tubedr(w,.105+.16*sm(np.clip((u-.35)/.5,0,1))+.012*np.sin(u*60)*(u>.4),tm,18),par=RT); end=w[-1]; ax=w[-1]-w[-4]; ax/=np.linalg.norm(ax)
    for k in range(15): a=k/15*2*np.pi; rd=A_([math.cos(a),math.sin(a),0]); q=np.linspace(0,1,14)[:,None]; L=.42+.12*(k%3); pts=end+rd*.20+(ax*(L*q-.12*q**2)+rd*(.22*q**1.5)+A_([.04*math.sin(k*3),0,0])*np.sin(q*5)); inst(tubedr(pts,np.linspace(.062,.022,14),fm,8),par=RT)
    inst(tubedr(end+ax*np.linspace(-.02,.06,6)[:,None],np.linspace(.20,.10,6),F_('fin',(.50,.12,.14)),14),par=RT)
    oc=A_([2.28*s,.10,1.02]); inst(ball(om,5,(.60,.42,.44),b=.05,fr=3,seed=3+s),oc,(0,.45*s,0),par=RT); inst(tubedr(CS([0,.5,1],A_([[1.0*s,.25,1.75],[1.40*s,.22,1.35],[1.75*s,.15,1.18]]))(np.linspace(0,1,24)),.075,F_('lig',(.94,.78,.70),bump=.3),10),par=RT)
    a=np.linspace(0,1,40); top=CS(np.linspace(0,1,5),A_([[.9,2.3],[1.55,2.45],[2.2,2.66],[2.75,2.3],[2.80,1.6]]))(a); bot=np.column_stack([np.interp(a,[0,1],[.55,2.75]),np.interp(a,[0,.5,1],[-.8,-.2,.75])]); q=np.linspace(0,1,24); W=top[:,None]*(1-q[None,:,None])+bot[:,None]*q[None,:,None]; obj(np.column_stack([W[...,0].ravel()*s,.62+.05*np.sin(W[...,0].ravel()*6),W[...,1].ravel()]),grid(40,24) if s>0 else grid(40,24)[:,::-1],lg).parent=RT
view=std((.5,-13.0,1.8),(0,0,.42),fs=4.) if not CU else std((.4,-10.4,1.5),(0,0,.62),fs=4.)
if CU:
    pl=F_('pla',(.95,.95,.93),rough=.25,bump=.02,coat=.6,mottled=.02); cp=F_('cop',(.90,.42,.16),rough=.22,bump=.04,coat=.6,mottled=.1); cp.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.85; DV=empty(); hx=np.linspace(0,1,900); stem=tube(A_([[0,0,0],[0,0,-.7],[0,0,-1.42]]),.045,pl,12,par=DV); tube(np.column_stack([.062*np.cos(hx*2*np.pi*26),.062*np.sin(hx*2*np.pi*26),-.14-1.12*hx]),.020,cp,6,par=DV); AR=[]
    for s in (-1,1): e=empty(); e.parent=DV; tube(A_([[0,0,0],[.30*s,0,.0],[.62*s,0,.03]]),.042,pl,12,par=e); t=np.linspace(.22,.50,14); tube(np.column_stack([t*s,0*t,0*t+.01]),.056,cp,12,par=e); AR.append((e,s))
    st=[tube(np.column_stack([.03*s+.05*s*np.linspace(0,1,40)*np.sin(np.linspace(0,7,40)),0*np.linspace(0,1,40),np.linspace(-1.42,-3.4,40)]),.012,F_('thr',(.30,.42,.66)),6,par=DV) for s in (-1,1)]
    im=ball(glow('cui',(.98,.50,.16),.9),2,(.030,)*3); IO=[(inst(im),r.uniform(),r.normal(0,1,3),r.uniform(.05,1.2)) for _ in range(90)]; ME=spermd(.42); SP=[(inst(ME[0]),r.uniform(),r.normal(0,1,3),i) for i in range(26)]
def frame(f):
    if not CU: RT.rotation_euler=(0,0,.24*math.sin(2*np.pi*f/120)); return
    u=ss(f,0,40); z=-1.35+3.42*u; DV.location=(0,-.10,z); op=ss(f,34,54)
    for e,s in AR: e.rotation_euler=(0,s*(-1.42)*(1-op),0) if False else (0,-s*1.42*(1-op)*-1*-1,0)
    for o,p,v,d in IO: k=(f/60.+p)%1; b=f-60*k; put(o,A_([.07*v[0]+.75*v[0]*k*.45,-.16-.05*abs(v[1]),2.07-d+.35*v[2]*k*.6]),s=float(ss(k,0,.15)*(1-ss(k,.7,1)))+1e-3,hide=b<50)
    for o,p,v,i in SP:
        t0=52+66*p; k=(f-t0)/70.; h=.35+1.15*abs(v[2])*.5; zz=-3.6+(3.6+h)*min(max(k,0),1)**.8; die=ss(k,.62,.95); wd=np.interp(zz,[-3.6,-2,-1.6,-.7,.3,1.4],[.45,.3,.09,.05,.12,.32]); x=wd*np.clip(v[0],-1.3,1.3)*.75+(.09 if zz>0 and v[0]>0 else -.09 if zz>0 else 0); beat(o,ME,f*(1-.9*die) if die<.5 else i,i*.13,1.3); put(o,(x,-.13-.02*v[1],zz-.25*ss(k,1,1.6)),(0,-np.pi/2+.35*v[0]*.5+1.5*die*np.sign(v[0]),0),hide=k<0)
