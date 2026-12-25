# film 70: schistosomes, eggs, larvae, snail, flukes. Film 64's soft-shape tools and foot are reused.
exec(open(ROOT+'/films/64/lib.py').read())
from scipy.interpolate import CubicSpline as CS, PchipInterpolator as PI
def sp(P,n=80): P=A_(P,float); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; return PI(d/d[-1],P)(np.linspace(0,1,n))
def lerp(a,b,u): return A_(a,float)*(1-u)+A_(b,float)*u
def frames(Q,up):   # tangent, side, normal along a line; normal stays near 'up'
    T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; S=np.cross(np.broadcast_to(A_(up,float),T.shape),T); S/=np.linalg.norm(S,axis=1)[:,None]+1e-9; return T,S,np.cross(T,S)
# eggs: amber shell, larva inside. spine: 'side' (mansoni) or 'end' (haematobium), None
def egg(L=.5,R=.20,spine='side',par=None,larva=True,al=.42):
    e=empty(); 
    if par is not None: e.parent=par
    sh=see('eggs',(.86,.62,.26),al,rough=.18,coat=.9); v,f=ico(4); x=v[:,0]; v=v*A_([L,R,R])*(1-.12*x)[:,None]; inst(data(v,f,sh),par=e)
    if spine=='side': P=sp([(-L*.52,0,R*.78),(-L*.62,0,R*1.25),(-L*.80,0,R*1.95)],14)
    else: P=sp([(L*.90,0,0),(L*1.15,0,0),(L*1.42,0,0)],14)
    if spine: inst(tubedr(P,np.linspace(R*.34,.004,14),F_('egsp',(.80,.54,.20),coat=.6),10),par=e)
    e['l']=0
    if larva: o=inst(ball(F_('emi',(.86,.74,.60),bump=.4,nscale=8,coat=.2),3,(L*.70,R*.62,R*.62),b=.06),par=e); e2=inst(ball(F_('emd',(.50,.32,.24)),2),(L*.30,-R*.45,.02),s=R*.22,par=e); return e,o,e2
    return e,None,None
def eggmesh(L=.5,R=.20,spine='side',seed=1):   # one mesh, opaque, for many
    v,f=ico(3); v=v*A_([L,R,R])*(1-.12*v[:,0])[:,None]; c=np.tile(A_([.74,.50,.20]),(len(v),1))*(1+.10*nz(v,9,seed))[:,None]; c=paint(c,np.exp(-((v[:,0]/(L*.6))**2+(v[:,2]/(R*.62))**2)**2)*(v[:,1]<0),(.90,.78,.58)); n=9; a=np.linspace(0,2*np.pi,n); P=sp([(-L*.52,0,R*.78),(-L*.62,0,R*1.25),(-L*.80,0,R*1.95)],8) if spine=='side' else sp([(L*.90,0,0),(L*1.15,0,0),(L*1.42,0,0)],8); r=np.linspace(R*.34,.004,8); T,S,N=frames(P,(0,1,0)); s=(P[:,None]+r[:,None,None]*(np.cos(a)[None,:,None]*S[:,None]+np.sin(a)[None,:,None]*N[:,None])).reshape(-1,3); g=grid(8,n); g=np.vstack([g[:,[0,1,2]],g[:,[0,2,3]]]); o=cmesh('em_',np.vstack([v,s]),np.vstack([f,g+len(v)]),np.vstack([c,np.tile([.78,.52,.20],(len(s),1))]),vmat('emm',rough=.25,bump=.12,ns=10,coat=.6,mott=.06)); me=o.data; bpy.data.objects.remove(o); return me
def cercaria_me(ph=0.,s=1.,n=26,col=(.80,.72,.60)):
    """body, tail and fork in one mesh; long axis x, head at +x; ph = beat of the tail"""
    V=[];F=[];C=[];o=0
    def tb(P,r,c,m=9):
        nonlocal o
        P=A_(P); a=np.linspace(0,2*np.pi,m); T,S,N=frames(P,(0,1,0)); v=(P[:,None]+A_(r)[:,None,None]*(np.cos(a)[None,:,None]*S[:,None]+np.sin(a)[None,:,None]*N[:,None])).reshape(-1,3); g=grid(len(P),m); V.append(v);F.append(np.vstack([g[:,[0,1,2]],g[:,[0,2,3]]])+o);C.append(np.tile(c,(len(v),1)));o+=len(v)
    t=np.linspace(0,1,n); w=lambda x:.10*np.sin(4.2*x+ph)*np.clip(-x*1.6,0,1); x=.52-.62*t; tb(np.column_stack([x,0*x,w(x)]),.115*np.sqrt(np.clip(1-(2*t-1)**2,.002,1))*(1+.15*np.cos(6*t)),col,12); x=-.10-.72*t; tb(np.column_stack([x,0*x,w(x)]),.042*(1-.35*t),A_(col)*.92)
    e=A_([-.82,0,w(np.array(-.82))]); q=.45*math.cos(4.2*-.82+ph)
    for g in (1,-1): u=np.linspace(0,1,10)[:,None]; tb(e+u*A_([-.26,0,g*.17+q*.10]),.024*(1-.8*u[:,0]),A_(col)*.92,7)
    V=np.vstack(V)*s; c=np.vstack(C); c=paint(c,np.exp(-((V[:,0]/s-.40)/.10)**2)*.6,(.60,.40,.30)); ob=cmesh('cc_',V,np.vstack(F),c,vmat('ccm',rough=.35,bump=.15,ns=10,coat=.4,mott=.08)); me=ob.data; bpy.data.objects.remove(ob); return me
def mirac(par=None):   # larva from the egg: pear shape covered with fine moving hairs
    e=empty(); 
    if par is not None: e.parent=par
    v,f=ico(4); x=v[:,0]; v=v*A_([.42,.17,.17])*(1-.30*x)[:,None]; inst(data(v,f,F_('mib',(.84,.74,.58),bump=.3,nscale=8,coat=.3)),par=e); q=R3(3); hr=tubed([[0,0,0],[-.03,0,.05],[-.08,0,.09]],.006,F_('mih',(.94,.90,.80)),4); inst(ball(F_('emd',(.50,.32,.24)),2),(.12,-.13,.03),s=.045,par=e)
    for i in q.choice(len(v),260,replace=False): n=v[i]/A_([.42,.17,.17])**2; n/=np.linalg.norm(n); inst(hr,v[i],Vector(n).to_track_quat('Z','X').to_euler(),par=e)
    return e
def snail(par=None,R=1.,col=(.46,.30,.16)):
    """flat coiled shell (Biomphalaria), foot, head with two thin horns. Shell in the xz plane"""
    e=empty(); 
    if par is not None: e.parent=par
    t=np.linspace(0,4.15*2*np.pi,420); rr=.095*np.exp(.098*t)*R; rad=rr*.33; a=np.linspace(0,2*np.pi,30); T,A=np.meshgrid(t,a,indexing='ij'); Rr=rr[:,None]+rad[:,None]*np.cos(A)*(1+.0*T); y=rad[:,None]*1.10*np.sin(A); V=np.stack([Rr*np.cos(-T+.4),y,Rr*np.sin(-T+.4)],-1).reshape(-1,3); c=np.tile(A_(col),(len(V),1))*(1+.16*np.sin(T.ravel()*22)*.6+.10*nz(V,5,4))[:,None]; c=paint(c,np.clip(np.sin(T.ravel()*2.3),0,1)*.25,(.30,.18,.09)); o=cmesh('shl',V,grid(420,30),c,vmat('shm',rough=.28,bump=.30,ns=14,coat=.6,mott=.12)); o.parent=e
    k=-1; m=A_([rr[k]*math.cos(-t[k]+.4),0,rr[k]*math.sin(-t[k]+.4)]); b=F_('snb',(.34,.24,.20),rough=.3,bump=.4,nscale=12,mottled=.3,coat=.6); F1=sp([m*.92,m+A_([.18,-.0,-.22])*R,m+A_([.62,0,-.34])*R,m+A_([1.02,0,-.28])*R],40); inst(tubedr(F1,np.r_[np.linspace(.27,.24,26),np.linspace(.24,.09,14)]*R,b,18),par=e); hd=F1[-1]
    for g in (1,-1): inst(tubedr(sp([hd+A_([-.12,g*.08,.06])*R,hd+A_([.10,g*.20,.34])*R,hd+A_([.36,g*.28,.52])*R],24),np.linspace(.034,.008,24)*R,b,8),par=e)
    ft=ball(b,4,(.62*R,.26*R,.13*R),b=.05); inst(ft,m+A_([.42,0,-.52])*R,(0,.08,0),par=e); e['mx']=[float(q) for q in m]; return e,m,hd
_TH=np.linspace(0,1,45)
def male_v(Q,face=(0,-1,-.25),R=.40,clench=0.):
    """body of the male along Q: a round front part, then a leaf rolled into an open groove that looks to 'face'"""
    n=len(Q); t=np.linspace(0,1,n); T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; d=A_(face,float); D=d-T*(T@d)[:,None]; D/=np.linalg.norm(D,axis=1)[:,None]+1e-9; S=np.cross(T,D)
    r=R*(.36+.64*sm((t-.10)/.20))*np.sqrt(np.clip(1-np.clip((t-.86)/.14,0,1)**2,.0025,1))*np.sqrt(np.clip(np.minimum(t/.035,1),.02,1)); r=r*(1+.10*clench*np.sin(t*40)); op=.80*sm((t-.17)/.10)*(1-.75*sm((t-.90)/.09))*(1-.0*clench); th=.30*r+.02
    a=op[:,None]+(2*np.pi-2*op[:,None])*_TH[None]; bmp=.022*np.maximum(0,np.sin(a*17+np.arange(n)[:,None]*2.4))*sm((t-.12)/.1)[:,None]
    ou=(r[:,None]+bmp); inn=np.maximum(r-th,.004)*(1-0*op); cyl=(op<.02); inn=np.where(cyl,.004,inn)
    pr=np.concatenate([np.stack([ou*np.cos(a),ou*np.sin(a)],-1),np.stack([inn[:,None]*np.cos(a[:,::-1]),inn[:,None]*np.sin(a[:,::-1])],-1)],1); pr=np.concatenate([pr,pr[:,:1]],1)
    return (Q[:,None]+pr[...,0:1]*D[:,None]+pr[...,1:2]*S[:,None]).reshape(-1,3)
def male_f(n): return grid(n,2*len(_TH)+1)
def male_c(n): t=np.repeat(np.linspace(0,1,n),2*len(_TH)+1); k=np.tile(np.r_[np.ones(45),np.zeros(45),1.],n); q=np.column_stack([t*30,np.tile(np.linspace(0,9,91),n)]); c=np.tile(A_([.80,.66,.54]),(len(t),1))*(1+.09*nz(q,1.4,3)+.05*np.sin(t*260))[:,None]; return paint(c,(1-k)*.8,(.72,.42,.38))
WMM=[None,None]
def tubev(Q,r,m=19): T,S,N=frames(Q,(0,1,.2)); a=np.linspace(0,2*np.pi,m); return (Q[:,None]+A_(r)[:,None,None]*(np.cos(a)[None,:,None]*S[:,None]+np.sin(a)[None,:,None]*N[:,None])).reshape(-1,3)
def fem_c(n,m=19): t=np.repeat(np.linspace(0,1,n),m); a=np.tile(np.linspace(0,2*np.pi,m),n); c=np.tile(A_([.62,.42,.36]),(n*m,1)); g=np.exp(-((np.sin(a*1+t*60)*.5)/.30)**2)*sm((t-.06)/.05); c=paint(c,g*.95,(.07,.015,.015)); return paint(c,(t<.05)*1.,(.80,.62,.52))
def cup(R,m): a=np.linspace(0,2*np.pi,30); pr=[(.02,.35),(.45,.32),(.78,.12),(.86,-.10),(1.02,-.14),(1.12,.02),(1.0,.36),(.62,.62),(.02,.70)]; return data(np.concatenate([np.column_stack([q*np.cos(a),q*np.sin(a),0*a+z]) for q,z in pr])*R,grid(len(pr),30),m)
def eos(R=.3,seed=9,l=3): return Cell(R,seed,mem=F_('eom',(.86,.60,.56),bump=.3),cyt=F_('eoc',(.92,.70,.62),rough=.5),nuc=((-.32,.18,.28,.24,.3),(.30,.14,.27,.23,-.3)),gran=((F_('eog',(.86,.26,.10),rough=.3,coat=.5),44,.06,.085),),l=l)
def leafv(Q,face,W,th,ns=33,rip=0.,ph=0.,cone=.0):
    """flat worm along the line Q: broad leaf, thin edge, wavy rim; 'face' = the side we look at"""
    n=len(Q); t=np.linspace(0,1,n); T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; d=A_(face,float); D=d-T*(T@d)[:,None]; D/=np.linalg.norm(D,axis=1)[:,None]+1e-9; S=np.cross(T,D); w=np.sin(np.pi*np.clip(t,0,1)**.62)**.62
    if cone: w=np.where(t<.13,.17*np.sqrt(np.clip(t/.05,0,1)),.17+(np.sin(np.pi*np.clip((t-.13)/.87,0,1)**.55*.97+.03)**.6)*.83*sm((t-.13)/.12))
    w=np.maximum(w,.015); a=np.linspace(0,2*np.pi,2*ns); ca,sa=np.cos(a),np.sin(a); x=W*w[:,None]*ca[None]; z=th*np.sqrt(w)[:,None]*np.sign(sa)[None]*np.abs(sa)[None]**1.5; z=z+rip*np.sin(t[:,None]*22+ph)*np.abs(ca[None])**4*w[:,None]*np.sign(ca[None])*W
    return (Q[:,None]+x[...,None]*S[:,None]+z[...,None]*D[:,None]).reshape(-1,3)
def leafc(n,ns=33,body=(.44,.20,.11),gut=(.13,.045,.03),organs=True):
    t=np.repeat(np.linspace(0,1,n),2*ns); a=np.tile(np.linspace(0,2*np.pi,2*ns),n); u=np.cos(a); fr=np.sin(a)>-.2; c=np.tile(A_(body),(len(t),1))*(1+.08*nz(np.column_stack([t*12,u*4]),1.2,4))[:,None]
    br=np.abs(((t*13-np.abs(u)*2.4)%1)-.5)<.17; st=np.abs(np.abs(u)-.20)<.055; c=paint(c,(br*(np.abs(u)>.20)*(np.abs(u)<.93)+st)*(t>.12)*(t<.95)*.75,gut)
    if organs: c=paint(c,(np.hypot((t-.27)/.05,u/.20)<1)*1.,(.86,.66,.34)); c=paint(c,(np.abs(u)<.15)*(t>.45)*(t<.8)*(.5+.5*np.sin(t*90+u*20)),(.84,.66,.50))
    return paint(c,(np.hypot((t-.02)/.022,u/.6)<1)*1.,(.86,.62,.50))
