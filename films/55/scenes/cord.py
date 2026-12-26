# a slice of the spinal cord with its roots. MODE horn 0-199: the pain fibre reaches the back horn, passes the message, the next neuron crosses and climbs
# MODE gate 0-239: pain passes; then touch fibres (blue) and the road from the brainstem (green) wake a small braking neuron and little pain gets through
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','horn'); GT=MD=='gate'; q=R3(3)
# section plane = picture plane tilted: x left-right, y front(-)/back(+) of the body is drawn as height on the cut face
HZ=2.3
def out(a): r=2.9+.10*np.cos(2*a); X,Y=r*np.cos(a)*1.08,r*np.sin(a)*.92; g=np.exp(-((a-np.pi/2)/.10)**2); g2=np.exp(-((a-1.5*np.pi)/.07)**2); return X*(1-0*g),Y-.28*g+.75*g2
na,nr=260,90; A,R=np.meshgrid(np.linspace(0,2*np.pi,na),np.linspace(0,1,nr),indexing='ij'); ox,oy=out(A.ravel()); x,y=ox*R.ravel(),oy*R.ravel(); n1=nz(np.column_stack([x,y]),2.2,3); n2=nz(np.column_stack([x,y]),9,5)
def grey(x,y):   # signed distance to the butterfly: slim back horns (up), broad front horns (down), bridge
    X_=np.abs(x); P=np.column_stack([X_,y,0*x]); d=np.minimum(_c(P,(.48,-.05),(1.18,1.62),.26,.20),_c(P,(.50,-.10),(1.02,-1.05),.32,.56)); return np.minimum(d,_c(P,(0,-.02),(.6,-.02),.20,.24))
def _c(P,a,b,ra,rb): a,b=A_([*a,0.]),A_([*b,0.]); d=b-a; t=((P-a)@d/(d@d)).clip(0,1); return np.linalg.norm(P-a-t[:,None]*d,axis=-1)-(ra+(rb-ra)*t)
d=grey(x,y)+.03*n1; c=np.tile(A_([.93,.85,.72]),(len(x),1))*(1+.05*n1+.05*n2)[:,None]; c=paint(c,1-sm((d+.02)/.05),(.70,.47,.44)); c=paint(c,(1-sm((d+.05)/.03))*np.clip(.4+.6*n2,0,1)*.4,(.52,.28,.30)); sg=np.hypot((np.abs(x)-1.17)/.24,(y-1.62)/.26); c=paint(c,(1-sm((sg-.75)/.25))*.8,(.86,.64,.56)); c=paint(c,1-sm((np.hypot(x,y+.02)-.05)/.03),(.25,.10,.12))
W=lambda x,y,z=0.:np.stack(np.broadcast_arrays(A_(x)*1.,A_(z)*1.,A_(y)*1.),-1)   # face looks at the camera (-y); depth = along the cord, up the body = away
cmesh('face',W(x,y),grid(na,nr)[:,::-1],np.clip(c,0,1),vmat('cf',rough=.45,bump=.15,ns=7,coat=.35,mott=.06)); a=np.linspace(0,2*np.pi,na); L=np.linspace(0,9,60); ox,oy=out(a); V=np.stack([np.repeat(ox[:,None],60,1),np.repeat(L[None],na,0),np.repeat(oy[:,None],60,1)],-1).reshape(-1,3); cmesh('side',V,grid(na,60),np.tile(A_([.86,.70,.60]),(len(V),1)),vmat('cs',rough=.4,bump=.2,ns=4,coat=.4,mott=.10))
pm=see('pia',(.92,.70,.66),.18); 
def P_(K,n=90): K=A_(K,float); t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))]; return _PI(t/t[-1],K)(np.linspace(0,1,n))
def nerve(K,r,m,n=90): Q=P_(K,n); inst(tubedr(Q,np.broadcast_to(r,(n,)).astype(float).copy(),m,10)); return Q
rm=see('rootm',(.95,.86,.62),.50); 
for s_ in (1,-1):   # back root with its ganglion, front root
    m=F_('roo',(.93,.83,.62),bump=.2,coat=.35) if s_<0 else rm; nerve([[s_*1.45,-.02,2.15],[s_*2.3,-.10,2.62],[s_*3.1,-.12,2.35],[s_*3.9,-.10,1.65],[s_*5.2,-.1,1.0]],.20+.17*np.exp(-((np.linspace(0,1,90)-.52)/.12)**2),m); nerve([[s_*1.2,-.02,-1.95],[s_*2.2,-.10,-2.2],[s_*3.4,-.12,-1.2],[s_*4.1,-.05,.4],[s_*5.2,0,.75]],.17,F_('roo',(.93,.83,.62),bump=.2,coat=.35))
F0=-.16; pn=F_('pain',(.93,.46,.12),coat=.4,bump=.1); n2m=F_('two',(.72,.20,.34),coat=.4,bump=.12); tn=F_('touch',(.20,.46,.78),coat=.4,bump=.1); bn=F_('brk',(.42,.30,.66),coat=.4,bump=.12); dn=F_('desc',(.26,.58,.34),coat=.4,bump=.1)
PA=nerve([[5.2,F0-.1,1.0],[3.9,F0-.1,1.65],[3.1,F0-.12,2.35],[2.3,F0-.10,2.62],[1.6,F0-.05,2.22],[1.34,F0,1.98],[1.26,F0-.02,1.80]],.050,pn); GN=A_([3.0,F0-.15,2.02]); nerve([GN,[2.98,F0-.13,2.2],[2.95,F0-.12,2.40]],.045,pn,20); inst(ball(pn,3,(.15,.12,.15),b=.05),GN); inst(ball(pn,3,(.10,.09,.10)),PA[-1])
S2=A_([1.10,F0-.04,1.36]); inst(ball(n2m,4,(.20,.14,.20),b=.08,fr=5),S2); [nerve([S2,S2+A_(d)*.6+A_([.02,0,.03]),S2+A_(d)],np.linspace(.055,.022,30),n2m,30) for d in ([.13,-.02,.30],[-.10,0,.36],[-.28,0,.12],[.26,0,.05])]
N2=nerve([S2,[.90,F0,.85],[.45,F0,.10],[0,F0,-.24],[-.75,F0,-.42],[-1.55,F0,-.72],[-2.0,F0,-.85]],.045,n2m); UP=nerve([[-2.0,F0,-.85],[-2.13,F0-.06,-.90],[-2.20,F0-.30,-.92],[-2.22,F0-1.2,-.92],[-2.22,F0-4,-.92],[-2.22,F0-9,-.92]],.045,n2m); ROAD=np.vstack([N2,UP[1:]])
if GT:
    TA=nerve([[5.2,F0-.05,.78],[3.95,F0-.05,1.42],[3.2,F0-.05,2.12],[2.3,F0-.05,2.44],[1.62,F0-.02,2.36],[.92,F0,2.12],[.62,F0-.02,1.72],[.66,F0-.02,1.48]],.080,tn); inst(ball(tn,3,(.10,.08,.10)),TA[-1]); BR=A_([.72,F0-.06,1.32]); BR=A_([.66,F0-.06,1.30]); inst(ball(bn,4,(.15,.12,.15),b=.08,fr=5),BR); BA=nerve([BR,[.80,F0-.12,1.52],[.98,F0-.16,1.66],[1.14,F0-.16,1.68]],.036,bn,40); inst(ball(bn,3,(.085,)*3),BA[-1]); DE=nerve([[2.15,F0-9,.62],[2.15,F0-4,.62],[2.15,F0-1.,.62],[2.10,F0-.14,.62],[1.85,F0-.02,.64],[1.35,F0-.02,.74],[.80,F0-.02,.98],[.70,F0-.04,1.16]],.050,dn); inst(ball(dn,3,(.085,)*3),DE[-1])
sp=lambda n,c:[inst(ball(glow(n,c,2.4),3)) for _ in range(6)]; SA,SB=sp('spa',(1.,.58,.14)),sp('spb',(1.,.36,.40)); ST,SR,SD=(sp('spt',(.35,.70,1.)),sp('spr',(.72,.52,1.)),sp('spd',(.45,.95,.50))) if GT else ([],[],[])
gm=ball(glow('glt',(1.,.62,.16),.5),2,(.030,)*3); sm_=ball(glow('sbp',(.95,.35,.62),.5),2,(.036,)*3); MO=[(inst(gm if i%3 else sm_),q.normal(0,1,3),q.uniform()) for i in range(60)]
V0=(A_([0,-10.4,8.6]),A_([0,-1.5,.1])); V1=(A_([.7,-5.8,6.2]),A_([.75,-.75,1.0])); view=std(V0[0],V0[1],fs=3.2,up=(0,-1,0))
def cam(z): view(tuple(V0[0]*(1-z)+V1[0]*z),tuple(V0[1]*(1-z)+V1[1]*z))
def run(S,K,T,dur,r,f):
    for o,t in zip(S,list(T)+[9999]*6): u=(f-t)/dur; k=0 if u<0 or u>1 else r*min(1,8*u,8*(1-u)); i=np.clip(u,0,1)*(len(K)-1); a=int(i); b=min(a+1,len(K)-1); put(o,K[a]+(K[b]-K[a])*(i-a)+A_([0,-.05,0]),s=max(k,1e-3),hide=k<.004)
def frame(f):
    if not GT:
        z_=ss(f,44,86)*(1-ss(f,120,160)); cam(z_); T=[6]; run(SA,PA,T,68,.095,f); run(SB,ROAD,[104],90,.095,f); G=[74]
    else:
        z_=ss(f,10,50); cam(.80*z_); T=[-26,34,94,154,214]; k=ss(f,120,140); run(SA,PA,T,60,.075,f); run(SB,ROAD,[34,94,9999],80,.075,f); G=[34,94]; 
        run(ST,TA,[96,124,152,180],44,.075,f); run(SD,DE,[108,146,184],44,.065,f); run(SR,BA,[140,168,196,224],18,.055,f)
    for i,(o,h,u) in enumerate(MO):
        s_=0; p=PA[-1]
        for t in G+([154,214] if GT else []):
            w=(f-t-8*u)/30.
            if 0<w<1: s_=min(1,6*w,3*(1-w)); 
            if 0<w<1 and t>120 and GT and i%7: s_=0
            if 0<w<1: e=ss(w,0,.5); p=PA[-1]+A_([-.02,-.10,-.08])*(1-e)+(S2+A_([.02,-.16,.27])-PA[-1])*e+A_([.13*h[0],-.04*abs(h[1]),.07*h[2]])*e
        put(o,p,s=max(s_,1e-3),hide=s_<.02)
