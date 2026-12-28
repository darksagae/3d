# the real liver seen from the front: tumour cells arrive through the portal vein, deposits grow in it until it is large and lumpy. 0..220
O=organ('gut'); V,F=O['liv']; C0=A_([-18,-125,1112.]); K=1/27.; r=R3(4); view=std((.6,-18,1.8),(.15,0,-.75),fs=30); V=(V-C0)*K
# finer mesh for smooth lumps
def sub(V,F):
    E=np.sort(np.vstack([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]),1); u,inv=np.unique(E,axis=0,return_inverse=True); inv=inv.ravel(); M=V[u].mean(1); n=len(F); a,b,c=[inv[i*n:(i+1)*n]+len(V) for i in range(3)]; return np.vstack([V,M]),np.vstack([np.column_stack(q) for q in ((F[:,0],a,c),(F[:,1],b,a),(F[:,2],c,b),(a,b,c))])
F=np.asarray(F)[:,:3]; V,F=sub(*sub(V,F)); m=vmat('liv',rough=.36,bump=.28,ns=5,coat=.5); n1=nz(V,1.6,3); n2=nz(V,7,5); base=np.tile(A_([.40,.095,.065]),(len(V),1))*(1+.10*n1[:,None]+.07*n2[:,None]); LV=cmesh('liver',V,F,base,m); LV.data.polygons.foreach_set('use_smooth',np.ones(len(F),bool))
fn=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); N=np.zeros_like(V); [np.add.at(N,F[:,i],fn) for i in range(3)]; N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; ce=V.mean(0)
if ((V-ce)*N).sum(1).mean()<0: N=-N
fr=np.where((N[:,1]<-.35))[0]; S=[]
for _ in range(4000):
    p=V[fr[r.integers(len(fr))]]; R=r.uniform(.30,.85)
    if all(np.linalg.norm(p-q)>(R+R2)*.86 for q,R2,_ in S): S.append((p,R,r.uniform()))
    if len(S)>=26: break
D=[(np.linalg.norm(V-p,axis=1),p,R,u) for p,R,u in S]
# portal vein and its two branches below the liver (right branch on the left of the picture)
e=empty(); vm=F_('pv',(.26,.22,.46),bump=.25,coat=.4); ivs=see('pvs',(.30,.26,.52),.26); lo=V[(np.abs(V[:,0]-.6)<.4)][:,2].min(); t=np.linspace(0,1,60)[:,None]
def bez(a,b,c,d): return (1-t)**3*A_(a)+3*(1-t)**2*t*A_(b)+3*(1-t)*t**2*A_(c)+t**3*A_(d)
hil=A_([.55,-.6,lo+.35]); W=[bez((1.25,-.9,-9.5),(1.15,-.9,-6.5),(.70,-.9,-3.6),hil)]; W.append(bez(hil,hil+A_([-.3,0,.35]),hil+A_([-1.0,.3,.5]),hil+A_([-1.8,.8,.8]))); W.append(bez(hil,hil+A_([.2,0,.35]),hil+A_([.7,.3,.5]),hil+A_([1.2,.8,.8])))
for w,R in zip(W,(.34,.24,.22)): tubedr_=inst(tubedr(w,np.full(60,R),ivs,20))
me=rbcd(.12); RB=[(inst(me),r.uniform(),r.uniform(0,6.28),r.uniform()**.5*.18,r.uniform(0,6,3),i%2+1) for i in range(120)]; tc=ball(F_('tcell',(.60,.40,.62),bump=.3),3,b=.1); TC=[(inst(tc),i/9.,i%2+1) for i in range(9)]
def way(u,b): i=min(59,u*2*59) if u<.5 else 0; w=W[0] if u<.5 else W[b]; j=(u*2 if u<.5 else u*2-1)*59; i=int(min(j,58)); return w[i]+(w[i+1]-w[i])*(j-i)
def frame(f):
    a=.16*math.sin(2*np.pi*f/220.); view((18*math.sin(a)+.6,-18*math.cos(a),1.8),(.15,0,-.75)); c=base.copy(); dv=np.zeros(len(V)); sw=ss(f,60,215)
    for d,p,R,u in D:
        g=ss(f,26+62*u,150+66*u); rr=max(R*g,1e-3); q=d/rr; h=np.sqrt(np.clip(1-q**2,0,1)); dip=-.42*np.exp(-(q/.34)**2)*(g>.5)*ss(f,140,200); dv=np.maximum(dv,rr*.55*h*(1+dip)); k=(1-sm((q-.90)/.14))*min(1,g*6); c=paint(c,k,A_([.86,.70,.54])[None]*(1+.06*n2[:,None])); c=paint(c,k*np.exp(-(q/.40)**2)*.45,(.70,.42,.32)); c=paint(c,np.exp(-((q-1.06)/.10)**2)*.55*min(1,g*4)*(g>.02),(.52,.05,.05))
    P=ce+(V-ce)*(1+.11*sw)+N*dv[:,None]; c=paint(c,sw*.20,(.50,.22,.08)); setv(LV,P); setc(LV,np.clip(c,0,1)); LV.data.update()
    for o,u,an,q,rt,b in RB: k=(u+f/110.)%1; p=way(k,b); put(o,p+A_([q*math.cos(an),q*math.sin(an),0]),rt+f*.04,hide=False)
    for o,u,b in TC: k=(f/96.-u*1.0); ok=0<=k<=1; put(o,way(min(max(k,0),1),b)+A_([0,-.05,0]),(f*.04,u*6,0),s=.17,hide=not ok)
