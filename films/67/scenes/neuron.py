# a nerve cell of the brain, opened: Negri bodies grow (10-90), bullets are built and pass out to the next cell (70-190); signals become few and disordered, the cell stays whole
exec(open(HERE+'/lib.py').read()); r=R3(4)
def nfn(P):
    d=_ell(P,(0,0,-.25),(1.70,1.35,1.95)); 
    for q in BR: 
        for p0,p1,a0,a1 in q: d=smin(d,_cap(P,p0,p1,a0,a1),.30)
    return d+.035*nz(P,1.6,3)
def branch(p,v,ra,n,sd,sp=.55,l=1.15):
    q=R3(sd); o=[]; p=A_(p,float); v=A_(v,float)/np.linalg.norm(v)
    def go(p,v,ra,k):
        if k==0 or ra<.085: return
        p1=p+v*l*(.8+.4*q.uniform()); o.append((p,p1,ra,ra*.72)); 
        if k<n and q.uniform()<.75:
            for s in (1,-1): w=v+q.normal(0,.22,3)*A_([1,.6,1])+s*sp*A_([v[2],0,-v[0]]); go(p1,w/np.linalg.norm(w),ra*.60,k-1)
        else: w=v+q.normal(0,.20,3); go(p1,w/np.linalg.norm(w),ra*.74,k-1)
    go(p,v,ra,n); return o
BR=[branch((0,0,1.1),(0,0,1),.62,5,3,.45,1.25),branch((1.0,0,.4),(1,.1,.45),.34,4,4),branch((-1.0,0,.4),(-1,.15,.55),.34,4,5),branch((-1.0,0,-1.2),(-1,.05,-.45),.30,4,6),branch((1.0,0,-.9),(1,.1,-.3),.30,4,9)]
AXP=A_([(0,0,-1.8),(.10,0,-2.8),(-.05,0,-4.0),(.1,0,-5.4),(0,0,-8.5)]); BR.append([(AXP[i],AXP[i+1],(.42,.27,.24,.24)[i],(.27,.24,.24,.24)[i]) for i in range(4)])
V,F=sdfmesh(nfn,[-5.5,-1.9,-8.4],[5.5,2.1,7.2],.055)
# open the cell body at the front
CY=-.32; op=((V[:,0]/1.72)**2+((V[:,2]+.25)/1.96)**2<1.15)&(V[:,1]<CY); W_=V.copy(); W_[op,1]=CY; keep=~op[F].all(1); c=np.tile(A_([.62,.50,.66]),(len(V),1))*(1+.10*nz(V,3,4))[:,None]; NB=cmesh('neu',W_,F[keep],c,vmat('nem',rough=.42,bump=.25,ns=8,coat=.35,mott=.08))
from bisect import bisect
b=np.linspace(0,2*np.pi,181); rr=np.linspace(0,1,70); Rr,B=np.meshgrid(rr,b,indexing='ij'); ed=[]
for t in b: 
    s=np.linspace(.8,2.4,200); P=np.column_stack([s*np.cos(t),0*s+CY,s*np.sin(t)-.25]); q=nfn(P); k=np.argmax((q>-.02)|((P[:,0]/1.72)**2+((P[:,2]+.25)/1.96)**2>1.15)); ed.append(s[k] if k else 1.9)
ed=A_(ed); X=Rr*ed*np.cos(B); Z=Rr*ed*np.sin(B)-.25; P2=np.column_stack([X.ravel(),Z.ravel()]); cc=np.tile(A_([.84,.70,.76]),(len(P2),1))*(1+.07*nz(P2,2,3))[:,None]; NC=(-.10,.25); nis=sm((nz(P2,3.4,8)-.35)/.2)*(np.hypot(P2[:,0]-NC[0],P2[:,1]-NC[1])>.85); cc=paint(cc,nis*.40,(.52,.38,.70)); rim=sm((Rr.ravel()-.955)/.02); cc=paint(cc,rim,(.62,.44,.62)); cmesh('cut',np.stack([X,0*X+CY+.012+.015*nz(P2,3,2).reshape(X.shape),Z],-1).reshape(-1,3),grid(70,181)[:,::-1],cc,vmat('ncut',rough=.55,bump=.2,ns=8,coat=.15,mott=.06))
inst(ball(F_('nuc',(.80,.66,.80),bump=.25,nscale=6,coat=.2),5,(.66,.42,.70),b=.02),(NC[0],CY+.10,NC[1])); inst(ball(F_('nol',(.40,.16,.42),bump=.3),4,(.19,.16,.19),b=.06),(NC[0]+.05,CY-.30,NC[1]+.05)); mit=ball(F_('mit',(.80,.44,.34),bump=.4,coat=.3),3,(.16,.07,.07),b=.05)
for _ in range(26):
    t=r.uniform(0,6.28); w=r.uniform(.95,1.55); p=(w*math.cos(t),CY-.03,w*1.1*math.sin(t)-.25)
    if abs(p[2]+.25)<1.7: inst(mit,p,(0,r.uniform(0,3),0))
NG=F_('neg',(.46,.05,.13),rough=.30,bump=.35,nscale=7,mottled=.35,coat=.6); NP=[(-.98,-.75,.34),(.72,-.95,.40),(1.05,.62,.26),(-1.05,.85,.24),(.05,-1.35,.27),(.35,1.10,.20)]; ND=[(inst(ball(NG,4,(1,.65,.92),b=.05,seed=k)),A_([x,CY-.08,z]),s,k) for k,(x,z,s) in enumerate(NP)]
BM=bullet_me(.052,.19,n=36); BU=[(inst(BM),k%6,r.uniform(),r.normal(0,1,3),k) for k in range(96)]
# neighbour cell endings that touch the dendrites; virus crosses to them
prs=F_('pre',(.52,.62,.80),bump=.2,coat=.35); SY=[]
TI=[q[k] for q,k in ((BR[1],0),(BR[2],0),(BR[3],0),(BR[4],0),(BR[0],0))]; DEND=[A_([p1[0],p1[1],p1[2]]) for p0,p1,a0,a1 in TI]
for (p0,p1,a0,a1),sg in zip(TI,(1,1,-1,-1,1)):
    d=(p1-p0)/np.linalg.norm(p1-p0); nn=A_([-d[2],0,d[0]]); nn*=sg if nn[2]*sg>=0 or abs(nn[2])<.2 else 1; m=(p0+p1)/2+A_([0,-.15,0]); q=m+nn*(a0*.85+.36); inst(ball(prs,4,(.30,.26,.24),b=.04),q,(0,-math.atan2(nn[2],nn[0])+1.57,0)); t=np.linspace(0,1,30)[:,None]; far=q+nn*7+A_([6.*np.sign(q[0]),2.5,0]); inst(tubedr(q*(1-t)+far*t+A_([0,0,.4])*np.sin(3*t),.085,prs,10)); SY.append((q,m+nn*a0*.8))
sg=glow('sgn',(1.,.88,.45),3.0); SG=[(inst(ball(sg,2,(.16,.14,.16))),k) for k in range(5)]; AS=[inst(ball(sg,2,(.15,.15,.34))) for _ in range(3)]
view=std((2.6,-15.,2.0),(0,0,-.55),fs=3.,lens=44)
def frame(f):
    for o,p,s,k in ND: g=ss(f,6+7*k,64+8*k); put(o,p,s=max(s*g*(1+.02*math.sin(f*.1+k)),1e-3),hide=g<=.01)
    for o,k,q,v,j in BU:
        t0=56+92*q; w=f-t0; p=ND[k][1]; s=ND[k][2]; a=6.283*((j*.618)%1); e=p+A_([math.cos(a),-.35,math.sin(a)])*s*1.15; u=ss(w,0,18); m=1-.0; pos=e
        if j%2: 
            d=j//2%5; D=DEND[d]; S0,S1=SY[d]; g1,g2,g3=ss(w,16,46),ss(w,44,66),ss(w,64,86); mid=S1+A_([.10*v[0],-.12,.10*v[2]]); en=S0+A_([.16*v[0],-.27,.12*v[2]]); pos=((e*(1-g1)+(mid*.55+e*.45+A_([0,-.35,0]))*g1)*(1-g2)+mid*g2)*(1-g3)+en*g3
        else: pos=e+.05*v*math.sin(f*.06+q*6)+A_([.25*v[0],0,.2*v[2]])*ss(w,10,70)*A_([1,0,1])
        put(o,pos,(0,a+.3*math.sin(f*.05+j),.2*v[1]),max(u,1e-3),hide=w<=0)
    good=1-ss(f,80,130)
    for o,k in SG:
        P0=SY[k][1]; per=24 if f<100 else 57+13*k; ph=((f+k*5)%per)/12.; pr=1. if good>.5 else (.75 if (k+int(f/per))%2 else 0.); u=np.clip(ph,0,1); p=P0*(1-u)+A_([0,-.45,-1.2])*u; put(o,p+A_([0,-.30,0]),s=max(math.sin(math.pi*u)*pr,1e-3),hide=ph>=1 or pr==0)
    for j,o in enumerate(AS):
        T=30. if f<100 else 74.; u=((f/T+j/3.)%1); hid=(f>=100 and j!=0) ; z=-1.9-6.3*u; put(o,(np.interp(-z,-AXP[:,2],AXP[:,0]),-.22,z),s=max((1 if f<100 else .7)*min(1,u*8),1e-3),hide=hid)
    view((2.6+.35*math.sin(f/200*6.28),-15.,2.0))
