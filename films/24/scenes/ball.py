# a tumour cut open: it grows, the middle starves and dies, it calls vessels (green VEGF); crooked vessels grow in; cells and markers (gold) leave by the blood. 0..240
r=R3(8); collagen(90,(-8,8),(2.6,5),(-6.5,6.5),4); view=std((.6,-13.6,1.5),(0,0,.1),fs=1.6); RM=2.45; v3,f3=ico(3)
live=[ball(F_('tl%d'%i,c,bump=.35,nscale=6,coat=.2),3,b=.07,fr=3,seed=i) for i,c in enumerate(((.62,.34,.52),(.70,.42,.56),(.54,.28,.48)))]; hyp=ball(F_('hy',(.52,.40,.56),bump=.35),3,b=.08,seed=4); ded=ball(F_('nec',(.27,.17,.13),rough=.8,bump=.7,coat=0),3,b=.22,fr=4,seed=5); nuc=ball(F_('nn',(.26,.07,.28),bump=.3),2,(1,.7,1))
P=[]; 
while len(P)<1400:
    p=r.uniform(-1,1,3)*RM; p[1]=r.uniform(-.15,1.)*RM
    if np.linalg.norm(p)<RM: P.append(p)
P=A_(P)
for _ in range(60):   # even spacing
    T=cKDTree(P); d,i=T.query(P,k=8); u=P[:,None]-P[i]; w=np.clip(.40-d,0,None)[:,:,None]; P=P+(u/(d[:,:,None]+1e-6)*w).sum(1)*.35; P[:,1]=np.maximum(P[:,1],-.15); n=np.linalg.norm(P,axis=1); P*=np.minimum(1,RM/n)[:,None]
RD=np.linalg.norm(P,axis=1); front=P[:,1]<.12; CE=[(inst(live[i%3]),inst(ded),inst(nuc) if front[i] else None,r.uniform(0,6,3),r.uniform(-1,1)) for i in range(len(P))]
# parent vessels on both sides, and their crooked branches
TV=[Tube(x=(-8,8),z=0,y=0,n=11,Rc=.19,sp=1.5,q=.75,wall=.10,seed=3+i) for i in range(2)]
ZV=(3.75,-3.55); vm=F_('vs',(.74,.12,.09),bump=.4,nscale=6,coat=.45); BR=[]
for k in range(13):
    top=k%2; x0=r.uniform(-2.7,2.7); q=A_([x0,-.12,ZV[top]+(-.50 if top==0 else .50)]); a=r.uniform(-.9,.9); end=A_([1.35*math.sin(a)+.2*x0,-.62-.15*r.uniform(),(1 if top==0 else -1)*(1.15+.5*r.uniform())]); t=np.linspace(0,1,70)[:,None]; Q=q*(1-t)+end*t; am=np.sin(np.pi*t[:,0])**.6; Q[:,0]+=am*(.30*np.sin(t[:,0]*r.uniform(9,17)+k)+.16*np.sin(t[:,0]*27+k)); Q[:,2]+=am*.16*np.sin(t[:,0]*r.uniform(12,20)+2*k); s=RM*1.03; rr=np.linalg.norm(Q*[1,0,1],axis=1); Q[:,1]=np.minimum(Q[:,1],-.34-.10*(rr<s)); R=(.085+.05*r.uniform())*(1+.35*np.sin(t[:,0]*31+k)*am+.25*np.sin(t[:,0]*13)); BR.append((Q,R,r.uniform(),[None]))
    if k%3==0: i=36; b=end+A_([r.uniform(-1,1),0,r.uniform(-.5,.5)]); tt=np.linspace(0,1,40)[:,None]; Q2=Q[i]*(1-tt)+b*tt; Q2[:,0]+=.12*np.sin(tt[:,0]*14)*np.sin(np.pi*tt[:,0]); Q2[:,1]=np.minimum(Q2[:,1],-.45); BR.append((Q2,.075*(1+.3*np.sin(tt[:,0]*20)),1.05,[None]))
vg=ball(glow('vegf',(.25,.85,.55),1.1),2); SG=[(inst(vg),r.uniform(0,2*np.pi),r.uniform()) for _ in range(150)]; mk=ball(glow('mk',(1.,.74,.20),1.0),2); MK=[(inst(mk),r.integers(0,13),r.uniform(),r.uniform(-.3,.3)) for _ in range(120)]
def frame(f):
    g=.36+.64*ss(f,0,120); act=ss(f,46,104); feed=ss(f,150,220)
    for i,(o,d,n,rt,q) in enumerate(CE):
        rr=RD[i]/RM; lim=1.0; vis=ss(g*1.02-rr,0,.05); depth=g*RM-RD[i]; de=sm((depth-1.02-.10*q-.35*feed)/.22)*act; p=P[i]*(1+.012*math.sin(f*.08+rt[0])); sc=.235*vis; k=1-de; put(o,p,rt,s=max(1e-3,sc*(.35+.65*k)),hide=vis<=0 or de>=.99); put(d,p,rt,s=max(1e-3,sc*(.30+.42*de)),hide=vis<=0 or de<=.01)
        if n: put(n,p+A_([0,-.150,0]),(0,rt[1],0),s=max(1e-3,sc*.56*k),hide=vis<=0 or de>.8)
    for tv,z in zip(TV,ZV): tv.set(lambda x:.46+.03*np.sin(x*1.4),f,cz=lambda x,z=z:z+.10*np.sin(x*.9+z),T=24)
    for Q,R,u,h in BR:
        if h[0]: bpy.data.objects.remove(h[0]); h[0]=None
        k=ss(f,98+26*min(u,1)+(26 if u>1 else 0),160+26*min(u,1)+(16 if u>1 else 0))
        if k>.03: n=max(4,int(len(Q)*k)); e=np.clip((n-1-np.arange(n))/5.,0,1)**.5*.95+.05; h[0]=inst(tubedr(Q[:n],np.broadcast_to(R,len(Q))[:n]*e*(.55+.45*k),vm,10))
    fade=ss(f,54,74)*(1-.75*ss(f,170,215))
    for o,a,u in SG: k=(f/62.+u)%1; rad=g*RM+.1+k*(1.75); put(o,A_([rad*math.cos(a),-.35,rad*math.sin(a)]),s=.052*min(1,8*k,5*(1-k))*fade+1e-3,hide=fade<=.01 or abs(rad*math.sin(a))>3.3)
    for o,k,u,q in MK:   # marker proteins drain back along a branch and away in the vessel
        Q=BR[[i for i,b in enumerate(BR) if b[2]<=1][k]][0]; t=((f-176)/56.-u); t=t%1 if t>0 else -1
        if t<0: put(o,hide=True); continue
        if t<.5: j=(1-2*t)*(len(Q)-1); i=int(j); p=Q[i]+A_([0,-.20,0])
        else: z=ZV[0 if Q[0,2]>0 else 1]; w=2*t-1; p=A_([Q[0,0]+5.5*w,-.25,Q[0,2]+(z-Q[0,2])*min(1,w*4)+q*.8*min(1,w*4)])
        put(o,p,s=.055*min(1,10*t,8*(1-t))+1e-3,hide=False)
