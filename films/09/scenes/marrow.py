# inside red marrow: bone beams, fat cells, crowded young cells, a sinusoid with red cells. MODE=norm loop 0..119, MODE=empty 0..160: cells thin out, fat fills the space
exec(open(HERE+'/lib.py').read()); EM=os.environ.get('MODE')=='empty'; r=R3(12)
cz=lambda x:.55+.30*x+.18*np.sin(x*1.1); RS=.78; TV=Tube(x=(-6.4,6.4),y=-.1,wall=.05,m=F_('si',(.74,.30,.30),bump=.3,nscale=4),m2=F_('so',(.80,.52,.46),bump=.3,nscale=4),n=10,Rc=.27,seed=2,sp=1.6,q=.85)
closeloop(TV); PR=[proto(blast(1,1)),proto(eryth(0)),proto(eryth(1)),proto(eryth(2)),proto(myelo()),proto(neutrophil(1,2,l=4)),proto(lymphocyte(1,3,l=4)),proto(stemc())]; MG=proto(megak(1)); RD=[.40,.40,.34,.27,.40,.36,.27,.32]; WT=[.12,.13,.17,.18,.18,.12,.08,.0]
n=300; kd=r.choice(8,n,p=A_(WT)/sum(WT)); fat=r.uniform(size=n)<.06; rad=A_([RD[k] for k in kd])*r.uniform(.9,1.1,n); rad[fat]=r.uniform(.70,.92,fat.sum()); rad[0]=1.15; fat[0]=False
def avoid(P,R):
    g=np.where(P[:,1]>cz(P[:,0]),1,-1); d=np.abs(P[:,1]-cz(P[:,0])); o=np.clip(RS+.08+R-d,0,None)*.6; Q=np.column_stack([0*o,g*o]); b=np.clip(2.1+R-np.hypot(P[:,0]+4.0,(P[:,1]-4.6)),0,None)*.5; v=P-A_([-4.0,4.6]); Q+=v/np.linalg.norm(v,axis=1)[:,None]*b[:,None]; b=np.clip(1.9+R-np.hypot(P[:,0]-4.0,(P[:,1]+4.6)),0,None)*.5; v=P-A_([4.0,-4.6]); Q=Q+v/np.linalg.norm(v,axis=1)[:,None]*b[:,None]; Q[0]=(A_([1.55,3.0])-P[0]); return Q
P,ks=pack(n,rad,(-4.4,4.4),(-6.6,6.6),4,avoid); C=[]
for i in ks:
    p=(P[i,0],r.uniform(-.12,.12),P[i,1]); ph=r.uniform(0,6)
    if fat[i]: o=inst(ball(FAT(),4,b=.02,seed=i),p,s=rad[i]*.97)
    else: o=clone(MG if i==0 else PR[kd[i]],p,(0,r.uniform(0,6),0),rad[i]*.99)
    C.append((o,A_(p),rad[i],bool(fat[i]),ph,r.uniform()))
P3,k3=pack(170,r.uniform(.33,.42,170),(-4.8,4.8),(-7,7),21,lambda P,R:(lambda g,o:np.column_stack([0*o,g*o]))(np.where(P[:,1]>cz(P[:,0]),1,-1),np.clip(RS+.02+R-np.abs(P[:,1]-cz(P[:,0])),0,None)*.6))
for i in k3:
    if np.hypot(P3[i,0]+4,P3[i,1]-4.6)<1.9 or np.hypot(P3[i,0]-4,P3[i,1]+4.6)<1.7: continue
    p=(P3[i,0],.62,P3[i,1]); C.append((clone(PR[r.choice(8,p=A_(WT)/sum(WT))],p,(0,r.uniform(0,6),0),.38),A_(p),.385,False,r.uniform(0,6),r.uniform()))
# layer behind, simple whole cells
cols=[(.50,.44,.68),(.34,.42,.70),(.62,.24,.24),(.78,.60,.64)]; BB=[ball(F_(f'bk{i}',c,bump=.3),3,b=.04) for i,c in enumerate(cols)]; P2,k2=pack(190,r.uniform(.36,.5,190),(-5.4,5.4),(-8,8),9,it=200); BK=[(inst(BB[r.integers(4)],(P2[i,0],1.25+r.uniform(-.2,.2),P2[i,1]),s=.45),r.uniform()) for i in k2]
FB=[inst(ball(FAT(),4,b=.02),(x,2.1,z),s=.6) for x,z in zip(r.uniform(-5,5,26),r.uniform(-7,7,26))]
bn=F_('bone',(.90,.80,.60),bump=.35,nscale=3,mottled=.2,coat=.2)
for (x,z,R) in ((-4.0,4.6,2.05),(4.0,-4.6,1.85)): v,f_=ico(5); inst(data(v*(1+.10*nz(v,2.2,int(x+9)))[:,None]*A_([1.25,.7,1.0])*R*.97,f_,bn),(x,.2,z),(0,-.6,0))
view=std((.7,-12.0,1.6),(0,0,.25),fs=1.6)
def frame(f):
    k=ss(f,10,150) if EM else 0; TV.set(lambda x:RS+.05*np.sin(x*2),f,cz=cz,T=20,v=1.)
    for j,(o,a,q,p,rt,i) in enumerate(TV.c):
        if EM:
            lap=math.floor((i+p+f/20)*TV.sp/TV.per); born=lap*TV.per/TV.sp*20-(i+p)*20
            if j%10>9.5-8*ss(born,0,130): o.hide_render=True
    for o,p,R,ft,ph,u in C:
        w=.03*math.sin(2*np.pi*f/60+ph); a=p+A_([w,0,.03*math.cos(2*np.pi*f/60+ph)])
        if ft: put(o,a,s=R*.97*(1+.42*k*(.6+.6*u)))
        else: t=ss(f,8+110*u,44+110*u) if EM and u<.93 else 0; put(o,a,s=max(1e-3,R*.99*(1-t)),hide=t>.995)
    for o,u in BK: t=ss(f,8+100*u,48+100*u) if EM else 0; put(o,s=.45*(1-t)+1e-3,hide=t>.995)
    for o in FB: put(o,s=.6+1.0*k)
