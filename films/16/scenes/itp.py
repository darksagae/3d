# spleen (0-180): platelets that carry antibodies drift by; the macrophage feels them, folds around them and eats them one after another
exec(open(HERE+'/lib.py').read()); r=R3(9); MP=A_([1.15,.15,.10]); RM_=2.05
MC=macrophage(RM_,3,rough=.05,feet=(((-.9,0,.45),.16,.05),((-.9,0,-.5),.14,.05),((.7,0,.75),.25,.05),((.6,0,-.85),.25,.05)),gran=((F_('mg',(.52,.30,.50)),34,.03,.06),),nuc=((.34,.22,.30,.24,.5),)); put(MC.e,MP)
ab=F_('igg',(.96,.70,.24),bump=.2,nscale=6,coat=.4); AB=beads([[0,0,.26],[0,0,.17],[0,0,.09],[.075,0,.0],[.13,0,-.075],[-.075,0,0],[-.13,0,-.075]],[.052,.045,.05,.045,.052,.045,.052],ab,l=2)
rcv=beads([[0,0,0],[0,0,.10],[.05,0,.19],[-.05,0,.19]],[.04,.04,.045,.045],F_('fcr',(.24,.50,.60),bump=.2,coat=.4),l=2); RC=[]
for a in np.linspace(2.05,4.25,19): RC.append((inst(rcv,par=MC.e),A_([math.cos(a),-.18,math.sin(a)])))
class Tag:
    def __init__(s,i,n=9):
        s.e=empty(); s.P=Plt(i,.36); s.P.o.parent=s.e; q=R3(i+70); d=q.normal(0,1,(n*3,3)); d/=np.linalg.norm(d,axis=1)[:,None]; keep=[]
        for v in d:
            if all(v@w<.80 for w in keep) and len(keep)<n: keep.append(v)
        for v in keep: p=v*A_([1.05,1.05,.36])*.36; nn=v/A_([1.05,1.05,.36]); nn/=np.linalg.norm(nn); R_=Vector(nn).to_track_quat('Z','Y').to_euler(); inst(AB,p+nn*.075,tuple(R_),1.,par=s.e)
EAT=[]; 
for i in range(5): EAT.append((Tag(i),14+i*30,[.42,-.35,.08,-.62,.60][i],[A_([-.75,-.72,-.62]),A_([-.35,-.72,-1.05]),A_([-.95,-.72,.10]),A_([.15,-.72,-.90]),A_([-.62,-.72,.72])][i],r.uniform(0,6,3)))
FL=[(Tag(20+i,8),r.uniform(-8,8),r.uniform(.6,2.8),r.choice([-1,1])*r.uniform(2.5,4.4),r.uniform(0,6,3)) for i in range(8)]
RB=[(inst(rbcd(.44)),r.uniform(-8,8),r.uniform(1.6,3.8),r.uniform(-5.5,5.5),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(44)]
collagen(16,(-7,7),(2.6,4.4),(-5.5,5.5),3,col=(.62,.46,.44)); fog(4.8,.4); view=std((.7,-12,1.5),(0,0,.1),fs=1.4)
def frame(f):
    act=[]
    for T,t0,z1,home,rt in EAT:
        d=f-t0; dr=A_([-math.cos(z1*.75),0,math.sin(z1*.75)]); edge=MP+dr*(RM_*1.02+.38)+A_([0,-.45,0]); st=edge+A_([-4.6,-.2,1.4*z1+.3]); u=np.clip((d+40)/44.,0,1); inn=MP+home; g=ss(d,8,38); dig=ss(d,46,110)
        p=st*(1-u)+edge*u if d<8 else edge*(1-g)+inn*g; s_=1-.72*dig; put(T.e,p,rt*(1-u)+A_([.4,.03*f*(1-min(1,max(0,d)/8.)),0]),s_,hide=False); act.append((dr,ss(d,-6,10)*(1-ss(d,26,46))))
    def mf(V):
        n=V/(np.linalg.norm(V,axis=1)[:,None]+1e-9); W=V.copy(); fr=V[:,1]>-10
        for dr,k in act:
            if k<.002: continue
            c=n@dr; ang=np.arccos(np.clip(c,-1,1)); L_=np.linalg.norm(V,axis=1)/RM_; rim=np.exp(-((ang-.30)/.11)**2); cup=np.exp(-(ang/.17)**2); W=W+(dr[None]*(.78*rim-.22*cup)[:,None])*k*np.clip(L_*1.6-.6,0,1)[:,None]
        return W
    MC.deform(mf)
    for o,v in RC: p=mf((v*RM_*1.0)[None])[0]; a=math.atan2(v[0],v[2]); put(o,p,(0,a,0))
    for T,x,y,z,rt in FL: X_=-7.5+(x+8+f*.05)%16; put(T.e,(X_,y,z+.1*math.sin(f*.05+rt[0])),rt+f*.02,hide=False)
    for o,x,y,z,rt,sp in RB: X_=-7.5+(x+8+f*.06*sp)%16; put(o,(X_,y,z),rt+X_*.4)
