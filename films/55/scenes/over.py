# MODE over 0-239: morphine (gold) crowds the rhythm centre in the brainstem; breaths grow shallow, then stop for long | MODE back 0-239: naloxone (pink) takes its place, the breaths return, and later weaken again as it wears off
exec(open(HERE+'/lib.py').read()); BK=os.environ.get('MODE','over')=='back'; exec(open(HERE+'/person.py').read()); P=Person(C0=(0,-1.0,13.05)); W=P.T
s_=ball(glow('spk',(1.,.62,.18),2.6),3); nm=F_('phr',(.95,.82,.46),coat=.4); NV=[]
for g in (1,-1):   # phrenic nerve: from the neck part of the spinal cord (C3-C5) to the diaphragm
    Q=CS(np.linspace(0,1,6),A_([[g*.05,-.60,14.12],[g*.24,-.72,13.95],[g*.34,-1.0,13.5],[g*.36,-1.36,12.9],[g*.42,-1.52,12.2],[g*.55,-1.42,11.78]]))(np.linspace(0,1,120)); inst(tubedr(W(Q),.022,nm,8)); NV.append((W(Q),[inst(s_) for _ in range(3)]))
CT=A_([0,-.90,14.98]); q=R3(3); mk=ball(see('air2',(.62,.86,1.),.60,rough=.15,coat=.5),2); AIR=[]
bv=P.LG[[k for _,_,k in P.LG].index('bro')][1]
for p in bv[q.integers(0,len(bv),110)]/100.: g=1 if p[0]>0 else -1; AIR.append((inst(mk,s=.030),np.vstack([[.0+.45*q.normal(),-2.5-.7*q.uniform(),14.85+.35*q.normal()],P.air[::12],[[0,-.98,13.7],[0,-.96,13.15],[g*.24,-.92,12.88],[(g*.24+p[0])/2,(p[1]-.92)/2,(12.88+p[2])/2],p]]),q.uniform(),q.normal(0,1,3)))
AIR=[(o,_PI(np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))]/np.linalg.norm(np.diff(K,axis=0),axis=1).sum(),K),u,w) for o,K,u,w in AIR]
BT=[(-30,44,.25),(26,44,.22),(88,44,.60),(132,42,.95),(174,42,.90),(222,44,.5)] if BK else [(-40,40,1.),(0,44,.95),(50,46,.55),(128,46,.25)]
mm=molecule('morphine',(.95,.78,.22),.034,r=.8,b=.3); nx=molecule('naloxone',(.86,.16,.50),.034,r=.8,b=.3); q2=R3(12); OP=[]
for i in range(18 if not BK else 28): a_=q2.uniform(-2.6,-.4); h_=q2.uniform(-.50,.42); OP.append((inst(mm if i<14 or not BK else nx),A_([.46*math.cos(a_),-.90+.46*math.sin(a_),14.98+h_]),i,q2.uniform(0,6,3),(i>=14 and BK)))
def vol(f): return max([0]+[d*float(np.sin(np.pi*np.clip((f-a)/n,0,1))**2) for a,n,d in BT])
world(col=(.24,.18,.18),k=.9,bg=(.026,.014,.018)); cyc.area('k',(9,-13,8),(0,0,0),5,2100,(1,.95,.88)); cyc.area('r',(-6,8,6),(0,0,0),5,1700,(.75,.84,1)); cyc.area('f',(-9,-11,-3),(0,0,0),8,800,(.9,.93,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
def frame(f):
    a=.62+.06*math.sin(2*np.pi*f/240.); kit.look(c_,(13.2*math.sin(a),-13.2*math.cos(a),.9),(-.12,0,-.45),(0,0,1)); v=vol(f); d_=(ss(f,60,200) if not BK else 1-.8*ss(f,90,170)); setc(P.skin,paint(np.tile(SKD*1.25,(len(P.P[0][1]),1)),.45*d_,(.10,.10,.16))); P.skin.data.update(); P.set(0,v)
    fire=max([0]+[d*ss(f,a_-3,a_+2)*(1-ss(f,a_+n*.34,a_+n*.52)) for a_,n,d in BT]); P.glow_brain(lambda V,k: (np.exp(-(np.linalg.norm(V-CT,axis=1)/.20)**2)*(.15+1.5*fire))[:,None]*A_([1.,.45,.08]))
    for Q,S in NV:
        for j,o in enumerate(S):
            r_=0; k=0
            for a_,n,d in BT:
                u=(f-a_-2-4*j)/16.
                if 0<=u<=1: k=int(u*119); r_=.075*(.45+.55*d)*math.sin(np.pi*u)**.8
            put(o,Q[k]+A_([0,-.02,0]),s=max(r_,1e-3),hide=r_<.004)
    for i,(o,K,u,w) in enumerate(AIR): s=float(np.clip(v*1.35-.45*u,0,1)); put(o,W(K(s))+.018*A_([math.sin(f*.1+i),math.cos(f*.08+i),math.cos(f*.11+i)]))

    for o,p,i,h,n in OP:
        if not BK: a=ss(f,10+6*i,60+6*i); k=1.
        elif n: a=ss(f,36+3*(i-14),70+3*(i-14)); k=1-ss(f,196+2*(i-14),216+2*(i-14))
        else: a=1.; k=1-ss(f,60+2*i,78+2*i)+ss(f,206+2*i,226+2*i)
        s0=p+A_([(1.7 if p[0]>0 else -1.7),-1.0,-1.0]); put(o,W(s0*(1-a)+p*a)+.02*A_([math.sin(f*.06+i),0,math.cos(f*.05+i)]),h+f*.012,s=max(min(k,ss(a,0,.15)),.01),hide=k<.02 or a<=0)