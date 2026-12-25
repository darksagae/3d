# liver from below and in front, with the gall bladder (0-180): yellow bilirubin streams in, the bile grows dark, small black stones form
exec(open(HERE+'/lib.py').read()); r=R3(15); O=organ('gut'); C0=A_([-34,-125,1088.]); K=1/19.; e=empty(); V,F=O['liv']; obj((V-C0)*K,F,F_('liv',(.44,.13,.085),bump=.22,nscale=1.2,coat=.45)).parent=e
und=lambda x,y:V[np.hypot(V[:,0]-x,V[:,1]-y)<12][:,2].min()
Px=np.linspace(-34,-58,30); Py=np.linspace(-106,-172,30); w=np.linspace(0,1,30); rad=(4.+13.5*sm(w/.62))*np.sqrt(np.clip(1-np.clip((w-.72)/.28,0,1)**2,.0006,1)); zz=np.polyval(np.polyfit(w,[und(a,b) for a,b in zip(Px,Py)],2),w); P=(np.column_stack([Px,Py,zz-rad*.55-2])-C0)*K
gm=see('gbl',(.30,.50,.16),.34,rough=.28,coat=.5); gb=inst(tubedr(P,rad*K,gm,32),par=e)
inst(tubedr(P,rad*K*.90,F_('bil',(.26,.30,.03),rough=.4,bump=.05,coat=.2),32),par=e); inst(tubedr(np.vstack([P[0],P[0]+A_([.12,.25,.05]),P[0]+A_([.30,.6,.0]),P[0]+A_([.5,1.,-.2])]),.11,F_('duc',(.36,.48,.18),bump=.2,coat=.4),14),par=e)
v,fc=ico(2); sb=F_('stn',(.035,.028,.025),rough=.45,bump=.5,nscale=9,coat=.3); SB=[data(v*(1+.28*nz(v,2.2,k))[:,None],fc,sb) for k in range(5)]; ST_=[]
for i in range(30):
    for _ in range(300):
        j=int(r.integers(12,28)); a=r.uniform(-1.3,1.3); t_=P[j+1]-P[j-1]; t_/=np.linalg.norm(t_); b1=A_([0,-.66,-.75]); b1-=t_*(b1@t_); b1/=np.linalg.norm(b1); n=b1*math.cos(a)+np.cross(t_,b1)*math.sin(a); s=r.uniform(.085,.15); p=P[j]+n*(rad[j]*K*.92)
        if all(np.linalg.norm(p-q)>.92*(s+t) for q,t,*_ in [(z_[1],z_[2]) for z_ in ST_]): ST_.append((inst(SB[i%5],par=e),p,s,40+r.uniform(0,85),r.uniform(0,6,3))); break
BI=beads([[-.10,0,.03],[-.035,0,-.03],[.035,0,-.03],[.10,0,.03]],[.05]*4,F_('blr',(.95,.62,.06),rough=.35,coat=.5),l=2); BB=[(inst(BI),A_([-4.6-r.uniform(0,1.5),r.uniform(-4.4,-3.2),r.uniform(0,6.2)]),A_([r.uniform(-2.2,1.6),-1.6,r.uniform(1.8,4.4)]),r.uniform(0,1),r.uniform(0,6,3)) for _ in range(120)]
view=std((.2,-17,1.0),(0,0,.35),fs=30)
def frame(f):
    e.rotation_euler=(-.85,0,.10*math.sin(2*np.pi*f/180)); e.location=(0,0,.55)
    for o,p,s,t0,rt in ST_: k=ss(f,t0,t0+46); put(o,p,rt,s=s*k+1e-3,hide=k<.01)
    for o,a,b,u,ph in BB: h=(f/90.+u)%1; q=a+(b-a)*h+A_([0,0,.35*math.sin(h*5+ph[0])]); put(o,q,ph+f*.05,s=min(1,h*6)*(1-sm((h-.86)/.12))+1e-3)
