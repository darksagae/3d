# inside one mitochondrion: protons (pale) wait in the folds, turning proteins make ATP (gold); oxygen ends, the wheels stop; calcium comes, a pore opens, the protons are lost and it swells. 0..240
r=R3(6); view=std((.6,-14.4,1.4),(0,0,.1),fs=2.2); HZ,WX=3.35,2.05
def rr(n,hx,hz,p=2.6): a=np.linspace(0,2*np.pi,n,endpoint=False); c,s=np.cos(a),np.sin(a); return np.column_stack([hx*np.sign(c)*np.abs(c)**(2/p),hz*np.sign(s)*np.abs(s)**(2/p)])
# inner membrane: down the right side and up the left side with folds going across
fz=[(1,2.15,2.35),(-1,1.45,2.45),(1,.75,2.55),(-1,.05,2.6),(1,-.65,2.55),(-1,-1.35,2.45),(1,-2.05,2.2)]
def inner(k=1.,sw=0.):   # k: depth of the folds
    ix,iz=(WX-.24)*(1+.10*sw),(HZ-.24)*(1+.02*sw); edge=lambda z:ix*(1-min(1,abs(z)/iz)**3.2)**(1/2.6)
    pts=[]; R_=[f for f in fz if f[0]>0]; L_=[f for f in fz if f[0]<0][::-1]; h=.17
    def side(sd,fs,zs):
        q=[]; z=zs[0]; 
        for _,zc,d in fs:
            a,b=(zc+h,zc-h) if zs[0]>zs[1] else (zc-h,zc+h); 
            for zz in np.linspace(z,a,10)[:-1]: q.append((sd*edge(zz),zz))
            for u in np.linspace(0,1,16): q.append((sd*(edge(a)-d*k*u),a+.05*math.sin(u*7+zc)*k*u))
            for u in np.linspace(0,1,16)[::-1]: q.append((sd*(edge(b)-d*k*u),b+.05*math.sin(u*7+zc)*k*u))
            z=b
        for zz in np.linspace(z,zs[1],10): q.append((sd*edge(zz),zz))
        return q
    P=A_(side(1,R_,(iz*.97,-iz*.97))+side(-1,L_,(-iz*.97,iz*.97))); K=np.ones(7)/7; E_=np.vstack([P[-3:],P,P[:3]]); P=np.column_stack([np.convolve(E_[:,i],K,'valid') for i in (0,1)]); Q=np.vstack([P,P[:1]]); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))]; t=np.linspace(0,d[-1],901); return np.column_stack([np.interp(t,d,Q[:,i]) for i in (0,1)])
om=F_('om',(.74,.30,.14),bump=.3,nscale=5,coat=.35); im=F_('im',(.88,.52,.26),bump=.25,nscale=6,coat=.4); mx=F_('mx',(.42,.16,.10),bump=.35,rough=.7,coat=.05)
OUT_=np.vstack([rr(300,WX,HZ),rr(300,WX,HZ)[:1]]); Yd=np.linspace(-.35,1.7,14)
def sheet(P): return np.stack([np.repeat(P[:,0][:,None],14,1),np.repeat(Yd[None],len(P),0),np.repeat(P[:,1][:,None],14,1)],-1).reshape(-1,3)
SO=obj(sheet(OUT_),grid(301,14),om); SI=obj(sheet(inner()),grid(901,14),im); hv=np.linspace(0,1,20); BK=rr(301,WX*.99,HZ*.99); obj(np.concatenate([np.column_stack([BK[:,0]*h,np.full(301,1.7+.35*(1-h)),BK[:,1]*h]) for h in hv]),grid(20,301),mx)
RO=tubed(np.column_stack([OUT_[:,0],0*OUT_[:,0]-.35,OUT_[:,1]]),.085,om,10); RO=inst(RO); RI_=[None]
# turning proteins on the folds
hd=beads([[.115*math.cos(a),.115*math.sin(a),.26] for a in np.arange(6)*np.pi/3]+[[0,0,.27]],[.082,.095]*3+[.08],F_('f1',(.40,.58,.76),bump=.15,coat=.45),l=2); hd2=beads([[.115*math.cos(a),.115*math.sin(a),.262] for a in (0,)],[.088],glow('mark',(1.,.75,.2),.6),l=2); st=tubed([[0,0,0],[0,0,.12],[0,0,.24]],.036,F_('f0',(.52,.42,.72),coat=.4),8); rot_=beads([[.07*math.cos(a),.07*math.sin(a),0] for a in np.arange(8)*np.pi/4],[.045]*8,F_('f0'),l=2)
PI=inner(); Tn=np.gradient(PI,axis=0); Tn/=np.linalg.norm(Tn,axis=1)[:,None]; NI=np.column_stack([Tn[:,1],-Tn[:,0]]); NI*=np.sign((NI*(A_([0,0])-PI)).sum(1)[:,None]*0+1)
# matrix side = the side with more free room: test both
from matplotlib.path import Path as MP
_p=MP(PI); s_=np.where(_p.contains_points(PI+NI*.05),1,-1); NI=NI*s_[:,None]
SY=[]
for i in range(20,890,31):
    if abs(PI[i,1])<2.85: e=empty(); SY.append((i,e,inst(hd,par=e),inst(hd2,par=e),inst(st,par=e),inst(rot_,par=e),r.uniform()))
pr=ball(glow('pro',(.95,.92,.80),.5),2); PO=[]
while len(PO)<230:
    i=r.integers(0,900); p=PI[i]-NI[i]*r.uniform(.07,.15); 
    if not _p.contains_points([p])[0]: PO.append((inst(pr),i,r.uniform(.07,.14),r.uniform(-.40,-.30),r.uniform(0,6),r.uniform(),r.normal(0,1,2)))
atp=ball(glow('atp',(1.,.78,.20),1.3),2); AT=[(inst(atp),j%len(SY),r.uniform(),r.normal(0,1,2)) for j in range(110)]; ox=O2(.10); OX=[(inst(ox),r.uniform(0,2*np.pi),r.uniform(),r.uniform(0,6,3)) for _ in range(40)]; ca=ball(glow('ca',(.25,.85,.80),1.1),2); CA=[(inst(ca),r.uniform(0,2*np.pi),r.uniform(),r.uniform(.1,.85)) for _ in range(100)]
por=beads([[.24*math.cos(a),0,.24*math.sin(a)] for a in np.arange(9)*2*np.pi/9],.105,F_('mptp',(.72,.14,.20),bump=.2,coat=.5),l=3); CB=[]; PT=[(inst(por),a) for a in (.10,2.75,4.3)]
for i in range(150): inst(blob(F_('cy%d'%(i%3),((.40,.28,.32),(.32,.28,.38),(.42,.34,.28))[i%3],bump=.2),6,.24,i%9,l=2) if i<9 else CB[i%9],(r.uniform(-5,5),r.uniform(2.0,5.0),r.uniform(-7,7)),r.uniform(0,6,3)) if i>=9 else CB.append(blob(F_('cy%d'%(i%3),((.40,.28,.32),(.32,.28,.38),(.42,.34,.28))[i%3],bump=.2),6,.24,i,l=2))
def frame(f):
    en=1-ss(f,72,126); T=np.sum([1-ss(q,72,126) for q in range(int(f))])+.0; op=ss(f,176,196); sw=ss(f,188,238); P=inner(1-.42*sw,sw); setv(SI,sheet(P)); O=OUT_*A_([1+.10*sw,1+.02*sw]); setv(SO,sheet(O)); RO.scale=(1+.10*sw,1,1+.02*sw)
    if RI_[0]: bpy.data.objects.remove(RI_[0])
    RI_[0]=tube(np.column_stack([P[:,0],0*P[:,0]-.35,P[:,1]]),.058,im,8); Tg=np.gradient(P,axis=0); Tg/=np.linalg.norm(Tg,axis=1)[:,None]; N=np.column_stack([Tg[:,1],-Tg[:,0]])*s_[:,None]
    for i,e,h,h2,s1,r1,u in SY: a=-math.atan2(N[i,1],N[i,0])+math.pi/2; put(e,(P[i,0]+N[i,0]*.05,-.40,P[i,1]+N[i,1]*.05),(0,a,0)); [put(o,None,(0,0,T*.21+u*6)) for o in (h,h2,r1)]
    for o,i,d,y,ph,u,w in PO:
        out=ss(f,184+34*u,206+34*u); p=P[i]-N[i]*(d+.02*math.sin(f*.15+ph)); q=P[i]+N[i]*(.15+.4*u)+w*.25; g=p+(q-p)*out if f>184 else p; pas=(f/50.+u)%1; put(o,(g[0],y,g[1]),s=.048*(.45+.55*(en if f<176 else 1-.0) if False else 1)*(1-.0*out))
    for o,j,u,w in AT:
        i=SY[j][0]; k=(T/44.+u)%1; b=N[i]*(.42+.9*k)+w*.16*k; q=P[i]+b; put(o,(q[0],-.5-.25*k,q[1]),s=.060*min(1,8*k,4*(1-k))*en+1e-3,hide=en<=.02)
    for o,a,u,rt in OX: k=(f/70.+u)%1; al=1-ss(f,40+26*u,62+26*u); R0=1.95-1.3*k; put(o,(1.75*R0*math.cos(a)*.8,-.62,2.0*R0*math.sin(a)*.95),rt+f*.04,s=min(1,8*k,4*(1-k))*al+1e-3,hide=al<=0)
    for o,a,u,v in CA: k=ss(f,128+46*u,164+46*u); R0=(1.75+.5*u)*(1-k)+(.15+.8*v)*k; put(o,(WX*1.05*R0*math.cos(a),-.58,HZ*.9*R0*math.sin(a)+.04*math.sin(f*.1+u*9)),s=.052*min(1,k*8)+1e-3,hide=k<=0)
    for o,a in PT: c=A_([math.cos(a),math.sin(a)]); q=OUT_[np.argmin(((OUT_/A_([WX,HZ])-c)**2).sum(1))]*A_([1+.10*sw,1+.02*sw]); put(o,(q[0],-.46,q[1]),(0,f*.01,0),s=max(1e-3,op*(1+.35*sw)),hide=op<=0)
