# one fibre, opened. Signal jumps gap to gap. Rods dock (24-62), are taken in (62-98), divide (100-130); macrophages come (128-160), nitric oxide (158-200), myelin comes apart (164-212), axon breaks and the signal is gone (208-232)
exec(open(HERE+'/lib.py').read()); r=R3(7); N_=2.35; GA=.17
axm=F_('axn',(.42,.50,.74),bump=.2,nscale=6,coat=.35); my=[F_('my0',(.93,.83,.60),rough=.35,bump=.15,nscale=10,mottled=.12,coat=.4),F_('my1',(.80,.60,.36),rough=.35,bump=.15,nscale=10,mottled=.12,coat=.4)]
OPEN=1.02; NS=8; R0,R1=.50,1.12
def shell(k,z0,z1,zc0,zc1,m,n=40,na=46):   # layer k between heights; the layers end one after another near the gap
    ri=R0+(R1-R0)*k/NS; ro=ri+(R1-R0)/NS*.94; a=np.linspace(-np.pi/2+OPEN+.05*k/NS,1.5*np.pi-OPEN-.05*k/NS,na); z=np.linspace(max(z0,zc0+.045*(NS-1-k)*-1+.40-.045*k*0),min(z1,zc1-.40),n) if False else np.linspace(z0,z1,n)
    def rr(R,z): e=np.minimum(z-zc0,zc1-z); t=np.clip((e-.03)/.55,0,1); return .47+(R-.47)*(np.sin(t*np.pi/2)**.55)
    pr=[(ri,z),(ro,z[::-1])]; Z=np.r_[z,z[::-1],z[:1]]; R=np.r_[rr(ri,z),rr(ro,z[::-1]),rr(ri,z[:1])]; A,I=np.meshgrid(a,np.arange(len(Z)),indexing='ij'); V=np.stack([R[I]*np.cos(A),R[I]*np.sin(A),Z[I]],-1); F=grid(na,len(Z)); V=V.reshape(-1,3); L=len(Z)
    caps=[]; 
    for j,fl in ((0,1),(na-1,0)): q=[[j*L+i,j*L+i+1,j*L+2*n-2-i,j*L+2*n-1-i] for i in range(n-1)]; caps+=[f[::-1] if fl else f for f in q]
    c=A_([0,0,(z0+z1)/2]); return data(V-c,np.vstack([F,A_(caps)]),m),c
CH=[]; CUT=[-N_+GA/2,-1.25,0.05,1.2,N_-GA/2]
for k in range(NS):
    for j in range(4): me,c=shell(k,CUT[j],CUT[j+1],CUT[0],CUT[4],my[k%2]); CH.append((inst(me,c),c,k,j,r.uniform(0,1),r.normal(0,1,3)))
    for z0,z1 in ((N_+GA/2,8.),(-8.,-N_-GA/2)): me,c=shell(k,z0,z1,z0 if z0>0 else -20,z1 if z1<0 else 20,my[k%2]); inst(me,c)
AXS=[inst(tubedr(np.column_stack([.03*np.sin(z*1.3),0*z,z]),.36+.02*np.sin(z*2.1),axm,24)) for z in (np.linspace(-8,-.32,60),np.linspace(-.32,8,60))]; knob=ball(axm,4,(.36,.36,.30),b=.10,fr=3); KN=[inst(knob,(0,0,-.32)) for _ in (0,1)]
mt=F_('mtb',(.62,.70,.90)); 
# Schwann cell: clear outer sleeve, nucleus, and the pocket that takes the germs in
cyc_=see('scw',(.86,.56,.62),.20); a=np.linspace(-np.pi/2+OPEN+.10,1.5*np.pi-OPEN-.10,60); z=np.linspace(-N_+.10,N_-.10,70); A,Z=np.meshgrid(a,z,indexing='ij'); e=np.minimum(z+N_-.1,N_-.1-z).clip(0); prof=.52+.68*np.sin(np.clip(e/.6,0,1)*np.pi/2)**.55
def bul(A,Z): return .52*np.exp(-((A-np.pi*.98)/.42)**2-((Z-.75)/.75)**2)+.62*np.exp(-((A+.18)/.44)**2-((Z+.35)/.95)**2)
RR=prof[None,:]+bul(A,Z)*(prof[None,:]>.9); SCV=np.stack([RR*np.cos(A),RR*np.sin(A),Z],-1).reshape(-1,3); SC_=obj(SCV,grid(60,70),cyc_); PIN=[]; SNU=inst(ball(F_('snu',(.34,.14,.32),bump=.35),4,(.24,.26,.52),b=.05),(-1.40,-.08,.75))
lam=tubed([[0,0,0],[0,0,.10],[0,0,.17]],.013,F_('lam',(.88,.70,.22)),5); lx=ball(F_('lam'),2,(.035,)*3)
for i in r.choice(len(SCV),230,replace=False):
    p=SCV[i]; n=A_([p[0],p[1],0]); n/=np.linalg.norm(n); q=Vector(n).to_track_quat('Z','Y').to_euler(); PIN+=[(inst(lam,p,q),r.uniform()),(inst(lx,p+n*.18),r.uniform())]
def germ():
    e=empty(); L,R=.40,.082; inst(lep(L,R,.03),par=e); kn=ball(F_('pgl',(.30,.66,.36),coat=.4),1,(.022,)*3)
    for _ in range(70): x=r.uniform(-L*.95,L*.95); a=r.uniform(0,6.28); inst(kn,(x,(R+.012)*math.cos(a),(R+.012)*math.sin(a)),par=e)
    return e
POS=[(1.46,-.36,.10),(1.50,-.36,-.42),(1.42,-.40,-.92),(1.34,-.52,.36),(1.62,-.30,-.16),(1.30,-.60,-.20),(1.36,-.56,-.66),(1.60,-.28,-.66),(1.24,-.62,-1.12)]; ROT=[(0,1.35,0),(0,1.70,.1),(0,1.45,-.1),(0,1.2,.2),(0,1.6,0),(0,1.4,.2),(0,1.75,0),(0,1.5,.1),(0,1.3,0)]; DK=[(2.05,-.30,.20),(2.10,-.28,-.42),(1.98,-.32,-1.0)]
GR=[germ() for _ in range(9)]; no=ball(glow('no',(.95,.30,.16),1.6),2,(.045,)*3); nb=data(np.vstack([ico(2)[0]*.042+[-.034,0,0],ico(2)[0]*.05+[.034,0,0]]),np.vstack([ico(2)[1],ico(2)[1]+len(ico(2)[0])]),glow('no',(.95,.30,.16),1.6))
MC=[macrophage(.92,3),macrophage(.80,9)]; MG=[inst(lep(.16,.04,.02),(x,-.46,z),(0,a,0),par=c.e) for c in MC for x,z,a in ((-.1,.35,.3),(.25,.1,1.2),(.1,-.35,.8))]; MT=[(A_([2.02,-.55,1.55]),A_([5.5,-1.8,3.2])),(A_([2.0,-.55,-1.95]),A_([5.6,-1.6,-3.8]))]
NO=[(inst(nb),r.uniform(),k%2,r.normal(0,1,3),r.uniform(-1.1,1.1)) for k in range(80)]
sg=glow('sigr',(1.,.88,.45),3.); ring=ball(sg,3,(.42,.42,.11)); st=ball(sg,3,(.16,.10,.34)); SG=[inst(ring) for _ in range(2)]; SS=[inst(st) for _ in range(2)]; debris=ball(my[0],2,(1,.8,.7),b=.15); DB=[(inst(debris),r.uniform(-1.9,1.9),r.normal(0,1,3),r.uniform(),r.uniform(.04,.10)) for _ in range(60)]
collagen(26,(-6,6),(2.2,3.6),(-7,7),3); view=std((2.4,-12.6,1.6),(.42,0,-.45),fs=3.)
def frame(f):
    v=1-.55*ss(f,168,206); al=1 if f<210 else 0; ph=((f if f<=168 else 168+(f-168)*.72)/30.)%1; amp=(1-.55*ss(f,168,208))*(1-ss(f,204,214))
    for o,z,t in zip(SG,(-N_,N_),(.30,.62)): b=math.exp(-((ph-t)/.055)**2)*amp; put(o,(0,0,z),s=(1+.25*b,1+.25*b,max(b,1e-3)),hide=b<.05)
    zz=-7+15*ph; 
    for o,d in zip(SS,(0,-.0)): b=amp*math.sin(math.pi*ph); put(o,(.03*math.sin(zz*1.3),-.335,zz),s=max(b,1e-3),hide=b<.05 or d!=0 or o is SS[1])
    for k,e in enumerate(GR):
        t0=(20,28,36)[k] if k<3 else 0
        if k<3: u,w=ss(f,t0,t0+32),ss(f,66+5*k,96+4*k); p=(A_([6.,-1.2,DK[k][2]*2.4])*(1-u)+A_(DK[k])*u)*(1-w)+A_(POS[k])*w; rt=A_([f*.05*(1-u),1.55+2.2*(1-u),.6*(1-u)])*(1-w)+A_(ROT[k])*w; put(e,p,rt); e.scale=(1,)*3
        else: j=(k-3)%3; b=ss(f,102+4*(k-3),122+4*(k-3)); p=A_(POS[j])*(1-b)+A_(POS[k])*b; put(e,p,A_(ROT[j])*(1-b)+A_(ROT[k])*b,s=max(.3+.7*b,1e-3)); 
        hide(e,k>=3 and b<=0)
    for c,(p,q),t0 in zip(MC,MT,(126,136)): u=ss(f,t0,t0+36); c.at(q*(1-u)+p*u+A_([0,0,.03*math.sin(f*.3)]),(.05*math.sin(f*.2),.1*math.sin(f*.13),0)); hide(c.e,u<=0)
    for o,u,k,d,z1 in NO: g=(f-158-52*u)/26.; q=float(np.clip(g,0,1)); s0=MT[k][0]+A_([-.72,-.25,.0]); e_=A_([.35+.4*abs(d[0])*.4,-.75,z1*.9+ (1.0 if k==0 else -1.0)*.35]); put(o,s0*(1-q)+e_*q+d*.10*math.sin(math.pi*q),(d*3+f*.1),hide=not 0<g<1)
    for o,c,k,j,q,d in CH:
        t0=164+3.2*(NS-1-k)+8*q; u=float(np.clip((f-t0)/30.,0,1)); u=u*u*(3-2*u); keep=1. if (k<2 and j in(0,3)) else 0.; u*=1-keep; out=A_([.35+.5*abs(d[0]),-.5-.3*q,.25*d[2]])*(1 if j%2 else -1)**0; side=1 if (j+k)%2 else -1; put(o,c+A_([side*(.55+.5*q),-.55*q,.30*d[2]])*u,A_([.5*d[0],.4*d[1],.35*d[2]])*u,s=max(1-.93*u,1e-3),hide=u>.985)
    for o,z,d,q,s in DB: g=(f-172-26*q)/26.; t=float(np.clip(g,0,1)); k=0 if z>0 else 1; p0=A_([.8*np.sign(d[0]),-.55-.3*abs(d[1]),z]); tg=MT[k][0]+A_([-.55+.25*d[0]*.5,-.42,.25*d[2]]); w=ss(f,200+14*q,236); put(o,p0*(1-w)+tg*w+d*.12*t,d*3,s=s*t+1e-4,hide=t<=0)
    SC_.hide_render=f>222; cyc_.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=.20*(1-ss(f,186,222))
    for o,q in PIN: g=1-ss(f,176+22*q,190+24*q); o.scale=(max(g,1e-3),)*3; o.hide_render=g<.01
    g=1-ss(f,196,226); SNU.scale=(max(g,1e-3),)*3; SNU.hide_render=g<.01
    if f>150: setv(SC_,SCV*(1+.05*ss(f,150,206)*nz(SCV,3,4)[:,None]))
    b=ss(f,208,234); AXS[0].location=(-.10*b,0,-.62*b); AXS[1].location=(.12*b,0,.55*b); [put(o,(.12*b*s_,0,-.32+(.55 if s_>0 else -.62)*b),hide=b<=0) for o,s_ in zip(KN,(1,-1))]
