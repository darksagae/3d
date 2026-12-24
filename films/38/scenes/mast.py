# a mast cell in the airway wall, under the lining. 0..119 loop: it rests, armed with IgE. 120..240: mite protein slips in, ties two antibodies, the cell empties its granules, the muscle strip below tightens
exec(open(HERE+'/lib.py').read()); r=R3(7); CC=A_([-.1,0,.55]); R=1.72
# lining above: one row of cells, painted section with cilia; muscle strip below
def col(x,z,d):
    n=nz(np.column_stack([x,z]),4,3); c=np.tile(A_([.90,.56,.48]),(len(x),1))*(1+.06*n)[:,None]; a=x/.86+.12*np.sin(z*1.3); k=np.abs((a%1)-.5); c=paint(c,k>.462,(.58,.24,.24)); i=np.floor(a); c=paint(c,((k/.27)**2+((d-1.35-.18*np.sin(i*2.1))/.36)**2)<1,(.38,.15,.36)); return c
sec=section((-6.5,6.5),lambda x,y:5.35+.05*np.sin(x*7.3),3.35,col,topcol=(.9,.6,.5),nx=1000,nz_=330)
X=np.linspace(-6.5,6.5,200); bm=F_('bm',(.92,.78,.60),bump=.3); tube(np.column_stack([X,0*X-1.3,3.32+.05*np.sin(X*2)]),.055,bm,8)
ms=F_('mus',(.70,.14,.12),bump=.45,nscale=8,mottled=.25,coat=.3); mn=F_('musn',(.36,.10,.24)); MU=[]
for j in range(3):
    for i in range(6):
        t=np.linspace(-1,1,60); P=np.column_stack([t*1.75,0*t,0*t]); MU.append((inst(tubedr(P,.30*np.clip(1-np.abs(t)**2.2,.0015,1)**.8,ms,16)),-5.6+i*2.35+(j%2)*1.15,-.6+.35*j,-2.55-.52*j,i))
bk=obj(A_([[-12,6,-14],[12,6,-14],[12,6,14],[-12,6,14]],float),A_([[0,1,2,3]]),F_('bk',(.40,.15,.14),bump=.6,nscale=1.2,mottled=.4,coat=0,rough=.9)); collagen(34,(-7,7),(1.8,4.5),(-1.9,3.2),4,r=(.02,.05),col=(.80,.56,.48))
C=mastcell(R,5,n=150); C.at(CC)
# IgE: small Y shapes on the rim, arms outwards
ig=F_('ige',(.30,.52,.86),bump=.2,coat=.4); IG=beads([[0,0,0],[0,0,.13],[0,0,.25],[-.09,0,.35],[-.17,0,.44],[.09,0,.35],[.17,0,.44]],[.050,.05,.055,.055,.065,.055,.065],ig,l=2); bd=C.bd; NI=22; IP=[]
for k in range(NI):
    a=2*np.pi*(k+.5)/NI+.09*math.sin(k*5); b=bd[int(a/2/np.pi*219)]; p=A_([b[0],0,b[2]]); d=p/np.linalg.norm(p); IP.append((inst(IG,CC+A_([0,-.62,0])+p*1.0,(0,math.atan2(d[0],d[2]),0),1.25),p,d,a))
# mite protein: knobbly, orange
al=F_('mite',(.96,.58,.10),bump=.4,nscale=9,coat=.3); q=ico(1)[0]; am=beads(np.vstack([[0,0,0]],)*1. if 0 else np.vstack([[[0,0,0]],q[::6]*.15]),[.15]+[.07]*len(q[::6]),al,l=2)
pair=[(5,6),(3,4),(7,8),(1,2),(10,9),(12,13)]; AL=[]
for j,(a,b) in enumerate(pair): d=(IP[a][2]+IP[b][2]); d/=np.linalg.norm(d); tgt=CC+A_([0,-.62,0])+(IP[a][1]+IP[b][1])/2+d*.60; AL.append((inst(am),tgt,122+j*4,154+j*4,A_([(-3.6,-1.3,-3.0,1.4,-4.0,3.4)[j],-1.6,6.6+.3*j])))
EX=[(inst(am),r.uniform(-4,4),6.4+r.uniform(0,2),r.uniform(0,6,3)) for _ in range(0)]
hm=ball(glow('hist',(.62,.16,.72),.35),2,(.062,)*3); lm=ball(glow('leuk',(.98,.86,.26),.4),2,(.050,.050,.085)); HS=[]
for i,g in enumerate(C.G): 
    p=g[1]; a=math.atan2(p[2],p[0]); 
    for k in range(3 if i%2 else 2): HS.append((inst(hm),i,a+r.normal(0,.10),r.uniform(.8,3.6),r.normal(0,1,3)))
LK=[(inst(lm),r.uniform(0,2*np.pi),r.uniform(172,205),r.uniform(1.2,4.2),r.normal(0,1,3)) for _ in range(70)]; t0=[168+34*g[3]-10*np.linalg.norm(A_(g[1])[[0,2]])/R for g in C.G]
view=std((.5,-12.6,1.6),(0,0,.35),fs=30)
def frame(f):
    cy=2*np.pi*f/60.; tw=ss(f,150,172); ct=ss(f,186,232)
    C.at(CC,(0,0,.02*math.sin(cy/2)),1+.010*math.sin(cy)+.03*tw*(1-ss(f,185,230)))
    for o,p,d,a in IP: o.rotation_euler=(0,math.atan2(d[0],d[2])+.10*math.sin(cy+a*3)*(1-tw),0)
    for j,(a,b) in enumerate(pair):
        k=ss(f,AL[j][3]-14,AL[j][3])
        for m,s in ((a,1),(b,-1)): o,p,d,an=IP[m]; o2=IP[b if m==a else a]; mid=(d+o2[2])/2; o.rotation_euler=(0,(math.atan2(d[0],d[2])+.10*math.sin(cy+an*3)*(1-tw))*(1-.0)+k*.30*(1 if (d[0]*o2[2][2]-d[2]*o2[2][0])<0 else -1),0)
    for o,tg,a,b,st in AL:
        u=ss(f,a-40+20,b); g=A_([(st[0]*.3+tg[0]*.7),-1.75,3.4]); p=(1-u)**2*st+2*u*(1-u)*g+u*u*tg; put(o,p,(f*.03*(1-u)+st[0],f*.02*(1-u),0),hide=f<a-20)
    for i,(o,p,s,u) in enumerate(C.G):
        k=ss(f,t0[i],t0[i]+14); d=A_([p[0],0,p[2]]); n=np.linalg.norm(d)+1e-6; an=math.atan2(p[2],p[0]); b=bd[int((an%(2*np.pi))/2/np.pi*219)]; e=A_([b[0],p[1],b[2]])*.97; e[1]=p[1]-.02; q_=A_(p)*(1-k)+e*k; put(o,q_,s=max(s*(1-ss(f,t0[i]+11,t0[i]+17)),1e-3))
    for o,i,a,D,v in HS:
        k=(f-t0[i]-12)/46.; b=bd[int((a%(2*np.pi))/2/np.pi*219)]; s=1-math.exp(-2.1*max(k,0)); p=CC+A_([b[0],-.62,b[2]])*1.0+A_([math.cos(a)*D*s*1.25,-.45*s+.25*v[1]*s,math.sin(a)*D*s])+v*A_([.25,.1,.25])*s+A_([0,0,-.5*max(k,0)]); put(o,p,s=min(1,max(k*6,1e-3)),hide=k<=0)
    for o,a,t1,D,v in LK: k=(f-t1)/50.; b=bd[int(a/2/np.pi*219)]; s=1-math.exp(-2*max(k,0)); put(o,CC+A_([b[0],-.62,b[2]])+A_([math.cos(a)*D*s,-.4*s,math.sin(a)*D*s-.6*max(k,0)])+v*.15*s,v*3,s=min(1,max(k*6,1e-3)),hide=k<=0)
    for o,x,y,z,i in MU: c=.30*ct; put(o,(x*(1-.10*ct),y,z+.05*ct),s=(1-c,1+.42*ct,1+.42*ct))
