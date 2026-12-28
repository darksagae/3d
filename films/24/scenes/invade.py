# invasion: tumour cells let go of each other, cut the basement membrane, crawl between the collagen, and one enters a vessel. 0..240
r=R3(5); view=std((.6,-13.6,1.6),(0,0,.1),fs=2.2); ZF=1.35; collagen(120,(-8,8),(1.4,5),(-6.5,ZF-.35),4); collagen(34,(-8,8),(.2,1.0),(-2.2,ZF-.5),9,r=(.02,.045))
tm=dict(mem=F_('tm',(.46,.26,.48),bump=.45,nscale=5),cyt=F_('tc',(.68,.46,.64),rough=.55,coat=.1),nucm=F_('tn',(.24,.06,.28),bump=.4,nscale=5,mottled=.4)); nm_=dict(mem=F_('em',(.74,.46,.44),bump=.35),cyt=F_('ec',(.88,.66,.62),rough=.55,coat=.1))
fl=lambda x:ZF+.06*np.sin(1.4*x); C=[]
for j in range(5):
    for i in range(-5,6):
        x=i*.98+(j%2)*.49; z=fl(x)+.50+j*.84; bad=abs(x)<2.9-.0*j; c=Cell(.55,10+j*11+i,nuc=((.05*(i%3-1),.05*(j%2),.52 if bad else .36,.50 if bad else .36,i),),l=4,rough=.09 if bad else .05,**(tm if bad else nm_)); C.append((c,A_([x,-.0+.10*((i+j)%2),z]),bad,i,j))
MV={}   # which cells crawl: start time and their way through the gap
rows=[(cc[1][0],k) for k,cc in enumerate(C) if cc[4]==0 and abs(cc[1][0])<2.1]; 
way={0:[(.0,1.0),(-.5,.0),(-1.1,-1.3),(-.9,-2.75)],1:[(.25,1.0),(.7,.05),(1.2,-1.0),(1.0,-1.55)],-1:[(-.3,1.0),(-1.3,.25),(-2.4,-.5)],2:[(.45,1.05),(1.6,.3),(2.5,-.45)]}
sec=[k for k,cc in enumerate(C) if cc[4]==1 and abs(cc[1][0])<1.3]
for x,k in rows:
    i=C[k][3]
    if i in way: MV[k]=(62+{0:0,1:14,-1:26,2:34}[i],way[i])
for n_,k in enumerate(sec[:3]): MV[k]=(112+16*n_,[(.1*(n_-1),1.05),[(-1.35,-.62),(.05,-.45),(1.5,-.5)][n_]])
feet={k:[inst(ball(tm['mem'],3,(.16,.16,.42),b=.08,fr=4,seed=j)) for j in range(3)] for k in MV}
# glue between the cells: E-cadherin pairs
gl=ball(glow('cad',(1.,.78,.30),.7),2,(.5,.5,.5)); GL=[]
for a,(c,p,b,i,j) in enumerate(C):
    for q,(c2,p2,b2,i2,j2) in enumerate(C[a+1:],a+1):
        d=np.linalg.norm((p-p2)[[0,2]])
        if d<1.12:
            for u in (-.14,0,.14): m=(p+p2)/2; t=(p2-p)/d; GL.append((inst(gl),m+A_([-t[2]*u,-.34,t[0]*u]),(b or b2),r.uniform(),a,q))
bm=F_('bmz',(.95,.80,.62),rough=.35,coat=.4); BM=[]; enz=blob(F_('mmp',(.36,.66,.62),bump=.3,coat=.3),7,.16,5,l=2); EN=[(inst(enz),r.uniform(-1.,1.1),r.uniform(-.35,.3),r.uniform(0,6,3),r.uniform()) for _ in range(26)]
XV=np.linspace(-1,1,2); bmx=np.linspace(-7,7,420)
TV=Tube(x=(-8,8),z=-3.35,y=0,n=20,Rc=.26,sp=1.8,q=.8,wall=.12,seed=3); XO=-.9     # opening in the vessel roof
def pathp(w,u):
    w=A_(w,float); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(w,axis=0),axis=1))]; s=u*d[-1]; p=A_([np.interp(s,d,w[:,k]) for k in (0,1)]); q=A_([np.interp(min(s+.12,d[-1]),d,w[:,k]) for k in (0,1)])-A_([np.interp(max(s-.12,0),d,w[:,k]) for k in (0,1)]); return p,q/(np.linalg.norm(q)+1e-9),d[-1]
def frame(f):
    for o in BM: bpy.data.objects.remove(o)
    BM.clear(); lo=ss(f,22,66); op=ss(f,44,92); hw=.95*op; cx=.12
    for sg in (-1,1):
        m=(bmx<cx-hw) if sg<0 else (bmx>cx+hw)
        if op<=0: m=(bmx<=cx) if sg<0 else (bmx>=cx-.04)
        X=bmx[m]; Z=fl(X)-.10; e=np.clip((X-(cx+hw))*sg if sg>0 else (cx-hw-X),0,1); Z=Z-.30*op*np.exp(-e/.18); R=.075*np.clip(.35+e/.25,0,1) if op>0 else .075*np.ones(len(X)); BM.append(inst(tubedr(np.column_stack([X,-.55+0*X,Z]),R,bm,10)))
    for k,(c,p,bad,i,j) in enumerate(C):
        jit=A_([.05*math.sin(f*.07+i*2+j),0,.05*math.cos(f*.06+j*2+i)])*lo*bad; 
        if k in MV:
            t0,w=MV[k]; W=[(p[0],p[2])]+w; u=ss(f,t0,t0+118); q,d,L=pathp(W,u); mvg=math.sin(np.pi*min(1,max(0,(f-t0)/118.)))**.6 if 0<f-t0<118 else 0; sq=1+.38*mvg; a=-math.atan2(d[1],d[0]); pos=A_([q[0],p[1]-.30*ss(f,t0,t0+20),q[1]])+jit*(1-u); 
            if w is way[0] and u>.999: pos[0]+=.045*(f-(t0+118))
            c.at(pos,(0,a*min(1,mvg*2) if mvg>0 else 0,0)); c.e.scale=(sq,1/sq**.5,1/sq**.7)
            for n,h in enumerate(feet[k]): an=math.atan2(d[1],d[0])+(n-1)*.55+.12*math.sin(f*.15+n*2); ln=mvg*(.85+.25*math.sin(f*.12+n*2.1)); dd=A_([math.cos(an),0,math.sin(an)]); put(h,pos+dd*(.42*sq+.18*ln)+A_([0,.08,0]),(0,math.pi/2-an,0),s=(max(1e-3,ln),)*3,hide=ln<=.02)
        else: c.at(p+jit+(A_([-.10*p[0],0,-.95*math.exp(-(p[0]/1.5)**4)])*ss(f,118+10*j,176+10*j) if bad and j>0 else 0))
    for o,p,b,u,a,q in GL: k=1-(ss(f,18+34*u,30+34*u) if b else 0); put(o,p+A_([0,-.0,0]),s=.10*k+1e-3,hide=k<=0)
    for o,x,z,rt,u in EN: k=ss(f,34+20*u,46+20*u)*(1-ss(f,120+30*u,150+30*u)); q=f*.05+u*9; put(o,(cx+(x*.4+.55*x*op)+.12*math.sin(q),-.85,fl(x)-.12+z+.10*math.cos(q*1.2)),rt+f*.04,s=k+1e-3,hide=k<=0)
    TV.set(lambda x:.78+.03*np.sin(x*1.2)+.0*x,f,T=26); hole=.62*ss(f,136,160)*(1-ss(f,186,208))
    if hole>.01:
        for o in (TV.o,TV.i,TV.r[0]): V=np.empty(len(o.data.vertices)*3,np.float32); o.data.vertices.foreach_get('co',V); V=V.reshape(-1,3); up=np.clip((V[:,2]+3.35)/.8,0,1); d=V[:,0]-XO; V[:,0]=XO+np.sign(d)*np.maximum(np.abs(d),hole*up*(np.abs(d)<2)*(1-np.minimum(np.abs(d),2)/2)+np.abs(d)*1.) ; setv(o,V)
