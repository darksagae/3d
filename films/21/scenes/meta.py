# airway lining: columnar cells with beating hairs; smoke comes; they are lost and tough flat cells take their place; the mucus stays. 0..240
r=R3(8); view=std((1.4,-13.8,2.6),(0,0,.25),fs=2.2); ZF=-1.55; fl=lambda x:ZF+.05*np.sin(1.3*x); collagen(130,(-8,8),(-.7,4.5),(-6.8,ZF-.30),4); bm=F_('bmz',(.95,.80,.62),rough=.35,coat=.4); X=np.linspace(-7,7,80); tube(np.column_stack([X,-.95+0*X,fl(X)-.06]),.07,bm,10)
m1=F_('cm',(.70,.38,.36),bump=.35); c1=F_('cc',(.90,.68,.62),rough=.55,coat=.1); nk=F_('cn',(.38,.15,.40),bump=.35); g1=F_('gob',(.58,.72,.62),bump=.3,coat=.4); m2=F_('sm',(.62,.40,.30),bump=.4); c2=F_('sc',(.86,.68,.54),rough=.6,coat=.08); mb=F_('bm_',(.56,.28,.34),bump=.35); cb=F_('bc_',(.74,.50,.54),rough=.55,coat=.1)
CO=[]; w=.86
for j,(yo,l) in enumerate(((0,5),(1.25,3))):
    for i in range(-6,7):
        gob=(i%4==1) and j==0; c=Cell(1.,10+i+j*20,mem=m1,cyt=c1,nucm=nk,nuc=((0,-.45+.10*(i%3),.42,.20,0),),gran=((g1,26,.09,.15),) if gob else (),l=l,rough=.035,cut=-.40 if j==0 else -.99,squash=(.47,.55,1.42)); CO.append((c,i*w+(j%2)*.43,yo,gob,r.uniform(),i,j))
ci=F_('cil',(.96,.84,.76),coat=.3); t=np.linspace(0,1,9); CM=[]
for q in range(20): b=.62*math.sin(2*math.pi*q/20.)-.12; bb=.9*math.sin(2*math.pi*q/20.-.9); CM.append(tubed(np.column_stack([.40*(b*t+.45*(bb-b)*t**2)*1.0,0*t,.60*t*(1-.10*abs(b))]),.017*np.ones(1)[0],ci,5))
CI=[(inst(CM[0]),k,dx,dy) for k,(c,x,yo,gob,u,i,j) in enumerate(CO) if not gob for dx in np.linspace(-.36,.36,8) for dy in ((-.34,-.05,.25) if j==0 else (-.2,))]
BA=[(Cell(.34,60+i,mem=mb,cyt=cb,nucm=nk,nuc=((0,0,.58,.55,i),),l=4,rough=.05),i*.86+.43) for i in range(-6,6)]
SQ=[(Cell(1.,90+i+row*12,mem=m2,cyt=c2,nucm=nk,nuc=((0,0,.20 if row>1 else .30,.36,0),),l=4,rough=.04,cut=-.45),row,i*(1.0+.12*row)+(row%2)*.5,r.uniform()) for row in range(5) for i in range(-5,6)]
smk=[(inst(ball(F_('soot',(.34,.33,.35),rough=.9,bump=.8,coat=0),2,b=.3,fr=4,seed=i%4)),r.uniform(-4,4),r.uniform(),r.uniform(.04,.10),r.uniform(-1.,1.6),r.uniform(0,6,3)) for i in range(120)]
MU=obj(np.zeros((160*30,3)),grid(160,30)[:,::-1],see('muc',(.78,.80,.50),.62,rough=.08,coat=1.)); MX=np.linspace(-6,6,160); MY=np.linspace(-1.0,3.5,30); Mx,My=np.meshgrid(MX,MY,indexing='ij'); MF_=obj(np.zeros((160*12,3)),grid(160,12),see('muc',(.78,.80,.50),.62)); Uq=np.linspace(0,1,12)
def frame(f):
    lose=lambda u,x:ss(f,84+46*u+4*abs(x),112+46*u+4*abs(x)); H=1.42*2; top={}
    for k,(c,x,yo,gob,u,i,j) in enumerate(CO):
        d=lose(u,x); sh=1-.55*d; z=fl(x)+1.42*sh+.05+.9*d*0; c.at((x,-.45+yo,z+1.0*d**2),(0,.25*d*(1 if u>.5 else -1),0)); c.e.scale=(max(1e-3,1-.55*d**1.5),1,sh); hide(c.e,d>=.97); top[k]=(x,yo,z+1.0*d**2+1.40*sh,d)
    for o,k,dx,dy in CI:
        x,yo,z,d=top[k]; slow=ss(f,52,96); T=sum(1-.92*ss(q,52,96) for q in range(int(f))) if 'T' not in frame.__dict__ or frame.f!=f else frame.T; frame.T=T; frame.f=f; o.data=CM[int(round(T*1.0+(x+dx)*3.4+dy*2))%20]; ls=ss(f,70+30*((k*7919%11)/11.),100+30*((k*7919%11)/11.)); put(o,(x+dx,-.45+yo+dy,z-.06-.10*(dx/.40)**2),s=max(1e-3,1-ls),hide=ls>=.98 or d>.9)
    for c,x in BA: c.at((x,-.62,fl(x)+.30)); hide(c.e,ss(f,130,150)>=1)
    lift=0
    for c,row,x,u in SQ:
        t0=100+11*row+22*u+2.5*abs(x); g=ss(f,t0,t0+30); hz=(.33,.27,.21,.16,.12)[row]; wz=(.52,.60,.66,.72,.76)[row]; z=fl(x)+.36+(0,.56,1.02,1.38,1.66)[row]+.03*math.sin(x*3+row); c.at((x,-.50+.10*(row%2),z-.35*(1-g)),(0,.03*math.sin(row*3+x*2),0)); c.e.scale=(max(1e-3,wz*g),.55,max(1e-3,hz*1.22*g)); hide(c.e,g<=.01)
    sm_=ss(f,34,70)
    for o,x,u,s,y,rt in smk: k=((f-30)/84.+u); on=ss(f,30+20*u,40+20*u); q=k%1; xx=(x+q*1.6+4.4)%8.8-4.4; gz=(1.80+H-.35)*1.0; land=fl(xx)+(3.35 if f<110 else 3.35-1.22*ss(f,110,170)); put(o,(xx+.15*math.sin(f*.05+rt[0]),y,land+3.2*(1-q)**1.4),rt+f*.02,s=s*on*min(1,8*q,6*(1-q))+1e-3,hide=on<=0)
    h0=3.42-1.27*ss(f,104,172); th=.10+.42*ss(f,120,238); W=h0+.03*np.sin(Mx*1.4+My)+th*(1+.35*np.sin(Mx*1.9+1.2*np.sin(My*1.3)+.4))+(0 if f>170 else .06*np.sin(Mx*2.2-f*.18)*(1-ss(f,52,96))); setv(MU,np.column_stack([Mx.ravel(),My.ravel(),(fl(Mx)*0+ZF+W).ravel()])); Tq=(ZF+W)[:,0]; Bq=ZF+h0-.02+.03*np.sin(MX*1.4-1); setv(MF_,np.stack([np.repeat(MX[:,None],12,1),np.full((160,12),-1.0),Bq[:,None]+(Tq-Bq)[:,None]*Uq[None]],-1).reshape(-1,3))
