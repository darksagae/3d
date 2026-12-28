# a proximal tubule cut lengthwise, with the capillary that feeds it. 0..59 loop: healthy; 60..95 the blood stops; 90..135 cells lose their brush and swell;
# 130..185 they die, fall off and clump into a muddy brown plug; 185..235 the plug is washed away; 205..250 flat new cells cover the membrane; 250..300 they grow tall
exec(open(HERE+'/lib.py').read()); r=R3(8); W=1.30; HC=1.15; ZT,ZB=2.55,-1.15; NX=9; XS=(np.arange(NX)-4)*W
cm=F_('tcell',(.90,.50,.40),bump=.3,nscale=5,coat=.35); cn=F_('tcelln',(.93,.66,.54),bump=.3,nscale=5,coat=.35); nu=F_('nu',(.34,.12,.30),bump=.3); bm=F_('bmem',(.92,.76,.42),bump=.35,nscale=8); mv=F_('mvl',(.96,.62,.50),bump=.1); mi=F_('mito',(.62,.20,.16),bump=.3)
bx=lambda a,b,c,p=4.: (lambda v:np.sign(v)*np.abs(v)**(2/p)*A_([a,b,c]))(ico(4)[0]); V0=bx(.5*W*.985,.62,.5,5.); BR=np.vstack([0*ico(1)[0]])
# one brush: many small rods as a single mesh, rooted at z=0
def brush():
    V=[];F=[];k=0
    for x in np.arange(-.56,.57,.075):
        for y in (-.52,-.44,-.34,-.2,0,.2): 
            h=.34*(1+.12*math.sin(x*40+y*9)); P=np.column_stack([np.full(5,x),np.full(5,y),np.linspace(-.03,h,5)]); me=tubedr(P,[.030,.030,.030,.029,.012],mv,5); a=np.zeros(len(me.vertices)*3,np.float32); me.vertices.foreach_get('co',a); a=a.reshape(-1,3); f=[tuple(p.vertices) for p in me.polygons]; V.append(a); F+=[[q+k for q in t] for t in f]; k+=len(a)
    return data(np.vstack(V),F,mv)
BM=brush(); body=data(V0,ico(4)[1],cm); bodyn=data(V0*(1+.02*nz(V0,3,2))[:,None],ico(4)[1],cn); nm=ball(nu,3,(.24,.12,.21),b=.05); mm=ball(mi,3,(.055,.05,.17)); CE=[]
for side in (1,-1):   # 1: floor cells (brush up), -1: roof cells
    for i,x in enumerate(XS):
        e=empty(); b=obj(V0.copy(),ico(4)[1],cm); b.parent=e; n=inst(nm,(0,-.56,-.05),par=e); B=inst(BM,par=e); M=[inst(mm,(-.42+.21*k,-.58,-.30),par=e) for k in range(5)]; e2=empty(); b2=inst(bodyn,par=e2); n2=inst(nm,(0,-.56,0),par=e2); B2=inst(BM,par=e2); CE.append((e,b,n,B,M,e2,b2,n2,B2,side,x+.0,r.normal(0,1,3),r.uniform()))
for z in (ZB-.07,ZT+.07): inst(tubedr(np.column_stack([np.linspace(-7,7,80),np.full(80,-.10),z+.02*np.sin(np.linspace(0,30,80))]),.085,bm,10)); inst(data(*(lambda X,Y:(np.column_stack([X.ravel(),Y.ravel(),np.full(X.size,z)]),grid(40,12)))(*np.meshgrid(np.linspace(-7,7,40),np.linspace(-.1,3.2,12),indexing='ij')),bm))
bk=obj(A_([[-12,3.4,-14],[12,3.4,-14],[12,3.4,14],[-12,3.4,14]],float),A_([[0,1,2,3]]),F_('bk',(.44,.17,.15),bump=.6,nscale=1.2,mottled=.4,coat=0,rough=.9)); lum=obj(A_([[-12,1.6,ZB],[12,1.6,ZB],[12,1.6,ZT],[-12,1.6,ZT]],float),A_([[0,1,2,3]]),F_('lum',(.62,.34,.18),bump=.4,nscale=2,rough=.7,coat=.1))
CAP=Tube((-7,7),z=-3.05,y=-.1,wall=.12,n=0); CAP.set(lambda x:.80+0*x); CAP2=Tube((-7,7),z=4.55,y=-.1,wall=.12,n=0); CAP2.set(lambda x:.80+0*x); me=rbcd(.40); NR=9; RB=[(inst(me),i,z,.30*math.sin(i*2.4)) for z in (-3.05,4.55) for i in range(NR)]
gd=ball(glow('gold2',(1.,.50,.03),.8),2); FL=[(inst(gd),r.uniform(0,14),r.uniform(-.55,.55),r.uniform(-.6,.2),r.uniform(.045,.085)) for _ in range(90)]
mud=F_('mud',(.27,.13,.055),bump=.9,nscale=5,mottled=.45,rough=.75,coat=.05); v,f_=ico(5); t=v[:,0]; CS=obj(np.zeros_like(v),f_,mud); csV=np.column_stack([np.sign(t)*np.abs(t)**.95*2.75,v[:,1]*.62,v[:,2]*.80])*(1+.13*nz(v,2.6,2)+.05*nz(v*A_([3.,1,1]),6,3,30))[:,None]; mg=ball(F_('mudg',(.36,.19,.08),rough=.7,coat=0),2,b=.12); MG=[(inst(mg),r.uniform(-2.5,2.5),r.uniform(-.62,.62),r.uniform(.05,.12)) for _ in range(60)]
sp=np.array([1-ss(f,62,95)*.985+ss(f,196,240)*.985 for f in range(0,420)]); PH=np.r_[0,np.cumsum(sp)]   # path of the blood: slows, stops, starts again
fl=np.array([1-ss(f,70,110)*.97+ss(f,205,245)*.97 for f in range(0,420)]); FH=np.r_[0,np.cumsum(fl)]
SPH=[(lambda v:v*A_([.60,.52,.62])*(1+.17*nz(v,2.6,40+i)+.07*nz(v,7,60+i))[:,None])(ico(4)[0]) for i in range(len(CE))]   # a dying cell: round, shrunken, full of blebs
CZ=(ZT+ZB)/2; view=std((.5,-12.6,2.2),(0,0,.35),fs=25.)
def frame(f):
    for o,i,z,dz in RB: x=(i*14/NR+PH[f]*14/NR/30.)%14-7; put(o,(x,.02+.2*abs(math.sin(i)),z+dz),(0.6+.3*math.sin(i*4),i*0.+x*.5,.4))
    q=1-ss(f,75,120)+ss(f,215,250)
    for i,(o,x,z,y,s) in enumerate(FL): X_=(x+FH[f]*14/60.)%14-7; put(o,(X_,y-.2,CZ+z),s=max(s*min(1,max(q*1.6-i/90.*.6,0)),1e-3))
    wash=ss(f,186,238); cx=.2+9.5*wash**1.5; form=ss(f,150,186); setv(CS,csV*A_([.35+.65*form,1,.4+.6*form])+A_([cx,-.15,CZ])); CS.hide_render=form<.12 or wash>.99; CS.scale=(1,1,1)
    for o,dx,dz,s in MG: put(o,(cx+dx*(.35+.65*form),-.80+.25*(dx/2.6)**2+.35*(dz/.7)**2,CZ+dz*(.4+.6*form)),s=s*form+1e-4,hide=form<.12)
    for j,(e,b,n,B,M,e2,b2,n2,B2,sd,x,v_,u) in enumerate(CE):
        hj=ss(f,88+22*u,116+22*u); dt=130+30*u; d=ss(f,dt,dt+40); z0=ZB if sd>0 else ZT; dead=(u<.86)*1.; hj*=.35+.65*dead; d*=dead
        H=HC*(1+.16*hj*(1-d)); w=1+.02*hj; p=A_([x,0,z0+sd*H/2]); tgt=A_([.2+2.1*np.clip(v_[0],-1.1,1.1),-.25,CZ+.30*v_[2]]); q=p*(1-d)+tgt*d+A_([0,-.35*math.sin(np.pi*d),0]); sc=1-.62*d; e.location=tuple(q); e.rotation_euler=(0,(0 if sd>0 else np.pi)+d*2.*v_[1],0); e.scale=(sc,)*3; b.scale=(w,1,H); n.scale=(1-.35*hj,)*3; n.location=(0,-.56,-.05)
        B.location=(0,0,H/2); B.scale=(1,1,max(1-1.05*hj,.02)); hide(B,hj>.95)
        k_=ss(d,0,.45); setv(b,V0*(1-k_)+SPH[j]*k_)
        for m in M: m.scale=((1+.5*hj)*max(1-k_*1.6,.01),max(1-k_*1.6,.01),(1-.4*hj)*max(1-k_*1.6,.01)); m.location.z=-.30*H/HC
        gone=form>.92 and dead; hide(e,gone); 
        if not gone: hide(B,hj>.95)
        g=ss(f,205+16*u,236+16*u); t_=ss(f,250+10*u,292+8*u); on_=dead and g>0; hide(e2,not on_)
        if on_: h=HC*(.17+.83*t_); e2.location=(x,0,z0+sd*h/2); e2.rotation_euler=(0,0 if sd>0 else np.pi,0); b2.scale=(max(g,.02),1,h); n2.scale=(1.1*g,1,.38+.62*t_); n2.location=(0,-.57,0); B2.location=(0,0,h/2); B2.scale=(g,1,max(sm((t_-.45)/.5),.01)); hide(B2,t_<.46)
        if not dead: k=ss(f,240,285); B.scale=(1,1,max(1-1.05*hj*(1-k),.02)); b.scale=(1,1,HC*(1+.16*hj*(1-k)))
