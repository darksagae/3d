# a drip runs into an empty vein. The needle goes in (0-22), salt solution runs and the vein fills (22-110), the gaps close and the plasma comes back (100-140); we follow the blood to the lung (128-172); too much: water fills the air sacs (168-239)
exec(open(HERE+'/lib.py').read()); r=R3(11); n1,n2=760,480; xs=np.linspace(-4.4,14.,n1); zs=np.linspace(-6.8,6.,n2); X,Z=np.meshgrid(xs,zs,indexing='ij'); P2=np.column_stack([X.ravel(),Z.ravel()]); x_,z_=P2.T
from scipy.spatial import cKDTree
lung=sm((x_-5.4)/1.2+.12*nz(P2,1.5,3)); cz=lambda x:-.55+.10*np.sin(np.asarray(x)*.8)-.35*sm((np.asarray(x)-4)/3); SK=3.15; WL=.15
Cs=np.tile(A_([.86,.62,.48]),(len(P2),1))*(1+.06*nz(P2,3,4))[:,None]; q=[]
for i,x in enumerate(np.arange(-5,8,.62)):
    for z in np.arange(-7.4,3.4,.70): q.append((x+r.normal(0,.09),z+.35*(i%2)+r.normal(0,.09)))
q=A_(q); dd,_=cKDTree(q).query(P2,k=2); e=dd[:,1]-dd[:,0]; Cs=mix((.90,.62,.40),(.97,.80,.52),np.clip(e/.5,0,1)); Cs=paint(Cs,e<.05,(.72,.38,.26)); Y0=-1.0-.12*np.sqrt(np.clip(e/.5,0,1)); de=(1-sm((SK-.9-z_)/.10)); Cs=paint(Cs,de,(.80,.48,.38)); Cs=paint(Cs,de*(np.sin(z_*22+2*nz(P2,1.5,5))>.4),(.88,.60,.50)); ep=1-sm((SK-.32+.08*np.sin(x_*6)-z_)/.05); Cs=paint(Cs,ep,(.42,.20,.12)); Y0=Y0*(1-de)-1.0*de
# air sacs
AC=[(6.6,1.75,1.30),(9.35,1.95,1.45),(12.2,1.7,1.35),(7.9,4.35,1.35),(10.8,4.5,1.35),(13.6,4.4,1.3),(6.4,-3.2,1.25),(9.0,-3.35,1.35),(11.7,-3.3,1.3),(7.8,-5.9,1.2),(10.4,-6.0,1.25),(5.3,4.4,1.1),(13.9,-5.9,1.2)]
da=np.full(len(P2),9.); ia=np.zeros(len(P2),int)
for k,(a,b,R) in enumerate(AC): d=np.hypot(x_-a,z_-b)*(1+.03*nz(P2,1.7,k+2))-R; m=d<da; da=np.where(m,d,da); ia=np.where(m,k,ia)
Cl=np.tile(A_([.84,.48,.44]),(len(P2),1))*(1+.08*nz(P2,5,6))[:,None]; Cl=paint(Cl,(nz(P2,13,5)>1.1),(.50,.20,.32)); Cl=paint(Cl,(np.abs(da-.12)<.05)*(nz(P2,5,9)>-.4),(.70,.13,.11)); C0=mix(0,1,lung)[:,:1]*0+Cs*(1-lung[:,None])+Cl*lung[:,None]; Y0=Y0*(1-lung)-1.0*lung
airm=(1-sm((da+.02)/.04))*lung; AY=-1.0+1.05*np.sqrt(np.clip(1-(1+np.minimum(da,0)/1.3)**2,0,1)); lev0=A_([b-R for a,b,R in AC]); hh=A_([2*R for a,b,R in AC])
FC=cmesh('dr',np.column_stack([x_,Y0,z_]),(lambda G_:G_[~((z_>SK)&(x_<4.6))[G_].any(1)])(grid(n1,n2)),C0,vmat('drm',rough=.38,bump=.16,ns=9,coat=.4,mott=.05)); lum=np.linspace(0,1,2)
YB=np.linspace(-1,4,30); XB=np.linspace(-9,8,120); xx,yy=np.meshgrid(XB,YB,indexing='ij'); obj(np.column_stack([xx.ravel(),yy.ravel(),SK+.03*np.sin(xx.ravel()*3)+.02*nz(np.column_stack([xx.ravel(),yy.ravel()]),4,2)]),grid(120,30)[:,::-1],F_('sktp',(.26,.115,.062),rough=.85,bump=.4,nscale=9,coat=0)); 
# the part above the skin is open air: painted face ends there
G=grid(n1,n2); air=(z_>SK)&(x_<4.6); FC.data.clear_geometry() if False else None
sa=see('sal2',(.62,.84,.98),.42,rough=.04,coat=1.); sb=ball(sa,2); rb=rbcd(.26); NC=70; RB=[(inst(rb),r.uniform(),r.uniform(-1,1),r.uniform(0,6,3),r.uniform()) for _ in range(NC)]; DP=[(inst(sb),r.uniform(),r.normal(0,1,3),r.uniform(.05,.12)) for _ in range(190)]
plc=F_('can',(.90,.93,.96),rough=.2,coat=.8); st=see('canS',(.86,.94,1.),.45,rough=.05,coat=1.); CN=empty(); LC=[(0,0,0),(-1.6,0,1.15),(-3.6,0,2.55)]; inst(tubedr(sp(LC,40),np.linspace(.085,.15,40),st,18),par=CN); inst(tubedr(sp([(-3.4,0,2.41),(-4.3,0,3.04)],12),np.full(12,.30),F_('hubb',(.24,.50,.82),coat=.5),20),par=CN); inst(tubedr(sp([(-4.2,0,2.97),(-5.4,0,3.9),(-6.0,0,6.5)],40),np.full(40,.17),st,16),par=CN); TIP=A_([-.75,-1.32,.02])
IN=[(inst(sb),k/34.,r.normal(0,1,3)) for k in range(34)]; IP=sp([(-6.0,0,6.5),(-5.4,0,3.9),(-4.2,0,2.97),(-3.6,0,2.55),(-1.6,0,1.15),(0,0,0)],200)
am=ball(see('pls',(.96,.74,.26),.50,rough=.08,coat=1.),2); GP=(-2.9,.95,3.1); PM=[(inst(am),GP[k%3],r.uniform(),r.normal(0,1,3),1 if k%2 else -1,r.uniform(.06,.11)) for k in range(120)]
o2=O2(.045); OX=[(inst(o2),k%len(AC),r.normal(0,1,3),r.uniform(0,6,3)) for k in range(150)]
view=std((0,-13.8,1.2),(0,0,-.2),fs=6,lens=44,bg=(.05,.035,.04))
def frame(f):
    fill=ss(f,30,112); over=ss(f,132,186); cx=8.9*ss(f,126,172); R=.62+.52*fill+.16*over; gp=ss(f,-10,0)*(1-ss(f,100,130)); wt=ss(f,168,236)
    d=np.abs(z_-cz(x_))-R*(1-.12*sm((x_-4)/3)); c=C0.copy(); y=Y0.copy(); af=airm*sm((d-.32)/.05); c=paint(c,af,(.62,.30,.30)); y=y*(1-af)+AY*af
    lev=(lev0+hh*np.where(np.arange(len(AC))%3==0,.72,.86)*wt)[ia]+.03*np.sin(x_*4+f*.2); w=af*(z_<lev)*(wt>.01); c=paint(c,w,mix((.70,.62,.64),(.30,.56,.78),np.clip(-da/.9,0,1))); y=y*(1-w)+w*(-1.0+.55*np.sqrt(np.clip(-da/1.3,0,1))); c=paint(c,af*(np.abs(z_-lev)<.035)*(wt>.01),(.92,.96,1.))
    wall=1-sm((d-WL)/.03); c=paint(c,wall,(.86,.44,.36)); c=paint(c,wall*(np.abs(d-WL*.5)<.022),(.60,.22,.20)); gm=max(gp,0)*np.max([1-sm((np.abs(x_-g)-.10)/.04) for g in GP],0)*wall; c=paint(c,gm,(.40,.10,.08)); y=y*(1-wall)-1.04*wall; y=y+.35*gm
    L=1-sm(d/.03); c=paint(c,L,lerp((.60,.12,.10),(.80,.42,.38),.75*fill)); y=y*(1-L)+L*(-1.0+1.15*np.sqrt(np.clip(-d/R,0,1))); ov=(z_>SK)*(x_<4.6);  setv(FC,np.column_stack([x_,y,z_])); setc(FC,c); FC.data.update()
    k=ss(f,0,22); wd=ss(f,122,140); CN.location=tuple(TIP+A_([-2.6,0,1.87])*((1-k)+1.6*wd)); [setattr(o,'hide_render',wd>.98) for o in CN.children]
    run=(f>=20 and f<124)
    for o,u,v in IN: s=(u+f*.022)%1; j=int(s*199); put(o,A_(CN.location)+IP[j]+A_([0,-.06,0]),s=.055,hide=not run or s*199>(f-18)*14)
    adv=f*.045+.030*max(0,f-120)
    for o,u,h,rt,g in RB: x=((u*19+adv*1.0)%19)-4.9; Rl=R*(1-.12*float(sm((x-4)/3))); put(o,(x,-1.18-.12*math.sin(g*20),float(cz(x))+h*max(.02,Rl-.27)),rt+f*.03,1.)
    for o,u,v,s in DP:
        t0=24+92*u; b=f-t0; x=TIP[0]+.1+.062*b*(1+.25*v[1]*.5)+.045*max(0,f-126); h=np.clip(v[2]*.5,-1,1)*min(1,.15+b/22.); a=x-15 if x>14 else 0; x=x if x<14 else -5+(x-14)%19; put(o,(x,-1.24-.1*abs(v[0]),float(cz(x))+h*max(.02,R-.14)),v,s*min(1,max(b,0)/6+.01),hide=b<=0)
    for o,x,u,v,s,sz in PM:
        if f<100: b=(f/50.+u)%1; out=b; h=False
        else: b=(f-100-26*u)/34.; out=1-b; h=b>1
        out=float(np.clip(out,0,1)); zc=float(cz(x)); p=A_([x+.04*v[0]+.75*np.clip(v[0],-1.4,1.4)*max(0,out-.35),-1.24,zc+s*(R-.25+1.75*out*(.6+.4*min(1,abs(v[2]))))]); put(o,p,v,sz*(math.sin(math.pi*min(1,.1+b*.88))**.4 if f<100 else 1.),hide=h)
    for o,k_,v,rt in OX:
        a,b,R_=AC[k_]; g=np.clip(v[2]*.45,-.8,.8)*R_; z=b+g; l=lev0[k_]+hh[k_]*(.72 if k_%3==0 else .86)*wt; top=b+R_*.82; z=max(z,min(top,l+.12)) if wt>.01 else z; hx=math.sqrt(max(.02,(R_*.85)**2-(z-b)**2)); ok=abs(z-float(cz(a)))>R+.5; put(o,(a+hx*np.clip(v[0]*.5,-1,1)+.04*math.sin(f*.1+rt[0]),-.72,z+.03*math.cos(f*.12+rt[1])),rt+f*.03,1.,hide=not ok)
    view((cx+.5,-13.8,1.2),(cx,0,-.2))
