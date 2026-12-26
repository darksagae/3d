# space between blood and liver cells. 0-60 healthy, one liver cell dies; 50-120 the stellate cell loses its vitamin A drops and stretches; 90-220 collagen fills the space, windows close. 0..240 (may be played backwards for healing)
exec(open(HERE+'/lib.py').read()); r=R3(5); view=std((.35,-13.0,1.6),(0,0,.0),fs=2.4); ZE=2.35
ln=F_('lin',(.86,.50,.42),bump=.3); W=lambda x,y=0:ZE+.07*np.sin(x*.9)+.05*np.sin(y*2)
# lining with windows
HO=[(x+r.uniform(-.12,.12),y+r.uniform(-.05,.05),r.uniform(.12,.17)) for x in np.arange(-5.8,5.9,.62) for y in np.arange(-1.12,2.6,.62)]; X=np.linspace(-7,7,620); Y=np.linspace(-1.12,3,180); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); P=np.stack([Xg,Yg],-1).reshape(-1,2); 
MV=P.copy(); IN=np.zeros(len(P),bool)
for x,y,q in HO: d=P-A_([x,y]); n=np.linalg.norm(d,axis=1); IN|=n<q; m=(n>=q)&(n<q*1.18); MV[m]=A_([x,y])+d[m]/n[m][:,None]*q
def lay(dz,flip): V=np.column_stack([MV,W(MV[:,0],MV[:,1])+dz]); G=grid(620,180); G=G[~IN[G].any(1)]; return V,(G[:,::-1] if flip else G)
for dz,fl in ((0,1),(-.11,0)): V,G=lay(dz,fl); obj(V,G,ln)
ed=np.linspace(-7,7,900); ok=np.ones(900,bool)
for x,y,q in HO:
    if y<-1.0: h=q*q-(y+1.12)**2; ok&=~(np.abs(ed-x)<math.sqrt(max(h,0)))
sg=np.split(np.arange(900),np.where(np.diff(ok.astype(int))!=0)[0]+1); 
for g in sg:
    if ok[g[0]] and len(g)>3: x=ed[g]; tube(np.column_stack([x,0*x-1.12,W(x,-1.12)-.055]),.062,ln,8); [inst(ball(ln,2),(x[k],-1.12,W(x[k],-1.12)-.055),s=.066) for k in (0,-1)]
pl=ball(ln,3,(1,1,.34)); PL=[(inst(pl),x,y,q,r.uniform()) for x,y,q in HO]
UP=inst(data(np.stack([Xg[::6,::6],Yg[::6,::6],5.0+.10*np.sin(Xg[::6,::6]*.8)],-1).reshape(-1,3),grid(104,30),ln)); nu=inst(ball(F_('nue',(.52,.20,.26)),3,(1.1,.6,.30)),(3.9,-.95,W(3.9)+.10),s=.62); rb=LoopRed(11,(-9,9),(.2,2.6),(3.15,4.4),.66,120,8)
# liver cells
HP=[(-3.95,-1.95),(0.,-2.05),(3.95,-1.9),(-1.95,-5.5),(2.0,-5.55),(-5.9,-5.4),(5.9,-5.5)]; H=[]; vi=tubed([[0,0,0],[0,0,.13],[.01,0,.25]],.036,HC(),7); MVI=[]
for i,(x,z) in enumerate(HP):
    if i==1: hm,hc,hu=F_('dm',(.62,.26,.16),bump=.35),F_('dc',(.80,.46,.32),rough=.6,bump=.5,nscale=7,mottled=.35),F_('du',(.34,.12,.30),bump=.35); c=Cell(2.0,41,mem=hm,cyt=hc,nucm=hu,nuc=((.03,.04,.29,.29,0),),gran=((MI(),40,.03,.055),(GL(),22,.025,.05)),rough=.035,squash=(1,.8,1),l=5)
    else: c=hepatocyte(2.0,40+i)
    c.at((x,0,z)); H.append(c)
    if i<3:
        for b in np.linspace(.42,np.pi-.42,34):
            k=np.argmin(np.abs(np.arctan2(c.bd[:,2],c.bd[:,0])-b)); o=inst(vi,c.bd[k]+A_([0,r.uniform(-.05,.35),0]),(0,np.pi/2-b,0),par=c.e); MVI.append((o,i,r.uniform(),A_(o.location)))
# stellate cell
sm_,sc_=F_('sm',(.66,.56,.40),bump=.3),F_('sc',(.88,.78,.58),rough=.55,bump=.3); dr=F_('vita',(.98,.80,.22),rough=.18,coat=.7,mottled=.05); S=Cell(.62,9,mem=sm_,cyt=sc_,nuc=((.02,-.06,.34,.30,0),),gran=((dr,26,.10,.20),),rough=.05,l=5); SX=-1.55; SZ=1.12
mf=F_('myo',(.62,.20,.24)); 
def col(m,c,mot=.25): R_=[n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements; R_[1].color=(*c,1); R_[0].color=(*[q*(1-mot) for q in c],1)
lerp=lambda a,b,u:tuple(float(q) for q in A_(a)*(1-u)+A_(b)*u)
# collagen: grows out from the cell
cg=F_('cog',(.90,.84,.70),rough=.5,nscale=6,mottled=.12,coat=.15); FB=[]
for i in range(120):
    L=r.uniform(1.6,4.4); x0=SX+r.uniform(-1,1)*(.6+i/120*3.6)+(1.2 if i%3==0 else 0); u=np.linspace(-1,1,46); y=r.uniform(-1.0,1.3); z=r.uniform(.42,1.92) if abs(x0+0)<9 else 1; top=lambda x:max([hz+math.sqrt(max(0,2.02**2-(x-hx)**2)) if abs(x-hx)<2.0 else -9 for hx,hz in (HP[0],HP[2])]+[-1.2]); xs=u*L; zz=z+.10*np.sin(xs*r.uniform(1.5,3)+r.uniform(0,6)); zz=np.maximum(zz,A_([top(x0+q)+.10 for q in xs]))if y<.6 else zz; zz=np.minimum(zz,W(x0+xs,y)-.17); FB.append((tube(np.column_stack([xs,0*u+y+.12*np.sin(xs*1.7+i),zz]),r.uniform(.022,.055),cg,7),x0,i/120.))
for i in range(40):   # scar where the dead cell was
    b=r.uniform(-.9,.9); L=r.uniform(.8,1.5); u=np.linspace(-1,1,40)*L; c=A_([r.uniform(-1.0,1.0),r.uniform(-.8,1.0),r.uniform(-3.2,.2)]); FB.append((tube(np.column_stack([u*math.cos(b),0*u,u*math.sin(b)+.12*np.sin(u*4+i)]),r.uniform(.025,.055),cg,7),c,.35+.6*i/40))
go_=ball(F_('nutr',(.42,.72,.92),coat=.4),2); FO=[(inst(go_),x+r.normal(0,.03),r.uniform(),r.uniform(0,6),q) for x,y,q in HO if y<-1 for _ in range(3)]; si=ball(glow('sig',(.98,.42,.16),.5),2); SI=[(inst(si),r.uniform(),r.uniform(-.9,.9),r.uniform(0,6)) for _ in range(26)]
def frame(f):
    rb.go(f); die=ss(f,16,74); act=ss(f,52,122); cl=ss(f,120,214)
    k=1-.80*die; bl=.10*die; c=H[1]; fn=lambda V:V*k*(1+bl*nz(V/2,5,3))[:,None]; c.deform(fn); c.at((0,0,-2.05+.55*die)); col(hm_,lerp((.62,.26,.16),(.56,.15,.12),die),.2); col(hc_,lerp((.80,.46,.32),(.66,.24,.20),die),.35); col(hu_,lerp((.34,.12,.30),(.14,.03,.14),die),.3); gone=1-ss(f,84,120); c.e.scale=(max(gone,1e-3),)*3; hide(c.e,gone<=.01)
    for o,i,u,l0 in MVI:
        if i==1: o.location=tuple(l0*k)
        w=1-ss(f,130+60*u,160+60*u) if i!=1 else 1-ss(f,14,36); o.scale=(1,1,max(w,1e-3)); o.hide_render=w<=.02
    def sf(V):
        X_=V/.62; y=V.copy(); st=1+2.5*act; y[:,0]=V[:,0]*st+.22*act*np.sin(V[:,2]*9); arm=np.clip(np.abs(X_[:,0])-.35,0,1); y[:,2]=V[:,2]*(1.0-.42*act-.50*act*arm)+.16*act*np.sin(y[:,0]*1.9)*arm; return y*A_([1,1,1])
    S.deform(sf); S.at((SX+.55*act,-.62,SZ+.02+.02*math.sin(f*.1)),(0,.04*math.sin(f*.05),0)); col(sm_,lerp((.66,.56,.40),(.52,.18,.24),act)); col(sc_,lerp((.88,.78,.58),(.80,.42,.44),act))
    for j,g in enumerate(S.G): w=1-ss(f,56+j*1.6,84+j*1.6); g[0].scale=(g[2]*max(w,1e-3),)*3; g[0].hide_render=w<=.02
    for o,c0,u in FB:
        w=ss(f,96+100*u,126+100*u); 
        if np.isscalar(c0): put(o,(c0+(SX+.5-c0)*(1-w)*.5,0,0),s=(max(w,1e-3),1,1),hide=w<=.01)
        else: put(o,c0,s=max(w,1e-3),hide=w<=.01)
    for o,x,y,q,u in PL: w=ss(f,124+70*u,150+70*u); put(o,(x,y,W(x,y)-.055),s=(q*1.12*max(w,1e-3),q*1.12*max(w,1e-3),.17*w+1e-3),hide=w<=.01)
    for o,x,u,ph,q in FO:   # food for the liver cell: passes the windows only while they are open
        k=(f/60.+u)%1; T_=ss(k,.32,1.); z=4.2-1.55*ss(k,0,.36)-2.0*T_; sh=cl>u*.9 and True; blk=ss(f,124+70*u,150+70*u)
        zb=2.62+.1*math.sin(ph+f*.1); z=z if z>zb else z*(1-blk)+zb*blk; xx=x-(1-k)*.9+(blk*k*1.5 if blk>0 else 0); put(o,(xx,-1.16,z),s=.052*min(1,8*k,8*(1-k))+1e-4,hide=False)
    for o,u,x,ph in SI: k=(f-30-50*u)/36.; m=min(max(k,0),1); put(o,A_([x,-1.55,-1.2])*(1-m)+A_([SX+.2+.25*x,-1.2,SZ])*m+.06*A_([math.sin(f*.2+ph),0,math.cos(f*.2+ph)]),s=.05*math.sin(np.pi*m)+1e-4,hide=k<=0 or k>=1)
hm_,hc_,hu_=F_('dm'),F_('dc'),F_('du')
