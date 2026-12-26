# an old wound: bacteria multiply and build a slime; white cells and antibiotic (blue) stay outside; a curette scrapes it away and the clean red bed is seen. 0..240
r=R3(12); view=std((1.2,-13.8,3.4),(0,0,.1),fs=2.2); m=vmat('bed',rough=.38,bump=.4,ns=6,coat=.45); ZB=lambda x,y=0:-1.75+.14*np.sin(1.7*x+.6*y)+.10*np.sin(3.3*x-1.1*y)+.05*np.sin(7*x+3*y); X=np.linspace(-5.6,5.6,260); Y=np.linspace(-1.3,4.5,90); Xg,Yg=np.meshgrid(X,Y,indexing='ij'); xf,yf_=Xg.ravel(),Yg.ravel(); n1=nz(np.column_stack([xf,yf_]),3,3); n2=nz(np.column_stack([xf,yf_]),11,5); base=np.tile(A_([.72,.12,.10]),(len(xf),1))*(1+.10*n1[:,None]+.06*n2[:,None]); TP=cmesh('top',np.column_stack([xf,yf_,ZB(xf,yf_)]),grid(260,90)[:,::-1],base,m)
U=np.linspace(0,1,150); Xh,Uh=np.meshgrid(X,U,indexing='ij'); Z=ZB(Xh,-1.3)+(-6.6-ZB(Xh,-1.3))*Uh; d=(ZB(Xh,-1.3)-Z).ravel(); xh=Xh.ravel(); k1=nz(np.column_stack([xh,Z.ravel()]),3,4); c=np.tile(A_([.70,.15,.12]),(len(xh),1))*(1+.08*k1[:,None]); wv=np.sin(d*6+1.3*np.sin(xh*1.2)+k1); c=paint(c,sm((d-1.2)/1.2)*.7,(.80,.48,.40)); c=paint(c,(wv>.55)*.4*sm((d-1)/1),(.92,.70,.60)); cmesh('fr',np.stack([Xh,0*Xh-1.3,Z],-1).reshape(-1,3),grid(260,150),c,m); vs=F_('vs',(.62,.04,.04),coat=.5)
for i in range(17): x0=-5+i*.64; t=np.linspace(0,1,40); tube(np.column_stack([x0+.16*np.cos(np.pi*t),-1.34+0*t,-5.6+(ZB(x0,-1.3)+5.45)*np.sin(np.pi*t)**.35]),.05,vs,8)
gm=F_('rod',(.32,.48,.22),bump=.1,coat=.5); gc=F_('coc',(.86,.66,.22),bump=.1,coat=.5); rd=rodd(.17,.065,gm); cc=beads([[0,0,0],[.10,0,.05],[.04,.05,-.09],[-.08,0,.05]],.068,gc,l=2); BG=[]
ht=lambda x,y:np.clip(1-(x/3.3)**2-((y-.6)/2.6)**2,0,1)**.5*(1.05+.18*np.sin(2.3*x+y)+.12*np.sin(4.1*x))
for i in range(620):
    x,y=r.uniform(-3.2,3.2),(-1.15+abs(r.normal(0,.25)) if i%2 else r.uniform(-1.1,2.6)); h=float(ht(np.array(x),np.array(y))); 
    if h<.12: continue
    v=r.uniform(.04,.92); BG.append((inst(rd if i%3 else cc),A_([x,y,0]),v*h,r.uniform(0,6,3),v*.55+.35*r.uniform()))
SL=obj(np.zeros((180*70,3)),grid(180,70)[:,::-1],see('slime',(.70,.76,.44),.34,rough=.07,coat=1.)); sx=np.linspace(-3.45,3.45,180); sy=np.linspace(-1.36,3.2,70); Sx,Sy=np.meshgrid(sx,sy,indexing='ij'); SF=obj(np.zeros((180*14,3)),grid(180,14),see('slime',(.70,.76,.44),.34)); hv=np.linspace(0,1,14)
N=[(neutrophil(.62,20+i,l=5),x,z,t) for i,(x,z,t) in enumerate(((-2.35,1.15,50),(.15,1.75,62),(2.45,1.05,74)))]; ab=blob(glow('abx',(.25,.55,1.),.7),4,.11,2,l=2); AB=[(inst(ab),r.uniform(-3.6,3.6),r.uniform(),r.uniform(0,6,3)) for _ in range(60)]
mt=F_('steel',(.66,.69,.73),rough=.2,bump=.01,mottled=.02,coat=.3); mt.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.5; a=np.linspace(0,2*np.pi,60); CU=empty(); inst(tubed(np.column_stack([0*a,.95*np.cos(a),.62*np.sin(a)]),.085,mt,12),par=CU); inst(tubed([[0,.2,.60],[1.4,.5,2.6],[3.6,.9,6.0],[6.,1.3,9.5]],.13,mt,16),par=CU)
def frame(f):
    gr=ss(f,2,92); xc=-5.2+10.6*ss(f,150,212); dirty=.62*gr; cl=sm((xc-xf)/.5); c=paint(base,dirty*np.clip(ht(xf,yf_)*2.2,0,1)*(1-cl)*(.7+.3*np.clip(n1,-1,1)),(.62,.56,.28)); setc(TP,np.clip(c,0,1)); TP.data.update()
    lag=lambda x:sm((xc-x)/.5); hS=ht(Sx,np.maximum(Sy,-1.3))*gr**.8*(1-lag(Sx)); Zs=ZB(Sx,Sy)+hS*1.12-.02+.02*np.sin(Sx*3+f*.04)*hS; setv(SL,np.column_stack([Sx.ravel(),Sy.ravel(),Zs.ravel()])); b=ZB(sx,-1.3)-.02; setv(SF,np.stack([np.repeat(sx[:,None],14,1),np.full((180,14),-1.36),b[:,None]+(Zs[:,0]-b)[:,None]*hv[None]],-1).reshape(-1,3))
    for o,p,h,rt,u in BG:
        k=ss(gr,u,u+.12); s=lag(p[0]); t=max(0,f-(150+62*(p[0]+5.0)/10.6)); g=ss(t,0,34) if f>150 else 0; q=A_([p[0]+1.1*g+.9*g*math.sin(rt[0]),p[1]-.5*g,float(ZB(p[0],p[1]))+.06+h+2.6*g*(1-g*.35)+.8*g*math.sin(rt[1])]); put(o,q,rt*A_([.25,.25,1])+A_([g*2,g,0]),s=max(1e-3,k*(1-ss(g,.55,1.))),hide=k<=0 or g>=.99)
    for n,x,z,t0 in N: k=ss(f,t0,t0+40); aw=ss(f,142,160)*(1-ss(f,214,236)); p=A_([x+.10*math.sin(f*.07+x),-1.0,z+(1-k)*4.2+.07*abs(math.sin(f*.10+x))+2.9*aw-(.62*ss(f,214,238) if True else 0)]); n.at(p,(0,.12*math.sin(f*.05+x),0))
    for o,x,u,ph in AB:
        k=((f-78)/54.-u*.9); al=1-ss(f,140,152); 
        if k<=0 or al<=0: put(o,hide=True); continue
        k=min(k,1.); top=float(ZB(x,-1.3)+ht(np.array(x),np.array(-1.2))*1.12)+.10; put(o,(x+.1*math.sin(ph[0]+f*.05),-1.3,5.3+(top-5.3)*sm(k)+.10*abs(math.sin(f*.13+ph[1]))*(k>=1)),ph+f*.02,s=al*min(1,k*8)+1e-3,hide=False)
    put(CU,(xc,-.55,float(ZB(np.clip(xc,-5,5),-.5))+.66+(60 if f<150 or f>=213 else 0)),(0,.12,0))
