# pressure sore: tissue between the sacrum (above) and the mattress (below). 0..240: weight comes down, vessels close, muscle dies first, then the skin breaks and the hole opens to the bone
view=std((1.2,-14.2,1.6),(0,0,.15),fs=2.2); r=R3(5); NX,NU=560,330; X=np.linspace(-5.4,5.4,NX); U=np.linspace(0,1,NU); Xg,Ug=np.meshgrid(X,U,indexing='ij'); xf,uf=Xg.ravel(),Ug.ravel(); m=vmat('ts',rough=.5,bump=.25,ns=5,coat=.18); mb=vmat('bn',rough=.6,bump=.45,ns=7,coat=.05); mf=vmat('fo',rough=.85,bump=.5,ns=12,coat=0)
zb=lambda x:3.55-1.75*np.exp(-(x/1.75)**2)+.06*np.sin(3*x)
def zs(x,p): return -3.5+1.25*p*np.exp(-(x/3.0)**2)+.05*np.sin(2*x)
G=grid(NX,NU); n1=nz(np.column_stack([xf*1.,uf*4]),4,3); n2=nz(np.column_stack([xf,uf*4]),12,5); T0=(zb(xf)-zs(xf,0)); zr=zb(xf)-T0*uf
# resting colours: muscle (striped bundles), fat lobules, dermis, epidermis (brown skin)
c0=np.tile(A_([.60,.13,.11]),(len(xf),1))*(1+.10*n1[:,None]); st=np.sin(zr*13+1.1*np.sin(xf*1.1)+.5*n1); c0=paint(c0,(st>.62)*.65,(.80,.40,.34)); c0=paint(c0,(st<-.8)*.5,(.38,.05,.05))
fz=sm((uf-.44-.025*np.sin(xf*2))/.02); q=np.column_stack([r.uniform(-5.6,5.6,300),r.uniform(-3.2,2.4,300)]); dd,_=cKDTree(q).query(np.column_stack([xf,zr]),k=2); c0=paint(c0,fz,(.94,.76,.36)); c0=paint(c0,fz*(1-sm((dd[:,1]-dd[:,0])/.07)),(.78,.50,.24))
dz=sm((uf-.72-.012*np.sin(xf*3))/.015); wv=np.sin(uf*95+2.2*np.sin(xf*1.7)+1.1*n1); c0=paint(c0,dz,(.80,.50,.40)); c0=paint(c0,dz*(wv>.55)*.5,(.90,.66,.54)); c0=paint(c0,dz*(wv<-.75)*.4,(.62,.32,.26)); jn=.925+.014*np.sin(3.1*xf)+.007*np.sin(7*xf); ez=uf>jn; c0=paint(c0,ez*1.,(.70,.40,.31)); c0=paint(c0,ez*(np.sin(xf*17+np.floor(uf*70)*2.1)*np.sin(uf*220)>.7),(.36,.15,.20)); c0=paint(c0,ez*(1-sm((uf-jn-.004)/.012)),(.24,.10,.07)); c0=paint(c0,(uf>.982)*1.,(.20,.09,.055))
TS=cmesh('ts',np.zeros((NX*NU,3)),G,c0,m)
# bone with spongy inside
zt_=np.linspace(0,1,200); Xb,Vb=np.meshgrid(X,zt_,indexing='ij'); Zb=zb(Xb)+(7.2-zb(Xb))*Vb; q=np.column_stack([r.uniform(-5.8,5.8,420),r.uniform(1.4,7.4,420)]); dd,_=cKDTree(q).query(np.column_stack([Xb.ravel(),Zb.ravel()]),k=2); w=1-sm((dd[:,1]-dd[:,0]-.05)/.05); dep=(Zb-zb(Xb)).ravel(); cb=np.tile(A_([.52,.14,.10]),(Xb.size,1)); cb=paint(cb,np.maximum(w,1-sm((dep-.30)/.12)),(.90,.82,.66)); cmesh('bn',np.stack([Xb,0*Xb-1.36+.05*(1-w.reshape(Xb.shape))*(dep.reshape(Xb.shape)>.35),Zb],-1).reshape(-1,3),grid(NX,200)[:,::-1],cb,mb)
FO=None; Vm=np.linspace(0,1,150); Xm,Mm=np.meshgrid(X,Vm,indexing='ij'); q=np.column_stack([r.uniform(-5.6,5.6,900),r.uniform(0,1.,900)*3.6]); dd,_=cKDTree(q).query(np.column_stack([Xm.ravel(),Mm.ravel()*3.6]),k=1); cf=np.tile(A_([.42,.52,.62]),(Xm.size,1)); cf=paint(cf,dd<.075,(.17,.23,.32)); cf=paint(cf,Mm.ravel()<.045,(.90,.90,.88)); FO=cmesh('fo',np.zeros((Xm.size,3)),grid(NX,150),cf,mf)
TV=[Tube(x=(-7,7),z=0,y=-1.52,n=9,Rc=.115,sp=1.1,q=.75,wall=.05,seed=3+i) for i in range(2)]; UV=(.30,.60); vs=F_('vs',(.70,.07,.06),coat=.4); PV=[]
for x0 in np.arange(-4.9,5.3,.98): u=np.linspace(.60,.945,30); PV.append((x0+.10*np.sin(u*20+x0),u,[None]))
def frame(f):
    p=ss(f,8,46); zS=zs(X,p); th=zb(X)-zS; g=np.exp(-(xf/2.2)**2)*p
    isc=ss(f,30,70); dead=ss(f,70,190); reach=.02+1.02*ss(f,70,140); wd=np.maximum(2.35-1.75*uf,.42)*(.35+.65*ss(f,70,170))*(1+.10*n1); inn=(1-sm((np.abs(xf)-wd)/.35))*(1-sm((uf-reach)/.12)); 
    c=paint(c0,g*isc*.45*(1-inn),(.80,.68,.62)); c=paint(c,inn*ss(f,70,100)*.80,(.33,.12,.24)); blk=ss(f,118,170); cd=np.tile(A_([.10,.055,.045]),(len(xf),1)); cd=paint(cd,(n2>.5)*.7,(.40,.33,.14)); c=paint(c,inn*blk*.88,cd)
    # hole: opens at the skin (150), reaches fat (175), then muscle and bone (215)
    cu=1-1.03*ss(f,146,226); cw=np.maximum(.55+1.25*(1-uf),.1)*(ss(f,144,172)*.75+.25*ss(f,170,226))*(1+.10*n2+.10*n1); hol=(1-sm((np.abs(xf)-cw)/.14))*sm((uf-cu)/.05)*(f>144); rim=(1-sm((np.abs(xf)-cw-.22)/.2))*sm((uf-cu+.05)/.05)*(f>144)
    c=paint(c,rim*(1-hol)*.5,(.62,.14,.10)); fl=np.tile(A_([.46,.07,.06]),(len(xf),1))*(1+.2*n2[:,None]); fl=paint(fl,(n1+.6*n2>.7)*.8,(.80,.70,.40)); fl=paint(fl,(n1<-1.0)*.8,(.10,.05,.04)); c=paint(c,hol,fl)
    Z=(zb(X)[:,None]-th[:,None]*U[None]).ravel(); Y=-1.3+1.5*hol+.03*n1*inn; setv(TS,np.column_stack([xf,Y,Z])); setc(TS,c); TS.data.update()
    zm=(zS-.05)[:,None]+(-6.6-zS[:,None])*Vm[None]; setv(FO,np.column_stack([Xm.ravel(),np.full(Xm.size,-1.33),zm.ravel()]))
    tr=sum(.9*(1-ss(q,14,56)) for q in range(int(f)))   # blood slows and stops
    for tv,u in zip(TV,UV):
        cz=lambda x,u=u:np.interp(x,X,zb(X)-th*u); lost=ss(f,140,170) if u>.5 else ss(f,172,205); hw=2.2*lost if lost>0 else 0
        tv.set(lambda x:.21*(1-.93*np.exp(-(x/1.9)**2)*p)*(1-sm((hw-np.abs(x))/.3)*(hw>0))+.004,tr,cz=cz,T=30,stop=lambda x,u=u:float(.21*(1-.93*math.exp(-(x/1.9)**2)*p))<.105 or abs(x)<hw)
        if hw>0:
            for o in (tv.i,tv.o,*tv.r): V=np.empty(len(o.data.vertices)*3,np.float32); o.data.vertices.foreach_get('co',V); V=V.reshape(-1,3); V[:,1]+=4.*(np.abs(V[:,0])<hw); setv(o,V)
    for x,u,h in PV:
        if h[0]: bpy.data.objects.remove(h[0]); h[0]=None
        z=np.interp(x,X,zb(X))-np.interp(x,X,th)*u; dam=np.exp(-(x/1.9)**2)*p; R=.045*(1-.75*dam)*(1-ss(f,132,150)*(np.abs(x)<1.5)); 
        if R.max()>.004: h[0]=inst(tubedr(np.column_stack([x,-1.34+0*x,z]),np.maximum(R,.002),vs,8))
