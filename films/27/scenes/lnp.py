# drops of fat bring two messages into a liver cell: the recipe (orange strand) and the guide (green); ribosomes read the recipe and build the editor (violet). 0..240
r=R3(10); view=std((.7,-13.6,2.0),(0,0,.1),fs=2.2); ZM=1.55; M=Mem(x=(-5.0,5.1),y=(-1.3,3.6),h=.185,r=.10,th=.38)
hd=F_('lh',(.86,.70,.36),rough=.38,bump=.12,coat=.3); hp=F_('lp',(.62,.78,.80),bump=.1,coat=.35); v=ico(3)[0]; RL=.92; mr=glow('mrna',(1.,.46,.14),.8); gd=glow('gui',(.30,.92,.42),.8)
def shell(half): 
    P=v*RL if False else None
    n=260; ph=np.arange(n)+.5; inc=np.arccos(1-2*ph/n); az=np.pi*(1+5**.5)*ph; Q=np.column_stack([np.cos(az)*np.sin(inc),np.sin(az)*np.sin(inc),np.cos(inc)]); Q=Q[Q[:,1]>-.25]; return beads(np.vstack([Q*RL,Q*(RL-.17)]),np.r_[np.full(len(Q),.088),np.full(len(Q),.070)],hd,j=.02,l=2)
SH=shell(1); 
def coil(seed,R_,n=110,rr=.042,m=mr,step=.085):
    q=R3(seed); p=[A_([0,0,0.])]; d=q.normal(0,1,3)
    for _ in range(n): d=d*.8+q.normal(0,.5,3); d/=np.linalg.norm(d); w=p[-1]+d*step; w=w*min(1,R_/(np.linalg.norm(w)+1e-9)); p.append(w)
    return A_(p)
LN=[(inst(SH),x,t0) for x,t0 in ((-1.35,0),(1.55,26))]; CP=[coil(3+i,.60) for i in range(2)]; GP=[coil(13+i,.50,34) for i in range(4)]; HL=[]
FR=[(inst(SH),A_([x,y,z]),u) for x,y,z,u in ((-3.6,2.6,4.6,1.),(3.7,3.0,4.2,2.),(.6,3.6,5.2,3.))]
CB=[blob(F_('cy%d'%(i%3),((.44,.30,.30),(.34,.30,.40),(.44,.36,.28))[i%3],bump=.2),6,.22,i,l=2) for i in range(9)]; [inst(CB[i%9],(r.uniform(-5,5),r.uniform(1.0,4.4),r.uniform(-6.,.6)),r.uniform(0,6,3)) for i in range(120)]
# straight course of the read message
tt=np.linspace(0,1,111); LI=[np.column_stack([-3.9+7.8*tt,-.55+0*tt,z+.22*np.sin(tt*9+k)]) for k,z in enumerate((-.75,-2.95))]
rs=blob(F_('r1',(.58,.42,.36),bump=.35,coat=.2),16,.46,3,sp=.55,l=3); rb=blob(F_('r2',(.72,.56,.44),bump=.35,coat=.2),12,.34,5,sp=.55,l=3); RI=[(empty(),k,j) for k in (0,1) for j in range(3)]; [(inst(rs,(0,.10,.26),par=e),inst(rb,(0,.10,-.22),par=e)) for e,_,_ in RI]
edm=F_('edi',(.56,.34,.78),bump=.3,coat=.4); ed=blob(edm,15,.52,8,sp=.6,l=3); db=blob(F_('dea',(.90,.40,.56),bump=.25,coat=.4),5,.26,9,l=3); ED=[(empty(),k,j) for k in (0,1) for j in range(3)]; [(inst(ed,par=e),inst(db,(.55,-.1,.25),par=e)) for e,_,_ in ED]; bd=ball(edm,2,b=.08); PC=[(inst(bd),n,i) for n in range(6) for i in range(16)]
def frame(f):
    for o in HL: bpy.data.objects.remove(o)
    HL.clear(); dips=[]
    for (o,x,t0) in LN: dips.append((x,ss(f,t0+22,t0+58)*(1-ss(f,t0+66,t0+92))))
    zf=lambda X,Y:ZM+sum(-1.05*d*np.exp(-((np.asarray(X)-x)**2+(np.asarray(Y)+.35)**2)/.95) for x,d in dips); M.go(zf)
    for o,p,u in FR: put(o,p+A_([.12*math.sin(f*.03+u),0,.12*math.sin(f*.04+2*u)]),(.1*math.sin(f*.02+u),.004*f,0),s=.9)
    for i,(o,x,t0) in enumerate(LN):
        a=ss(f,t0,t0+30); b=ss(f,t0+30,t0+72); op=ss(f,t0+76,t0+100); c=A_([x*1.2,-.35,5.4])*(1-a)+A_([x,-.35,ZM+1.05])*a+A_([0,0,-2.15])*b; put(o,c,(.2*math.sin(f*.03),.02*f*(1-op),0),s=max(1e-3,1+.18*op)*(1-ss(op,.45,1.)*.999),hide=op>=1)
        lin=ss(f,t0+80,t0+118); P=(CP[i]*(1+.4*op)+c)*(1-lin)+LI[i]*lin; HL.append(tube(P+A_([0,-.12,0]),.045,mr,7))
        for j in (0,1): G=GP[2*i+j]; dr=ss(f,t0+80,t0+130); tg=A_([(-1.9 if i==0 else 1.4)+1.0*j,-.95,-1.85 if i==0 else -4.0]); lp=np.column_stack([.30*np.cos(np.linspace(0,5.2,35)),0*np.linspace(0,1,35),.22*np.sin(np.linspace(0,5.2,35)*1.5)]); P=(G*.9+c)*(1-dr)+(lp+tg+.05*np.sin(f*.06+A_([j,2,3])))*dr; HL.append(tube(P+A_([0,-.2,0]),.040,gd,7))
    for n,((e,k,j),(d,_,_)) in enumerate(zip(RI,ED)):
        t0=(96 if k==0 else 118)+13*j; u=min(max((f-t0)/64.,0),1); on=ss(f,t0-8,t0+4); off=ss(f,t0+62,t0+74); i=int((.06+.68*u)*110); p=LI[k][i]; put(e,p+A_([0,-.05,0])+A_([0,0,1.2])*(1-on)+A_([.5,0,.9])*off,(0,.05*math.sin(f*.3+n),0),s=max(1e-3,on*(1-off))); hide(e,on<=0 or off>=1)
        fold=ss(f,t0+64,t0+78); ep=p+A_([.15,-.35,.95]); fl=ss(f,t0+72,t0+104); tg=A_([(1.9,0.,-1.9)[j]+(.5 if k else -.2),-1.15,-.55 if k==0 else -2.45]); put(d,ep+(tg-ep)*fl+A_([0,0,.05*math.sin(f*.07+n)]),(0,.4*n+f*.01,0),s=max(1e-3,.82*fold)); hide(d,fold<=0)
        for o,m,q in PC:
            if m!=n: continue
            g=ss(u*16,q,q+1.2)*(1-fold); w=u*16-q; put(o,p+A_([.13*math.sin(w*1.1),-.32,.42+.075*max(w,0)])+A_([.10*math.cos(w*1.9),0,0]),s=.082*g+1e-3,hide=g<=0)
