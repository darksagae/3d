# one hair in its pocket, cut lengthwise. MODE=grow 0..120 loop. MODE=aa 0..230: T cells swarm around the root, the hair thins at its base, breaks and falls; stem cells stay. MODE=regrow 0..230: the swarm leaves, a white hair grows, then the colour returns
exec(open(HERE+'/lib.py').read()); MO=os.environ.get('MODE','grow'); r=R3(5); Y0=-1.; ZS=3.35; ZC=-2.55; RM=.62
def mat(n,**k):
    m=F_(n,(1,1,1),**k); T_=m.node_tree; P=T_.nodes['Principled BSDF']; L=[l for l in T_.links if l.to_socket==P.inputs['Base Color']]; oi=T_.nodes.new('ShaderNodeObjectInfo'); mx=T_.nodes.new('ShaderNodeMixRGB'); mx.blend_type='MULTIPLY'; mx.inputs[0].default_value=1
    if L: T_.links.new(L[0].from_socket,mx.inputs[1])
    T_.links.new(oi.outputs['Color'],mx.inputs[2]); T_.links.new(mx.outputs[0],P.inputs['Base Color']); return m
def ro(z,b): z=np.asarray(z,float); t=np.clip((z+3.75)/1.0,0,1); return (RM+(.46*b)*np.exp(-((z-ZC)/.85)**2)+.16*np.clip((z-2.7)/.65,0,1)**2)*np.sqrt(np.clip(1-(1-t)**2,0,1))   # outer edge of the follicle
# skin and dermis: a face whose inner edge follows the follicle, right and left
nx,nzz=170,240; U=np.linspace(0,1,nx); Zl=np.linspace(-6.8,ZS,nzz); Ug,Zg=np.meshgrid(U,Zl,indexing='ij'); FC=[]
for sd in (1,-1):
    X=5.2*Ug; q=np.column_stack([X.ravel()*sd,Zg.ravel()]); n1=nz(q,2.2,4); n2=nz(q,9,6); D=ZS-Zg.ravel(); c=np.tile(A_([.93,.68,.61]),(len(D),1))*(1+.06*n1[:,None]); c=paint(c,(np.sin(q[:,1]*7+q[:,0]*1.6+2.2*n1)>.72)*.45,(.99,.85,.78)); fat=D>7.2+.15*n1; c=paint(c,fat,(.97,.82,.50)); c=paint(c,D<.42+.05*n1,(.78,.50,.44)); c=paint(c,D<.13,(.98,.88,.78)); FC.append((cmesh(f'der{sd}',np.zeros((nx*nzz,3)),grid(nx,nzz) if sd>0 else grid(nx,nzz)[:,::-1],np.clip(c,0,1),vmat('sec',rough=.55,bump=.28,ns=5,coat=.1)),sd))
def dv(b,sd): R=ro(Zg,b)+.10*np.clip((Zg+3.75)/.12,0,1); return np.stack([sd*(R+(5.2-R)*Ug**1.3),np.full_like(Zg,Y0),Zg],-1).reshape(-1,3)
tp=section((-5.4,5.4),lambda x,y:ZS+0*x,ZS-.02,lambda x,z,d:np.tile(A_([.74,.50,.44]),(len(x),1)),y=Y0+.05,nx=200,nz_=3,topcol=(.62,.40,.34),back=3.2)
bk=obj([[-6,-.35,-7],[6,-.35,-7],[6,-.35,ZS-.02],[-6,-.35,ZS-.02]],[[0,1,2,3]],F_('bkk',(.66,.36,.36),bump=.2,nscale=3,rough=.7,coat=0))
KM=mat('fcell',bump=.25,nscale=5,mottled=.12); v_,f_=ico(3); bx=np.sign(v_)*np.abs(v_)**.62; bx/=np.abs(bx).max(0); ME=[data(bx*(1+.06*nz(bx,2.2,i+1))[:,None],f_,KM) for i in range(4)]; NU=ball(F_('nu'),2,b=.05)
# outer wall of the follicle; the stem cells sit in the bulge on the left
WA=[(inst(ME[j%4]),inst(NU),sd,j) for sd in (-1,1) for j in range(29)]; stem=lambda sd,j:sd<0 and 20<=j<=23
SM=glow('stem',(.98,.78,.22),.30); SC_=[inst(ball(SM,3,(1,1,1),b=.05,seed=i+1)) for i in range(4)]; 
mu=[inst(tubedr(np.column_stack([np.linspace(-.82,-3.9,40),0*np.linspace(0,1,40)+Y0-.03,np.linspace(1.35,3.02,40)+k*.07]),.055*(1-.3*abs(k)/2),F_('mus',(.74,.24,.22),bump=.4,nscale=9),10)) for k in (-2,-1,0,1,2)]
sb=ball(F_('seb',(.97,.85,.50),bump=.15,coat=.4),3,b=.05); [inst(sb,(x,Y0-.02,z),(0,0,0),(R,.16,R)) for x,z,R in ((1.10,2.35,.24),(1.38,2.05,.30),(1.05,1.92,.25),(1.70,2.36,.27),(1.42,2.52,.24),(1.72,1.92,.23))]
PA=inst(ball(F_('pap',(.96,.56,.52),bump=.3),4,(1,1,1),b=.03)); vm=F_('vs',(.72,.07,.06),coat=.4)
q=np.linspace(0,1,80); VL=inst(tubedr(np.column_stack([np.where(q<.5,-1,1)*.11*np.minimum(1,np.abs(q-.5)*9)*(1+.6*np.sin(q*20)*.3),0*q,-.95+1.55*np.sin(np.pi*q)**.8]),.045,vm,10)); tx=np.linspace(-6,6,80); inst(tubedr(np.column_stack([tx,0*tx+Y0-.05,-4.72+.10*np.sin(tx*1.3)]),.12,vm,12)); inst(tubedr(np.column_stack([tx,0*tx+Y0-.05,-5.06+.10*np.sin(tx*1.3+.4)]),.14,F_('vb',(.24,.22,.52),coat=.4),12)); stk=inst(tubedr(np.column_stack([.05*np.sin(np.linspace(0,5,20)),0*np.linspace(0,1,20)+Y0-.04,np.linspace(-4.7,-3.3,20)]),.05,vm,10))
# matrix cells streaming from the papilla into the hair
NS_,NK=15,6; MX=[(inst(ME[(i+k)%4]),inst(NU),i,k) for i in range(NS_) for k in range(NK)]
# hair
hn,hm=220,25; hth=np.linspace(-np.pi/2-.3,np.pi/2+.3,hm); H=[cmesh(f'hair{i}',np.zeros((hn*hm,3)),grid(hn,hm),np.zeros((hn*hm,3)),vmat('hairm',rough=.32,bump=.12,ns=9,coat=.5,mott=.10)) for i in range(2)]; SCL=.28
BR=A_([.27,.145,.085]); WH=A_([.95,.93,.88])
def shaft(o,z0,z1,R,taper,shift,colf,tr=(0,0,0),tilt=0.,cz=0.,tip=.0):   # taper: length over which the lower end narrows
    hide(o,z1-z0<.02 or R<.01)
    if z1-z0<.02: return
    z=np.linspace(z0,z1,hn); rr=R*(1+.07*(((z-shift)/SCL)%1)); rr=rr*(np.clip((z-z0)/max(taper,.01),0,1)**.8*.86+.14 if taper>0 else 1); rr=rr*(np.clip((z1-z)/max(tip,.01),0,1)**.6 if tip>0 else 1); rr[-1]*=.02 if tip==0 else 1; rr[0]*=.05
    V=np.stack([rr[:,None]*np.sin(hth),Y0+.02-rr[:,None]*np.cos(hth),np.repeat(z[:,None],hm,1)],-1).reshape(-1,3)
    if tilt or any(tr): c,s=math.cos(tilt),math.sin(tilt); X=V[:,0]; Zz=V[:,2]-cz; V=np.column_stack([X*c+Zz*s,V[:,1],-X*s+Zz*c+cz])+A_(tr)
    setv(o,V); cc=np.array([colf(w) for w in z])*(1-.22*(((z-shift)/SCL)%1<.14))[:,None]; setc(o,np.clip(np.repeat(cc,hm,0),0,1))
rm_=beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow('rec',(.98,.78,.20),.35),l=2); TC=[]
if MO!='grow':
    for i in range(30):
        c=lymphocyte(.25,30+i%8,col=(.40,.58,.80),l=4); [inst(rm_,A_([math.cos(a),-.33,math.sin(a)])*.25,(0,np.pi/2-a,0),.28,par=c.e) for a in np.arange(8)*2*np.pi/8]
        ring=i%2; an=-np.pi/2+(-1 if (i//2)%2 else 1)*(.12+.27*(i//4)+.10*ring)*1.15; TC.append((c,an,.36+.46*ring+r.uniform(-.05,.05),r.uniform(0,6),4+3.1*i,1 if math.cos(an)>0 else -1))
gz=ball(glow('gzm',(.98,.34,.22),.7),2); GZ=[(inst(gz),i%30,r.uniform()) for i in range(70)] if MO=='aa' else []
view=std((.4,-13.0,1.1),(0,0,-.05))
def frame(f):
    a=2*np.pi*f/120
    if MO=='grow': b=1.; act=1.; adv=f/120.
    elif MO=='aa': b=1-.62*ss(f,95,190); act=1-ss(f,85,150); adv=f/120.-max(0,f-80)**2/(2*70*120.)*(f<150)-((f-115)/120. if f>=150 else 0)
    else: b=.38+.62*ss(f,35,100); act=ss(f,45,95); adv=0 if f<45 else (min(f,95)-45)**2/(2*50*120.)*1.+max(0,f-95)/120.
    for o,sd in FC: setv(o,dv(b,sd))
    zz=np.linspace(-3.72,ZS-.02,900); rr=ro(zz,b); al=np.r_[0,np.cumsum(np.hypot(np.diff(zz),np.diff(rr)))]; js=0
    for o,n,sd,j in WA:
        s_=al[-1]*(j+.6)/29; z=float(np.interp(s_,al,zz)); R=float(np.interp(z,zz,rr)); dR=float(np.interp(z+.05,zz,rr)-np.interp(z-.05,zz,rr))/.1; t=math.atan(dR); P=A_([sd*(R-.03),Y0-.10,z])
        put(o,P,(0,sd*t,0),(.13,.15,al[-1]/29*.53)); put(n,P+A_([0,-.135,0]),s=(.06,.04,.075)); up=ss(z,1.,3.4); o.color=(*(A_([.90,.60,.62])*(1-up)+A_([.88,.62,.54])*up),1); st=stem(sd,j); hide(n,st)
        if st: put(SC_[js],P+A_([-.13*math.sin(np.pi*(js+.5)/4)*1.0,-.05,0]),(0,sd*t,0),(.17*(1+.04*math.sin(a+js)),.17,.155)); js+=1
    ps=.55+.45*b; put(PA,(0,Y0-.03,ZC-.35*ps-.28*(1-ps)),(0,0,0),(.40*ps,.18,.72*ps)); put(VL,(0,Y0-.22,ZC-.35*ps-.25*(1-ps)),s=(ps,1,ps)); 
    for o,n,i,k in MX:
        u=((k+(adv*2+i*.37)%1)/NK); th=(i-(NS_-1)/2)/((NS_-1)/2)*2.35; Rb=.66*ps+.30*b*((k*0)%1); x0=.60*ps*math.sin(th)*1.02; z0=ZC-.35*ps+.88*ps*math.cos(th); x1=.26*math.sin(th*.62); z1=-.72-.25*math.cos(th*.62); e=u*u*(3-2*u); w=.36*math.sin(np.pi*u)*b*np.sign(th or 1)*abs(math.sin(th))
        p=A_([x0*(1-e)+x1*e+w,Y0-.13-.10*e,z0*(1-u)+z1*u]); s=min(1,5*u+.25)*(1-ss(u,.80,1.))*act; put(o,p,(0,.5*x0,0),A_([.165,.13,.18])*max(s,.001),hide=s<.02); put(n,p+A_([0,-.115*s,0]),s=A_([.075,.05,.085])*max(s,.001),hide=s<.02 or u>.8)
        dk=(1. if MO!='regrow' else ss(f,125,160))*ss(u,.25,.9); o.color=(*(A_([.86,.52,.60])*(1-dk)+BR*1.15*dk+A_([0,0,0])),1)
    sh=adv*2*SCL; bc=lambda z:BR; Zr=-1.12
    if MO=='grow': shaft(H[0],Zr,7.2,.30,0,sh,bc); hide(H[1],True)
    elif MO=='aa':
        k=ss(f,85,150); br=f>=158; g=max(0,f-158)/50.; lift=.25*k+1.75*ss(f,150,186)+6.2*max(0,(f-186)/40.)**1.6; zb=Zr+lift; zt=ZS+.95
        T_=.01+2.7*k; shaft(H[0],zb,7.2 if not br else zt+max(0,lift-.25*k-(0 if f<158 else 0)-1.75*ss(158,150,186)),.30,T_,sh+lift,bc)
        if br: zt0=zt; shaft(H[1],zt0,7.2,.30,0,sh+lift*0+.25*k+1.75*ss(158,150,186),bc,tr=(2.6*g**1.3,0,3.6*g**1.5),tilt=.9*min(g,1.4),cz=zt0)
        else: hide(H[1],True)
    else:
        top=Zr+7.6*ss(f,62,205)**1.0*.92; zc=Zr+(top-Zr)*.52*ss(f,135,228); bl=lambda z:WH*(1-(w:=1/(1+math.exp((z-zc)/.10))))+BR*w if f>135 else WH
        shaft(H[0],Zr,top,.10+.20*ss(f,60,190),0,top,bl,tip=.5); hide(H[1],True)
    for c,an,d,ph,t0,sd in TC:
        zc=ZC-.30*(1-b); R=(1.22 if b>.99 else .62+.60*b)+d; hp=A_([R*math.cos(an)*1.02,Y0-.27,zc+.05+R*1.08*math.sin(an)*(1 if math.sin(an)<0 else 1.35)])
        if MO=='aa': k=ss(f,t0,t0+58)
        else: k=1-ss(f,t0*.75,t0*.75+60)
        st=A_([sd*4.9,Y0-.3,-3.9+.8*math.sin(ph)]); vis=k>.001; c.at(st*(1-k)+hp*k+.03*A_([math.sin(a+ph),0,math.cos(a+ph)])+A_([0,0,-.7*math.sin(np.pi*k)]),(0,3*(1-k)*sd+.15*math.sin(a+ph),0)); hide(c.e,not vis)
    for o,i,u in GZ: c,an,d,ph,t0,sd=TC[i]; g=(f-t0-62)/40.-u; q_=g%1; on=1-ss(f,140,175); R=(.62+.60*b)+d; p=A_([(R-.25-.75*q_)*math.cos(an),Y0-.40,ZC-.30*(1-b)+.05+(R-.25-.75*q_)*1.08*math.sin(an)*(1 if math.sin(an)<0 else 1.35)]); put(o,p,s=.035*min(1,8*q_,5*(1-q_))*on+1e-4,hide=g<0 or on<.02)
