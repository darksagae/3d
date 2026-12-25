# a cut through the skin. Every skin cell rises from the bottom row, flattens, loses its nucleus and is shed.
# MODE=epi: healthy, loops 0..120. MODE=pso: 0..230 growth becomes six times faster. MODE=heal: 0..210 cream, everything flattens again
exec(open(HERE+'/lib.py').read()); MO=os.environ.get('MODE','epi'); r=R3(5); Y0=-1.; z0=-.75; PER=2.4; KX=2*np.pi/PER; W=.40
sfn=dict(epi=lambda t:0*t,pso=lambda t:np.clip(t/110,0,1)**2*(3-2*np.clip(t/110,0,1)),heal=lambda t:1-.95*np.clip((t-45)/140,0,1)**2*(3-2*np.clip((t-45)/140,0,1)))[MO]
TT=np.arange(-160,261); ST=sfn(TT.astype(float)); PH=np.cumsum((1-ST)/120.+ST/24.); PH-=PH[160]; pick=lambda A,t:np.interp(t,TT,A)
LV=8+0*PH if MO=='epi' else (np.minimum(8+np.maximum(PH,0),14) if MO=='pso' else 14-6*(1-ST)); NS=LV+9
def mat(n,**k):   # skin material whose colour is set per object
    m=F_(n,(1,1,1),**k); T=m.node_tree; P=T.nodes['Principled BSDF']; L=[l for l in T.links if l.to_socket==P.inputs['Base Color']]; oi=T.nodes.new('ShaderNodeObjectInfo'); mx=T.nodes.new('ShaderNodeMixRGB'); mx.blend_type='MULTIPLY'; mx.inputs[0].default_value=1
    if L: T.links.new(L[0].from_socket,mx.inputs[1])
    else: mx.inputs[1].default_value=(1,1,1,1)
    T.links.new(oi.outputs['Color'],mx.inputs[2]); T.links.new(mx.outputs[0],P.inputs['Base Color']); return m
KM=mat('kcell',bump=.25,nscale=5,mottled=.10,coat=.2); v_,f_=ico(3); bx=np.sign(v_)*np.abs(v_)**.55; bx/=np.abs(bx).max(0); ME=[data(bx*(1+.05*nz(bx,2.2,i+1))[:,None],f_,KM) for i in range(5)]; NU=ball(F_('nu'),2,b=.05)
g_=lambda x:x*(1.12-.12*x)
amp=lambda s:.20+1.0*s; zB=lambda x,s:z0+amp(s)*np.cos(KX*x)-.10*s
zCf=lambda s:z0+1.75+.95*s; hcf=lambda s:.058+.062*s
def edge(u,x,s,Lv):   # height of the lower edge of slot u above the point x
    b=min(zB(x-W*.55,s),zB(x+W*.55,s),zB(x,s)); H=zCf(s)-b; return b+H*g_(u/Lv) if u<Lv else b+H+hcf(s)*(u-Lv)
C=[]; pm=int(math.ceil(PH[-1]))+1; NC=11
for c in range(-NC,NC+1):
    x=c*W; of=.5*(c%2); top={'epi':20,'pso':19,'heal':26}[MO]
    for i in range(-pm,top+1):
        u=i+of+PH; k=np.nonzero((u>NS)&(ST<.5))[0]; ts=TT[k[0]] if len(k) else 9999
        if MO=='heal' and ts<9999: ts+=8*((c*3)%5)+4*(i%3)
        o=inst(ME[abs(c)%5]); n=inst(NU); C.append((o,n,x,i+of,ts,c,r.uniform(-1,1,3) if MO!='epi' else R3(abs(c)+40).uniform(-1,1,3)))
# bottom row, always there
BA=[(inst(ME[j%5]),inst(NU),j) for j in range(-34,35)]; xs_=np.linspace(-8,8,3000)
# tissue below
nx,nzz=360,70; X=np.linspace(-5,5,nx); U=np.linspace(0,1,nzz); Xg,Ug=np.meshgrid(X,U,indexing='ij')
def dv(s): T=zB(Xg,s)+.02; return np.stack([Xg,np.full_like(Xg,Y0-.17),T+(-6.6-T)*Ug],-1).reshape(-1,3)
V=dv(0); n1=nz(V[:,[0,2]],3,4); cc=np.tile(A_([.93,.68,.62]),(len(V),1))*(1+.06*n1[:,None]); cc=paint(cc,(Ug.ravel()>.62+.02*n1),(.97,.84,.66)); DM=cmesh('derm',V,grid(nx,nzz),np.clip(cc,0,1),vmat('sec',rough=.55,bump=.25,ns=5,coat=.1))
bkp=obj([[-6,-.55,-7],[6,-.55,-7],[6,-.55,1],[-6,-.55,1]],[[0,1,2,3]],F_('bkk',(.86,.56,.52),bump=.2,nscale=3,rough=.6,coat=.05))
collagen(22,(-5.5,5.5),(-1.32,-1.22),(-6.2,-3.75),3,r=(.015,.045),col=(.98,.82,.76))
def tv(P,rad,n=12): T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N); t=np.arange(n+1)/n*2*np.pi; return (P[:,None]+rad*(np.cos(t)[None,:,None]*N[:,None]+np.sin(t)[None,:,None]*B[:,None])).reshape(-1,3)
vm=F_('vs',(.72,.07,.06),coat=.4); vb=F_('vb',(.24,.22,.52),coat=.4); tx=np.linspace(-6,6,90); [inst(tubedr(np.column_stack([tx,0*tx+Y0-.33,z+.07*np.sin(tx*1.7+z)]),R,m,14)) for z,R,m in ((-3.05,.12,vm),(-3.40,.15,vb))]
HP=[(k*PER,obj(np.zeros((90*13,3)),grid(90,13),vm)) for k in (-2,-1,0,1,2)]
def hair(x,s):
    q=np.linspace(0,1,90); a=np.pi*np.clip((q-.40)/.20,0,1); tp=z0+amp(s)-.10*s-.36+.10*s; w=.11+.03*s; zb=-3.05; z=np.where(q<.4,zb+(tp-zb)*q/.4,np.where(q>.6,zb-.35+(tp-zb+.35)*(1-q)/.4,tp+w*np.sin(a))); xx=x-w*np.cos(a)+.07*s*np.sin(z*7+x)*np.clip((z+2.4)/1.2,0,1); return tv(np.column_stack([xx,0*q+Y0-.34,z]),.045+.045*s)
TC=[(lymphocyte(.25,30+i,col=(.40,.58,.80),l=4),(-2.75,-1.95,-.45,.42,1.95,2.85,-1.2,1.2)[i],(-1.0,-1.55,-.75,-1.45,-.95,-1.6,-2.45,-2.5)[i],r.uniform(0,6)) for i in range(8)] if MO!='epi' else []
NN=[]
if MO=='pso':
    for j,xc in enumerate((-1.95,.45,2.65)):
        for q in range(9): NN.append((neutrophil(.155,60+q%4,l=3),j*0+(xc//PER+(1 if xc%PER>PER/2 else 0))*PER,xc+(q%3-1)*.27+.13*((q//3)%2),.10+.22*(q//3),100+7*q+5*j))
CR=None
if MO=='heal':
    CR=obj(np.zeros((200*30,3)),grid(200,30),F_('cream',(.98,.97,.93),rough=.2,bump=.1,coat=.7)); DR=[(inst(ball(glow('st',(.98,.55,.16),.35),2)) if i%2 else inst(ball(glow('vd',(.98,.86,.25),.35),2)),r.uniform(-3.3,3.3),r.uniform(),r.uniform(1.0,3.4),r.uniform(0,6)) for i in range(80)]
view=std((.4,-13.0,1.3),(0,0,-.05)); LC=A_([[.60,.38,.36],[.92,.64,.58],[.97,.74,.64],[.98,.84,.70],[.99,.93,.84]])
def col(u,Lv,s): q=u/Lv; k=[0,.12,.55,.93,1.08]; c=A_([np.interp(q,k,LC[:,j]) for j in range(3)]); return c*(1-.0*s) if q<1 else c*(1-s*.75)+A_([.93,.93,.92])*s*.75
def frame(f):
    a=2*np.pi*f/120; s=float(sfn(np.float64(f))); ph=pick(PH,f); Lv=pick(LV,f); setv(DM,dv(s))
    for o,n,x,i,ts,c,q in C:
        u=i+ph; tf=min(f,ts); U_=i+pick(PH,tf); S_=float(sfn(np.float64(tf))); L_=pick(LV,tf); on=U_>=0
        if not on: hide(o,True); hide(n,True); continue
        z1=edge(U_,x,S_,L_); z2=edge(U_+1,x,S_,L_); h=z2-z1; dead=ss(U_,L_-1.2,L_+.3); w=W*.5*(1.10+.62*dead); p=A_([x,Y0-.03*(c%2),(z1+z2)/2]); g=0.
        if f>ts: g=(f-ts)/110.; p=p+A_([.5*q[0]*g+.12*math.sin(5*g+q[1]*3)*min(1,4*g),-.5*g,5.2*(1+.45*math.sin(c*2.3))*g**1.4])
        gone=p[2]>6.6 or g>1.95; ro=(1.8*q[2]*g,3.*q[1]*g,0); put(o,p,ro,(w,.17,h*.5*(1.02+.25*dead)),hide=gone); o.color=(*col(U_,L_,S_),1)
        if gone: hide(n,True); continue
        kn=1-ss(U_,L_-1.3,L_+.2)*(1-.55*S_); put(n,p+A_([0,-.155-.012*dead*S_,0]),ro,(min(.095,.09+.03*dead)*kn**.5+1e-4,.05*kn+1e-4,min(.095,h*(.36+.10*dead*S_))*kn**(1-.7*S_)+1e-4),hide=kn<.03 or g>0)
    zb=zB(xs_,s); al=np.r_[0,np.cumsum(np.hypot(np.diff(xs_),np.diff(zb)))]; al-=al[1500]
    for o,n,j in BA:
        x=float(np.interp(j*.27,al,xs_)); hide(o,abs(x)>4.6); hide(n,abs(x)>4.6)
        if abs(x)>4.6: continue
        t=math.atan(-amp(s)*KX*math.sin(KX*x)); dvv=max(0,math.sin(f*(2*np.pi/120)*(1 if MO=='epi' else 1+2*s*0)+j*2.4))**6; p=A_([x-.13*math.sin(t),Y0-.20,zB(x,s)+.13*math.cos(t)]); put(o,p,(0,-t,0),(.145*(1+.10*dvv),.15,.19*(1+.12*dvv))); o.color=(.60,.38,.36,1); put(n,p+A_([0,-.135,0]),(0,-t,0),(.075*(1+.5*dvv),.045,.10))
    for x,o in HP: setv(o,hair(x,s))
    for c,x,z,q in TC:
        k=ss(f,20+8*q,90+8*q) if MO=='pso' else 1-ss(f,70+9*q,150+9*q); gr=ss(k,0,.12); c.at(A_([x+.05*math.sin(a+q),Y0-.42,-3.1*(1-k)+z*k+.05*math.cos(a+q)]),(0,.2*math.sin(a+q)+2*(1-k),0),sc=max(gr,.001)); hide(c.e,gr<.01)
    for c,xp,x,dz,t0 in NN:
        k=ss(f,t0,t0+55); gr=ss(f,t0-2,t0+8); tip=z0+amp(s)-.55; end=zCf(s)+dz+hcf(s)*max(0,ph-pick(PH,t0+55)); q=A_([xp*(1-k)+x*k,Y0-.36,tip*(1-k)+end*k]); c.at(q,(0,2*(1-k),0),sc=max(gr,.001)); hide(c.e,gr<.01)
    if CR is not None:
        zt=np.array([edge(26.6+pick(PH,min(f,60)),x,1.,14.) for x in np.linspace(-4.6,4.6,40)]).mean(); xx=np.linspace(-4.6,4.6,200); on=ss(f,2,30)*9.4-4.7; th=.30*(1-ss(f,45,105)); e=np.clip((on-xx)/.5,0,1)**.5*th; t=np.linspace(0,np.pi,30); Xx=np.repeat(xx[:,None],30,1); w_=(1+.18*np.sin(xx*3.1)+.10*np.sin(xx*7+1))
        setv(CR,np.stack([Xx,Y0-.25*np.cos(t)[None]*np.minimum(1,e*8)[:,None]*0+(-.28+.9*np.linspace(0,1,30))[None]*np.ones((200,1)),zt-.16+(e*w_)[:,None]*np.sin(t)[None]**.6],-1).reshape(-1,3)); hide(CR,th<.012 or f<3)
        for o,x,u,zz,q in DR: g=(f-34-60*u)/70.; k=min(max(g,0),1); put(o,(x+.10*math.sin(6*k+q),Y0-.32,(zt-.05)*(1-k)+(z0+zz*.75)*k),s=.045*min(1,8*k)*(1-ss(f,130,170))+1e-4,hide=g<=0 or f>=170)
