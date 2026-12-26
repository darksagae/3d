# knee cut open from the front (0-160): a small vessel in the lining breaks (14-24), blood fills the space (20-130), the pouch swells and the lining turns angry red (90-160)
exec(open(HERE+'/lib.py').read()); r=R3(2); NX,NZ=520,640; X=np.linspace(-3.7,3.7,NX); Z=np.linspace(-5.6,6.4,NZ); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); x=Xg.ravel(); z=Zg.ravel()+.35; P=np.column_stack([x,z]); n1=nz(P,2.4,3); n2=nz(P,8,5)
def smin(a,b,k): h=np.clip(.5+.5*(b-a)/k,0,1); return b*(1-h)+a*h-k*h*(1-h)
ell=lambda cx,cz,a,b:(np.sqrt(((x-cx)/a)**2+((z-cz)/b)**2)-1)*min(a,b)
box=lambda x0,x1,z0,z1,rr:(lambda dx,dz:np.hypot(np.maximum(dx,0),np.maximum(dz,0))+np.minimum(np.maximum(dx,dz),0)-rr)(np.abs(x-(x0+x1)/2)-(x1-x0)/2+rr,np.abs(z-(z0+z1)/2)-(z1-z0)/2+rr)
# thigh bone: shaft that widens into two rounded knuckles with a notch; shin bone: flat top with a middle ridge; negative = inside
fem=smin(np.maximum(np.abs(x)-(.78+1.05*np.exp(-np.clip(z-1.0,0,None)/1.15)),1.0-z),smin(ell(-1.12,1.05,1.12,1.02),ell(1.12,1.05,1.12,1.02),.25),.30); fem=np.maximum(fem,-(np.sqrt((x/.40)**2+((z-.05)/.72)**2)-1)*.4); fem=np.maximum(fem,-(z-0.0)); 
top=-.42+.24*np.exp(-(x/.26)**2)-.05*np.cos(x*1.4); tib=np.maximum(z-top,np.abs(x)-(.74+1.42*np.exp(-np.clip(-z-.55,0,None)/1.0))); fib=np.maximum(np.abs(x+2.32+.05*z)-.30,z+1.35); fib=np.maximum(fib,-(z+9))
CART=.17
def caps(sw): # pouch that holds the joint, sw = swelling 0..1
    a=2.42+.50*sw*np.exp(-((z-1.15)/1.5)**2)+.22*sw; b=3.0+.35*sw; return (np.sqrt(np.abs(x/a)**2.6+np.abs((z-.72)/(b*np.where(z>.72,1.,.50)))**2.6)-1)*2.0
tex=np.minimum(np.abs(np.sin(x*8+z*3+1.3*n1)),np.abs(np.sin(z*8.4-x*3.1+1.2*n1+1))); trab=sm((.34-tex)/.14); bvm=vmat('jf',rough=.45,bump=.22,ns=7,coat=.25); OB=[None]
def layer(f):
    sw=ss(f,30,135); fl=ss(f,20,128); an=ss(f,80,155); C=caps(sw); W=2.95+.42*sw*np.exp(-((z-1.0)/1.7)**2)+.05*np.sin(z*1.1)
    c=A_([.93,.78,.46])*(1+.05*n1)[:,None]; c=paint(c,np.abs(np.sin(x*5+1.2*n1))*np.abs(np.sin(z*5+1.4*n2))<.07,(.84,.60,.36))
    mus=(np.abs(x)<W-.42)*((z>1.9)+(z<-1.7)); c=paint(c,mus,A_([.62,.18,.16])*(1+.10*np.sin(x*26+n1))[:,None]); c=paint(c,np.abs(x)>W-.13,(.66,.42,.30)); c=paint(c,np.abs(x)>W-.05,(.44,.25,.17))
    th=.13+.07*sw; c=paint(c,sm((th-C)/.03),(.90,.83,.72)); syn=(C<0); c=paint(c,sm(-C/.03),A_([.88,.50,.44])*(1-an)+A_([.72,.13,.12])*an); d=.17+.10*an; cav=sm((-C-d*(1+.25*np.sin(np.arctan2(z-.7,x)*26+n1)))/.03)
    fluid=A_([.93,.80,.60])[None]*np.ones((len(x),1)); src=A_([2.02+.30*sw,1.62]); dist=np.hypot(x-src[0],(z-src[1])*.9)+.30*n1; low=(-1.4+5.2*fl) ; red=np.maximum(sm((fl*5.6-dist)/.35),0); red=np.clip(red*sm((f-15)/8.),0,1); bl=A_([.48,.025,.03])*(1+.10*n2)[:,None]; c=c*(1-cav[:,None])+(fluid*(1-red[:,None])+bl*red[:,None])*cav[:,None]
    li=np.minimum(np.abs(x-0.1*z)-.13,9)*1.; lig=(np.abs(x-.30*(z-.2))<.11)*(z>-.35)*(z<.72); c=paint(c,lig,(.92,.86,.74))
    # menisci
    for s_ in (-1,1): m=np.maximum(np.abs(z+.20)-.19*np.clip((np.abs(x)-.95)/.9,0,1),np.maximum(.95-x*s_,x*s_-1.98)); c=paint(c,sm(-m/.03),(.80,.82,.78))
    fc=np.maximum(fem-CART,z-1.75); rough=.05*an*nz(P,11,8); c=paint(c,sm(-(fc+rough*(fc>-.12))/.02),A_([.80,.88,.92])*(1-.22*an)); tc=np.maximum(tib-CART*.9,-(z+.85)); c=paint(c,sm(-tc/.02)*(np.abs(x)<2.15),A_([.80,.88,.92])*(1-.22*an))
    red_=A_([.78,.42,.34]); sp=red_[None]*(1-trab[:,None])+A_([.95,.87,.70])[None]*trab[:,None]
    for B in (fem,tib,fib): c=paint(c,sm(-B/.02),(.95,.89,.76)); c=paint(c,sm((-B-.09)/.03),sp)
    ex=np.where((fem<0)|(tib<0),.10,0)+np.where(fc<0,.05,0)-.16*cav*(fem>CART)*(tib>CART)+.03*n1; return np.clip(c,0,1),ex,W
c,ex,W=layer(0); G=grid(NX,NZ); OB=cmesh('knee',np.column_stack([x,-1.0-ex,Zg.ravel()]),G,c,bvm)
# legs round behind the cut: skin
sk=F_('skin',(.40,.23,.155),rough=.55,bump=.25,nscale=6,coat=.05); TH=np.linspace(0,np.pi,60); SKN=obj(np.zeros((60*NZ//4,3)),grid(60,NZ//4)[:,::-1],sk); zs=np.linspace(-5.6,6.4,NZ//4)
RM=rbcd(.085); JT=[(inst(RM),i,r.uniform(0,6,3),r.normal(0,1,2)) for i in range(70)]
view=std((.8,-15.5,1.2),(0,0,.35),fs=6)
def frame(f):
    c,ex,W=layer(f); sw=ss(f,30,135); Wz=2.95+.42*sw*np.exp(-((zs+.35-1.0)/1.7)**2)+.05*np.sin((zs+.35)*1.1); lim=np.interp(z,zs+.35,Wz); xx=np.sign(x)*np.minimum(np.abs(x),lim); setv(OB,np.column_stack([xx,-1.0-ex,Zg.ravel()])); setc(OB,c)
    setv(SKN,np.stack([(np.cos(TH)[:,None]*Wz[None]),-1.0+np.sin(TH)[:,None]*Wz[None]*.95,np.tile(zs,(60,1))],-1).reshape(-1,3))
    s0=A_([2.10+.30*sw,1.62-.35])
    for o,i,rt,v in JT:   # red cells spurt from the broken vessel while the space fills
        d=(f-16-i*.55)%38; on=f>16+i*.55 and f<128; u=d/38.; a=2.0+.28*v[0]; put(o,(s0[0]-.10+math.cos(a)*.75*u**.7,-1.02-.05*abs(v[1]),s0[1]+math.sin(a)*1.15*u**.7-.35*u*u),rt+f*.06,s=min(1,u*6)*min(1,(1-u)*4)+1e-3,hide=not on)
