# lower end of the oesophagus, opened from the front; stomach below. 0-110 the veins under the lining swell and twist; 120-240 one bursts and bleeds downward
exec(open(HERE+'/lib.py').read()); r=R3(4); view=std((.3,-13.2,1.6),(0,0,-.35)); NU,NZ=420,680
u=np.linspace(-1.62,1.62,NU); z=np.linspace(-10.5,6.6,NZ); U,Z=np.meshgrid(u,z,indexing='ij'); ZL=-2.35+.22*np.sin(U*7)+.10*np.sin(U*17+1)     # the zigzag line where the stomach lining begins
flare=lambda z:2.25+2.6*sm((-z-2.6)/3.2)**1.1; ET=sm((1.62-np.abs(U))/.22); RR=flare(Z); st=sm((ZL-Z)/.10+.5)
lin=vmat('lin46',rough=.36,bump=.10,ns=6,coat=.4,mott=.08); mus=F_('mus',(.60,.20,.17),bump=.5,nscale=6,mottled=.2)
fold=.10*np.sin(U*11+.5*np.sin(Z*.8))*(1-st)*.6+.22*st*np.abs(np.sin(U*7+.8*np.sin(Z*1.3)))   # long folds above, thick folds in the stomach
fold=fold*ET
VN=[(-1.12,.17,1.0),(-.52,.21,2.3),(.10,.25,.4),(.70,.20,3.6),(1.22,.17,5.1)]; pz=lambda k,z,s:VN[k][0]+s*(.17*np.sin(z*1.9+VN[k][2])+.08*np.sin(z*4.3+2*VN[k][2])); BZ=.55; BK=2; NS=nz(np.stack([U*2,Z],-1).reshape(-1,2),1.6,3).reshape(U.shape); N2=nz(np.stack([U*2,Z],-1).reshape(-1,2),7,5).reshape(U.shape)
S=obj(np.zeros((NU*NZ,3)),grid(NU,NZ),lin); S.data.color_attributes.new('c','FLOAT_COLOR','POINT')
OUTR=obj(np.stack([(RR+.42)*np.sin(U),(RR+.42)*np.cos(U)-.0,Z],-1).reshape(-1,3),grid(NU,NZ)[:,::-1],mus)
for s_ in (0,NU-1):   # cut edges, in layers
    a=np.stack([RR[s_]*np.sin(u[s_]),RR[s_]*np.cos(u[s_]),z],-1); d=A_([np.sin(u[s_]),np.cos(u[s_]),0]); sg=1 if s_ else -1
    for w0,w1,m in ((0,.10,F_('muc',(.86,.56,.48),coat=.3)),(.10,.24,F_('subm',(.90,.74,.62),bump=.3)),(.24,.42,mus)): tube(a+d*(w0+w1)/2+A_([0,-.0,0]),(w1-w0)/2*1.08,m,10)
def field(s):
    h=0*U; w=0*U
    for k,(c,wd,ph) in enumerate(VN):
        am=s*(.40+.22*np.sin(Z*2.7+ph)+.10*np.sin(Z*5.1+2*ph))*sm((Z+4.6)/2.2)*sm((5.6-Z)/3.4); d=(U-pz(k,Z,.25+.75*s))/(wd*(.55+.45*s)); g=np.exp(-d**2*1.1); h=np.maximum(h,am*np.sqrt(np.clip(g,0,1))); w=np.maximum(w,g*sm((Z+4.6)/2.2)*sm((5.6-Z)/3.4))
    return h*ET,w
rc=rbcd(.115); RB=[]
for i in range(620): RB.append((inst(rc),r.uniform(),r.normal(0,1,3),r.uniform(0,6,3),r.uniform(.75,1.25)))
h1,_=field(1.); bu=float(pz(BK,A_([BZ]),1.)[0]); iu=np.argmin(abs(u-bu)); iz=np.argmin(abs(z-BZ)); hB=h1[iu,iz]; RB_=flare(A_([BZ]))[0]-hB; B0=A_([RB_*math.sin(bu),RB_*math.cos(bu),BZ])
def wallp(uu,zz,off): R_=flare(A_([zz]))[0]-off-.10; return A_([R_*math.sin(uu),R_*math.cos(uu),zz])
def frame(f):
    s=ss(f,4,108); pul=.035*math.sin(2*np.pi*f/30)*s; h,w=field(s*(1+pul)); op=ss(f,120,132); low=ss(f,140,235); h=h*(1-.12*low)
    dB=np.sqrt(((U-bu)*RB_)**2+(Z-BZ)**2); tip=ss(f,96,120); h=h+.12*tip*np.exp(-(dB/.17)**2)-op*.30*np.exp(-(dB/.10)**2)
    q=RR-fold*(1-.6*np.clip(h/.3,0,1))-h; setv(S,np.stack([q*np.sin(U),q*np.cos(U),Z],-1).reshape(-1,3))
    c=np.broadcast_to(A_([.84,.50,.43]),(U.size,3))*(1+.05*NS.ravel()+.02*N2.ravel())[:,None]; c=paint(c,st.ravel(),(.72,.24,.19)); c=paint(c,(w**.7*(.22+.76*s)*(1-.6*st)).ravel(),(.24,.10,.34)); c=paint(c,(np.exp(-(dB/.16)**2)*tip*.85).ravel(),(.62,.05,.07)); c=paint(c,(np.exp(-(dB/.085)**4)*op).ravel(),(.16,.0,.01))
    run=ss(f,130,190); zlow=BZ-.05-7.2*run; tr=np.exp(-((U-bu-.05*np.sin(Z*2.2))/(.10+.05*np.clip(BZ-Z,0,4)))**4)*(Z<BZ)*sm((Z-zlow)/.5); c=paint(c,(tr*.85*(run>0)).ravel(),(.46,.02,.03)); setc(S,np.clip(c,0,1))
    for o,k0,n,rt,v in RB:
        t=(f-122)/62.-k0; k=t%1; t0=k*62*v/30.; g=ss(f,122,150)
        x=B0[0]+n[0]*.20*t0**.6+.28*t0; y=B0[1]-1.55*t0*.8*(1 if t0<1 else 1/t0**.3)+n[1]*.10*t0; zz=BZ+.35*t0-1.7*t0**2+n[2]*.10*t0
        put(o,(x,y,zz),rt+f*.16*A_([v,.6,.3]),s=min(1,8*k)*(1 if zz>-7 else .001)+1e-3,hide=t<0 or (k0>g*1.001 and t<1) and t<0)
