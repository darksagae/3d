# spinal anaesthesia, drawn head up. 0-219: the needle enters below the end of the cord, the medicine (blue) spreads round the nerve roots, their signals fade out
exec(open(HERE+'/lib.py').read()); DN=False; SBK=True; q=R3(4)
X=np.linspace(-4.2,1.62,330); Z=np.linspace(-6.2,6.2,560); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); x,z=Xg.ravel(),Zg.ravel(); H=1.95; LV=[3.45,1.50,-.45,-2.40,-4.35,-6.3,5.4]; n1=nz(np.column_stack([x,z]),1.3,3); n2=nz(np.column_stack([x,z]),5,4)
CXx=lambda z:-1.42+.05*np.sin(z*.7); RC=.40
c=np.tile(A_([.62,.24,.20]),(len(x),1))*(1+.10*n1)[:,None]   # soft tissue
fat=sm((x-.86-.03*n1)/.04); c=paint(c,fat,(.93,.76,.42)); c=paint(c,sm((x-1.36)/.02),(.42,.22,.14)); c=paint(c,np.exp(-((x-.86)/.05)**2),(.90,.84,.76))
rb=lambda cx,cz,a,b,p=5:(np.abs((x-cx)/a)**p+np.abs((z-cz)/b)**p)**(1/p)
for zc in LV:
    zc_=zc+.05*n1*0; c=paint(c,1-sm((rb(-2.95,zc,1.05,.66)-.97)/.04),(.90,.80,.62)); c=paint(c,(1-sm((rb(-2.95,zc,.97,.58)-.95)/.05))*np.clip(.55+.5*n2,0,1)*.55,(.74,.34,.26))
    d=zc-H/2; c=paint(c,1-sm((rb(-2.95,d,1.03,.27,4)-.96)/.05),(.80,.82,.84)); c=paint(c,1-sm((rb(-2.95,d,.42,.15,2)-.9)/.15),(.62,.74,.84))
    u=(x+.02); sl=z-(zc-.42-.30*u); s_=np.maximum(np.abs(u)/.86,np.abs(sl)/(.40+.05*u)); c=paint(c,1-sm((s_-.95)/.05),(.92,.82,.64)); c=paint(c,(1-sm((s_-.80)/.06))*np.clip(.5+.5*n2,0,1)*.5,(.76,.38,.28))
    c=paint(c,(1-sm((np.maximum(np.abs(u)/.84,np.abs(z-(zc-.42-H/2-.30*u))/.44)-.95)/.06))*.8,(.84,.66,.52)); c=c*(1-.10*((np.abs(u)<.8)&(np.abs(z-(zc-.42-H/2-.30*u))<.42))*(np.sin(z*40+u*20)>0))[:,None]
can=np.abs(x-CXx(z))<RC; c=paint(c,np.exp(-((np.abs(x-CXx(z))-RC-.05)/.05)**2),(.74,.66,.70)); F=grid(330,560); F=F[~can[F].all(1)]; cmesh('sec',np.column_stack([x,0*x,z]),F,np.clip(c*(1+.04*n2)[:,None],0,1),vmat('sec',rough=.48,bump=.14,ns=8,coat=.25,mott=.06))
sk=F_('skn2',(.36,.19,.12),bump=.2,nscale=5,coat=.2); yy=np.linspace(0,4,20); SB=np.stack([np.full((560,20),1.62),np.repeat(yy[None],560,0),np.repeat(Z[:,None],20,1)],-1).reshape(-1,3); obj(SB,grid(560,20)[:,::-1],sk)
ag=np.linspace(0,np.pi,40); zz=np.linspace(-6.2,6.2,200); dm=vmat('dsac',rough=.35,bump=.15,ns=5,coat=.5,mott=.08); T=np.stack([CXx(zz)[:,None]+(RC+.03)*np.cos(ag)[None],(RC*1.35)*np.sin(ag)[None]+0*zz[:,None],np.repeat(zz[:,None],40,1)],-1).reshape(-1,3); SAC=cmesh('sac',T,grid(200,40),np.tile(A_([.70,.56,.62]),(len(T),1)),dm)
nm=vmat('rtv',rough=.4,bump=.1,ns=6,coat=.4,mott=.05); rcol=A_([.95,.84,.58]); cm=F_('cordm',(.92,.78,.60),coat=.4,bump=.15); zc=np.linspace(6.2,2.65,60); inst(tubedr(np.column_stack([CXx(zc),0*zc+.18,zc]),.20*np.clip((zc-2.60)/1.2,.03,1)**.6,cm,20))
RT=[]; t=np.linspace(0,1,90)
for i in range(11): x0=q.uniform(-.24,.24); y0=q.uniform(.02,.42); z0=q.uniform(2.9,4.4); RT.append((cmesh('rt',np.zeros((90*9,3)),grid(90,9),np.tile(rcol,(810,1)),nm),x0,y0,z0,q.uniform(0,6.28),q.uniform(.026,.040)))
def rootv(x0,y0,z0,ph,r,f,push,bw):
    zz=z0+(-6.2-z0)*t; xx=CXx(zz)+x0*np.minimum(1,t*6)+.025*np.sin(zz*1.3+ph+f*bw); g=np.exp(-((zz-NZ)/.50)**2); xx=xx+push*g*(-.16 if x0<.02 else -.02)*0+push*g*(-.10-.10*(x0>0)); yy=y0+push*g*(.16 if y0>.15 else -.0)+.02*np.cos(zz*1.1+ph); a=np.linspace(0,2*np.pi,9); return np.stack([xx[:,None]+r*np.cos(a),yy[:,None]+r*np.sin(a),np.repeat(zz[:,None],9,1)],-1).reshape(-1,3)
NZ=-1.62; ND=empty(); st=F_('steel',(.62,.66,.70),rough=.18,coat=.8,mottled=.02,bump=0); hb=F_('hub',(.20,.45,.70),rough=.3,coat=.6,mottled=.02,bump=0)
nd=np.linspace(0,1,40); NL=3.12; inst(tubed(np.column_stack([NL*nd,0*nd,0*nd]),.036,st,12),par=ND); inst(tubed([[NL,0,0],[NL+.18,0,0],[NL+.44,0,0]],.115,hb,16),par=ND); inst(tubed([[-.10,0,-.02],[0,0,.0]],.018,st,8),par=ND)
gl=see('gls',(.86,.93,.98),.22,rough=.03,coat=1.); MX=2.36; MZ0,MZ1=NZ+.16,4.6; a=np.linspace(0,2*np.pi,24); MT=inst(tubed([[0,0,MZ0-NZ],[0,0,1.5],[0,0,MZ1-NZ]],.115,gl,20)); mk=F_('mark',(.90,.92,.94),bump=0); MK=[inst(tubed([[-.13,-.10,MZ0-NZ+.5*i],[.13,-.10,MZ0-NZ+.5*i]],.012 if i%2 else .022,mk,6)) for i in range(12)]
fc=(.80,.76,.50) if not DN else (.58,.80,.94); fl=F_('csfl',fc,rough=.08,coat=1.,bump=0,mottled=.02); COL=obj(np.zeros((2*24,3)),grid(2,24),fl); CT=inst(ball(fl,3,(1,1,.35)))
vial=inst(data(np.concatenate([np.column_stack([R*np.cos(a),R*np.sin(a),0*a+z_]) for R,z_ in ((0,-.7),(.30,-.7),(.33,-.66),(.33,.55),(.305,.55),(.305,-.62),(0,-.63))]),grid(7,24)[:,::-1],gl),(MX,0,-3.55)); VF=obj(np.zeros((3*24,3)),grid(3,24),fl); DP=[inst(ball(fl,3,(1,1,1.25))) for _ in range(5)]
pt=ball(see('csfp',(.70,.88,1.),.55,rough=.05,coat=1.) if DN else see('csfq',(.88,.84,.60),.6,rough=.1,coat=.8),2); PT=[(inst(pt,s=q.uniform(.018,.034)),q.uniform(-.3,.3),q.uniform(.0,.35),q.uniform(-6,6),q.uniform(0,6.28)) for _ in range(90)]; yb=ball(F_('yst',(.80,.70,.44),coat=.5),2); cpb=ball(see('ycp',(.92,.95,1.),.25,coat=.8),3)
YE=[(inst(yb,s=.045),inst(cpb,s=.10),q.uniform(-.27,.27),q.uniform(-.02,.25),q.uniform(-5.5,2.2),q.uniform(0,6.28)) for _ in range(26 if DN else 0)]
lm_=molecule('lidocaine',(.32,.62,.92),.036,r=.8,b=.3); LD=[(inst(lm_),q.uniform(-.27,.27),q.uniform(-.06,.05),q.uniform(-1,1),q.uniform(0,6,3),q.uniform()) for _ in range(46)]
sy=inst(tubed([[0,0,0],[.9,0,0]],.20,gl,20)); syf=F_('syf',(.40,.66,.92),rough=.1,coat=1.,bump=0); syl=inst(tubed([[0,0,0],[.84,0,0]],.165,syf,16)); syp=inst(tubed([[0,0,0],[1.2,0,0]],.10,F_('plg',(.88,.90,.92),bump=0),12))
rs=ball(glow('rsp',(1.,.62,.20),2.4),2); RS=[(inst(rs),i%11,i//11) for i in range(33)]
view=std((.25,-12.7,.6),(-.45,0,-.15),fs=2.6)
def frame(f):
    if DN: tip=1.; push=1.; h=5.55-3.95*ss(f,34,168); run=f>20
    else: tip=(ss(f,6,30)*.42+ss(f,32,52)*.36+ss(f,52,62)*.22)*1.; push=ss(f,48,62); h=0; run=False
    x_=MX+1.6-(MX+1.6-(-1.36))*tip; put(ND,(x_,-.03,NZ)); hx_=x_+NL+.44; view((.25,-12.7,.6),(-.45,0,-.15))
    k=0.; dx=0; hide(MT,True); [hide(m,True) for m in MK]; X0=hx_-.25
    h=max(h,.001); V=np.concatenate([np.column_stack([X0+.088*np.cos(a),-.03+.088*np.sin(a),0*a+z_]) for z_ in (NZ+.10,MZ0+h)]); setv(COL,V); hide(COL,h<.02); put(CT,(X0,-.03,MZ0+h),s=.088,hide=h<.02)
    for o,x0,y0,z0,ph,r in RT: setv(o,rootv(x0,y0,z0,ph,r,f,push,.05)); zz=np.repeat(z0+(-6.2-z0)*t,9); k_=np.clip(ss(f,84,190)*1.15-np.abs(zz-NZ+.2)/6.5,0,1)*3; setc(o,paint(np.tile(rcol,(810,1)),np.clip(k_,0,1)*.80,(.30,.34,.46))); o.data.update()
    hide(vial,True); n=0; lv=0
    per=22 if not DN else 16; st_=154 if not DN else 22
    for j,o in enumerate(DP):
        u=(f-st_-per*j)/per; m=math.floor(u/5.) if u>=0 else 0; w=(u-5*m) if u>=0 else -1; g=np.clip(w,0,.45)/.45; fall=max(0,w-.45)/.5; ok=0<=w<=.97; put(o,(X0+.12,-.03,NZ-.14-.05*g-1.75*min(fall,1)**2),s=.075*g**.5+1e-3,hide=True)
    lv=np.clip((f-st_-per)/(230. if not DN else 190.),0,1)*.95; zt=-3.55-.62+max(lv,.004); V=np.concatenate([np.column_stack([X0+.12+R*np.cos(a),R*np.sin(a),0*a+z_]) for R,z_ in ((.30,-3.55-.62),(.30,zt),(0,zt))]); setv(VF,V); hide(VF,True)
    for o,x0,y0,z0,ph in PT: zf=((z0+6-f*.012)%12)-6; put(o,(CXx(zf)+x0+.03*math.sin(f*.05+ph),y0,zf),hide=zf>5.9)
    for y1,y2,x0,y0,z0,ph in YE: p=(CXx(z0)+x0+.03*math.sin(f*.04+ph),y0,z0+.05*math.cos(f*.035+ph)); put(y1,p); put(y2,p)

    u=ss(f,70,112); hx=x_+NL+.42; put(sy,(hx,-.03,NZ)); put(syl,(hx+.03,-.03,NZ),s=(max(1-u,.02),1,1)); put(syp,(hx+.86-.80*u,-.03,NZ))
    for o,x0,y0,dz,h,v in LD: t0=74+34*v; a_=ss(f,t0,t0+10); e=1-math.exp(-max(f-t0,0)/42.); zf=NZ+dz*4.0*e-.25*e; put(o,(CXx(zf)+x0*min(1,.25+e*3)+.03*math.sin(f*.05+h[0]),y0-.02,zf+.04*math.sin(f*.04+h[1])),h+f*.01,s=max(a_,.01),hide=f<=t0)
    for o,i,j in RS:   # pain signals climb the roots until the medicine reaches them
        w=((f+j*36+i*9)%108)/90.; z_=-5.8+8.4*w; x0,y0,z0,ph=RT[i][1:5]; bl=np.clip(ss(f,84,190)*1.15-abs(z_-NZ+.2)/6.5,0,1)*3; bl=max(bl,1-ss(f,0,1)*0-1); st=ss(f,96,150)*(z_>NZ-1.6-ss(f,96,190)*2.); r_=.050*math.sin(np.pi*np.clip(w,0,1))**.4*(1-min(1,bl))*(1-st); put(o,(CXx(z_)+x0+.025*math.sin(z_*1.3+ph+f*.05),y0-.05,z_),s=max(r_,1e-3),hide=w>1 or r_<.006 or z_>z0-.2)