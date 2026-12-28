# small vessel with high sugar. 0-95 sugar sticks to the red cells, one old cell breaks up; 95-240 lining cells die, the wall thickens, the way narrows, fluid and a few red cells leak
exec(open(HERE+'/lib.py').read()); r=R3(14); T=Tube(x=(-6.5,6.5),z=.75,y=0,wall=.16,m2=F_('bmz',(.90,.72,.58),bump=.3,nscale=5)); sp=2.05; N=7; me=rbcd(.62); gm=glucd(.052); RB=[]
for i in range(N*2):
    e=empty(); inst(me,par=e); B=[]
    for j in range(13): k=r.integers(len(_Xr)); p=_Xr[k]*.62; n=A_([p[0]*.35,p[1]*.35,p[2]]); n/=np.linalg.norm(n)+1e-6; B.append(inst(gm,p+n*.055,r.uniform(0,6,3),par=e))
    RB.append((e,B,i,r.uniform(0,6,3),r.uniform(0,2*np.pi)))
G=[(inst(gm),r.uniform(),r.uniform(-1,1,3)) for _ in range(66)]
en=F_('ecn',(.42,.16,.34),bump=.3); ec=F_('ec1',(.86,.40,.32),bump=.3); XE=np.arange(-5.6,5.7,1.25); EN=[]
for s_ in (1,-1):
    for i,x in enumerate(XE): x=x+.4*(s_<0); EN.append((inst(ball(ec,3,(.58,.20,.075),b=.05,seed=i)),inst(ball(en,3,(.20,.12,.07))),x,s_,r.uniform()))
pc=F_('per',(.38,.50,.62),bump=.35); PE=[(inst(ball(pc,4,(.50,.22,.15),b=.06,seed=i)),x,s_,r.uniform()) for i,(x,s_) in enumerate(((-2.3,1),(.4,1),(2.9,1),(-1.1,-1),(1.7,-1),(-4.8,1),(4.6,-1),(-4.0,-1),(5.4,1)))]
lk=ball(see('lek',(.98,.82,.36),.62,rough=.12,coat=.8),2,(.09,)*3); al=blob(F_('alb',(.96,.80,.40),coat=.3),5,.11,3); LK=[(inst(lk if i%3 else al),r.choice([-1.4,1.0,2.2]),r.choice([-1,1],p=[.75,.25]),r.uniform(),r.normal(0,1,3)) for i in range(80)]
ES=[(inst(rbcd(.40)),x,r.normal(0,1,3),t) for x,t in ((-1.4,170),(1.0,186),(2.2,202),(-1.3,216))]
fr=[(inst(ball(RBCM(),3,(.20,.13,.10),b=.15,seed=i)),r.normal(0,1,3)) for i in range(6)]
ti=lambda x,z,d:paint(np.tile(A_([.74,.42,.38]),(len(x),1))*(1+.10*nz(np.column_stack([x,z]),1.6,5))[:,None],np.abs(np.sin(z*2.6+.9*np.sin(x*.8)+.3*nz(np.column_stack([x,z]),2,8)))<.12,(.88,.66,.58)); section((-6.5,6.5),lambda x,y:0*x+8,-8,ti,y=2.6,nx=420,nz_=420,back=3.)
view=std((.5,-13.0,2.2),(.05,0,.45),fs=2.6); XD=.3
def frame(f):
    th=ss(f,104,205); lo=ss(f,150,205); R_=1.62-.42*th; Rf=lambda x:R_+.05*np.sin(x*1.2)*(1+2*th); T.w=.16+.50*th; T.set(Rf); v=1.
    for e,B,i,rt,a in RB:
        L=N*2*1.02; x=((i*1.02+f*.028)%L)-L/2; q=.44*R_; y=.35+.30*math.sin(a)+.1; z=.75+q*math.cos(a)*(R_-.62)/.8*.9; burst=ss(f,62,82) if i==6 else 0; put(e,(x,y,z),rt+x*.35,s=1-.96*burst); hide(e,abs(x)>6.4 or burst>.95)
        n=(1+12*ss(f,0,88))*(1 if i!=6 else .4)
        for j,b in enumerate(B): b.hide_render=e.hide_render or j>=n
        if i==6:
            for k,(o,w) in enumerate(fr): u=ss(f,64,100); put(o,A_([x,y-.1,z])+w*A_([.62,.2,.5])*u,w*3+f*.05,s=1-.98*ss(f,82,118)+1e-3,hide=not 63<f<118)
    for o,u,w in G: k=(f/110.+u)%1; put(o,(-6.3+12.6*k,.1+.4*w[0],.75+.86*R_*w[1]*.93),w*3+f*.04)
    for c,n,x,s_,u in EN:
        d=ss(f,100+60*u,126+60*u) if u<.62 else 0; z=.75+s_*(float(Rf(A_([x]))[0])-.05); put(c,(x,-.06,z-s_*.5*d),(0,.8*d,0),s=1-.97*d,hide=d>.96); put(n,(x,-.16,z-s_*(.06+.5*d)),s=1-.97*d,hide=d>.96)
    for o,x,s_,u in PE: d=ss(f,98+40*u,130+40*u) if u<.7 else 0; put(o,(x,-.05,.75+s_*(float(Rf(A_([x]))[0])+T.w+.10)),s=1-.97*d,hide=d>.96)
    for i,(o,x,s_,u,w) in enumerate(LK):
        k=(f/70.+u)%1; b=f-70*k; on=(i/80.)<ss(b,128,190); z0=.75+s_*(R_-.2); z=z0+s_*(T.w+.2+1.75*k**.7*(1+.15*w[2]))*ss(k,0,.35)+0; put(o,(x+.22*w[0]*(.3+k*3.2),-.35-.2*k,z0*(1-ss(k,0,.35))+z*ss(k,0,.35)),w,s=ss(k,0,.1)*(1-ss(k,.88,1))+1e-3,hide=not on)
    for o,x,w,t in ES: u=ss(f,t-14,t+22); put(o,(x+.25*w[0]*u,-.55,.75-R_*.6-(T.w+R_*.4+.75+.25*w[1]*.5)*u),w*(1+.6*u),s=.5+.5*ss(f,t-14,t-2) if f>t-14 else 1e-3,hide=f<=t-14)
