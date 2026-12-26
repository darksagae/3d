# inside a liver cell: folded sheets with ribosomes make albumin; it is packed in bubbles that open into the blood above. loop 0..119
# MODE=il6: 0-60 interleukin six arrives at the membrane; from 60 on the bubbles bring mostly C reactive protein (orange rings) and fibrinogen (gold rods). 0..200
exec(open(HERE+'/lib.py').read()); IL=os.environ.get('MODE')=='il6'; r=R3(9); view=std((.4,-13.4,1.5),(0,0,-.45),fs=2.6); T=120.; ZM=1.95
bg=F_('cyb',(.60,.32,.24),rough=.8,bump=.35,nscale=2,mottled=.3,coat=0.); obj(A_([[-12,4.4,ZM-.1],[12,4.4,ZM-.1],[12,4.4,-14],[-12,4.4,-14]]),A_([[0,1,2],[0,2,3]]),bg)
# cell membrane: a soft sheet with short fingers, cut at the front
mm=HM(); X=np.linspace(-7.5,7.5,240); Yb=np.linspace(-1.35,4.6,60); XX,YY=np.meshgrid(X,Yb,indexing='ij'); zt=ZM+.05*np.sin(XX*1.3+YY); V1=np.stack([XX,YY,zt+.09],-1).reshape(-1,3); V2=np.stack([XX,YY,zt-.09],-1).reshape(-1,3); obj(V1,grid(240,60),mm); obj(V2,grid(240,60)[:,::-1],mm); tube(np.c_[X,0*X-1.36,ZM+.05*np.sin(X*1.3-1.36)],.10,F_('mcu',(.92,.62,.46),bump=.2),10)
fg=tubedr([[0,0,0],[0,0,.25],[0,0,.38]],[.085,.08,.03],mm,8); [inst(fg,(x,y,ZM+.05*math.sin(x*1.3+y)+.05),(r.normal(0,.1),r.normal(0,.1),0)) for x in np.arange(-6.5,6.6,.42) for y in np.arange(-.6,4.2,.8) if r.uniform()<.75]
RB_=LoopRed(5,(-6.5,6.5),(.4,1.6),(3.5,4.9),.62,120,4)
# rough ER: stacked folded sheets, cut at the front
em=F_('er',(.72,.44,.62),bump=.2,coat=.3); ec=F_('erc',(.90,.70,.82),bump=.15,coat=.3); rib=ball(F_('rib',(.34,.20,.46),coat=.3),2); RI=[]
for j in range(5):
    zc=-1.55-.80*j; u=np.linspace(-1,1,110); L=3.5-.15*abs(j-2); xc=.25*math.sin(j*2.1)
    zl=lambda x,y:zc+.16*np.sin(x*1.1+j*.9+.5*y)+.07*np.sin(x*2.7+j)
    th=.17*np.sqrt(np.clip(1-np.abs(u)**10,0,1)); YY_=np.linspace(-1.1,2.8,26)
    for sg in (1,-1): U_,Y_=np.meshgrid(u*L+xc,YY_,indexing='ij'); obj(np.stack([U_,Y_,zl(U_,Y_)+sg*th[:,None]],-1).reshape(-1,3),grid(110,26)[:,::sg],em)
    x=u*L+xc; tubes=np.vstack([np.c_[x,0*x-1.1,zl(x,-1.1)+th],np.c_[x[::-1],0*x-1.1,zl(x[::-1],-1.1)-th[::-1]]]); tube(tubes,.045,ec,8); F_cap=np.vstack([np.c_[x,0*x-1.06,zl(x,-1.1)+th],np.c_[x,0*x-1.06,zl(x,-1.1)-th]]); n=len(x); obj(F_cap,A_([[i,i+n,i+n+1,i+1] for i in range(n-1)]),F_('erl',(.44,.22,.38),rough=.7,bump=.2,coat=.1))
    for x in np.arange(-L+.25,L-.2,.21):
        for y in (-1.0,-.45,.2,.9): 
            for sg in (1,-1):
                if r.uniform()<.72: xx=x+xc+r.uniform(-.06,.06); inst(rib,(xx,y,zl(xx,y)+sg*.235),s=r.uniform(.062,.082)); RI.append((xx,zl(xx,-1.1),j)) if y==-1.0 else 0
# packing station (Golgi): curved stack
gm=F_('gol',(.92,.66,.40),bump=.2,coat=.35)
for j in range(4): a=np.linspace(-1,1,70); L=1.35-.12*j; inst(tubedr(np.c_[a*L+1.35,0*a-.7,-.62+.24*j-.42*a**2*(1-.12*j)],.10*np.sqrt(np.clip(1-np.abs(a)**12,0,1))+.02+.05*np.abs(a)**4,gm,12))
GO=A_([1.35,-.95,.35])
alm,cr,fb=albumin(.30),crp(.23),fibrinogen(.15); ves=ball(see('ves',(.96,.86,.62),.26,rough=.12,coat=.6),4)
# albumin growing inside the sheets
ch=[(inst(alm),RI[int(r.integers(len(RI)))],r.uniform(),r.uniform(0,6)) for _ in range(34)]
VS=[]; NV=12
for i in range(NV): VS.append((inst(ves),[[inst(m) for _ in range(3)] for m in (alm,cr,fb)],i/NV,r.uniform(-2.5,2.5),r.uniform(0,6,3),(0 if i%4==1 else 1+(i%2))))
BA=[(inst(alm),p,r.uniform(0,6,3),i) for i,p in enumerate(spread(12,((-4,4),(-1.2,-.4),(2.9,5.)),1.0,3))]
if IL:
    il=beads(A_([[-.09,0,-.10],[.09,0,-.10],[-.09,0,.02],[.09,0,.02],[-.09,0,.14],[.09,0,.14]])*1.25,.115,F_('il6',(.98,.94,.60),coat=.5),l=2); rc_=F_('ilr',(.28,.50,.56),bump=.3,coat=.4); rec=beads(A_([[0,0,-.20],[0,0,0],[-.12,0,.22],[.12,0,.22],[-.21,0,.38],[.21,0,.38]]),A_([.12,.12,.10,.10,.10,.10]),rc_,l=2); sig=ball(glow('sig',(1.,.90,.50),1.6),2)
    IR=[]
    for i,x in enumerate((-2.6,-1.35,-.1,2.55)): inst(rec,(x,-1.45,ZM+.30)); IR.append((inst(il),x,6+11*i,[inst(sig) for _ in range(5)]))
    IX=[(inst(il),A_([r.uniform(-3.4,3.4),r.uniform(-1.3,-.9),r.uniform(2.9,4.6)]),r.uniform(0,6),r.uniform(4,40)) for _ in range(12)]
def frame(f):
    w=2*np.pi*f/T; RB_.go(f); low=ss(f,60,150) if IL else 0
    for o,(x,z,j),u,ph in ch: k=(f/T+u)%1; xx=x+.5*k*(1 if x<0 else -1); put(o,(xx,-1.13,z),(0,ph+3*k,0),s=.60*min(1,5*k,8*(1-k))*(1-.45*low*(ph>3))+1e-3)
    for o,cs,u,x1,rt,kind in VS:
        k=(f/T+u)%1; cyc=int(np.floor(f/T+u)); born=(cyc-u)*T    # frame at which this bubble left
        ty=kind if (IL and born>=52) else 0
        a=ss(k,0,.13); up=ss(k,.10,.55); op=ss(k,.57,.68); aw=ss(k,.60,1.)
        p=GO+A_([.55*math.sin(rt[0]*3),0,0]); q=A_([x1,-1.32,ZM-.36]); c=p*(1-up)+q*up+A_([.18*math.sin(np.pi*up)*math.sin(rt[1]),0,.0]); R=.40*a*(1-.0*op); fl=ss(k,.55,.72)
        put(o,(c[0],c[1],c[2]+.34*fl),s=(R*(1+.35*fl)+1e-3,R*(1-.2*fl)+1e-3,R*(1-.9*fl)+1e-3),hide=k>.71)
        for t_,g in enumerate(cs):
            for j,m in enumerate(g):
                b=j*2*np.pi/3+rt[2]+2*k; p1=c+A_([math.cos(b)*.17,-.10,math.sin(b)*.17]); fr=1.05+.45*j; p2=A_([x1+(-.8+.8*j)*(1.2*aw)+1.6*aw**2,-1.30,ZM+.3+(2.0+.35*j)*aw]); pos=p1*(1-op)+p2*op+A_([0,0,.34*fl*(1-op)]); s=a*(1-ss(k,.90,1.)); put(m,pos,(0,rt[0]+j+3*k,0),s=s*(1 if t_!=2 else 1-.0*k)+1e-3,hide=t_!=ty)
    for o,p,rt,i in BA: x=(p[0]+4.2+8.4*f/T)%8.4-4.2; s=min(1,5*(4.2-abs(x))+.01)*(1-(low if i%3 else 0)); put(o,(x,p[1],p[2]+.1*math.sin(w+rt[0])),rt+A_([0,w,0]),s=s+1e-3)
    if IL:
        for o,x,t0,sg in IR:
            k=ss(f,t0,t0+34); h=A_([x,-1.45,ZM+.58]); p=A_([x-1.7,-1.4,4.4])*(1-k)+h*k; put(o,p,(0,2.2*(1-k),0),s=.72*ss(f,t0-6,t0+4)+1e-3,hide=f<t0-6)
            for j,g in enumerate(sg): d=(f-t0-36-9*j)/46.; kk=d%1; put(g,(x*(1-kk)+(GO[0]-.8+.4*j)*kk+.15*math.sin(6*kk+j),-1.35,ZM-.25-3.2*kk),s=.055*min(1,8*kk,6*(1-kk))+1e-4,hide=d<0)
        for o,p,ph,t0 in IX: put(o,p+.10*A_([math.sin(f*.06+ph),0,math.cos(f*.05+ph)]),(0,ph+f*.02,0),s=.62*ss(f,t0,t0+14)+1e-3,hide=f<t0)
