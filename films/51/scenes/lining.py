# lining of the womb over one month. 0-60 it breaks down and bleeds, 60-130 it grows (straight glands), 130-205 progesterone: glands twist and fill, spiral arteries grow, 205-240 arteries close, the top turns pale
exec(open(HERE+'/lib.py').read()); r=R3(6); ZB=-1.75; NX,NZ=420,300; X=np.linspace(-4.2,4.2,NX); U=np.linspace(0,1,NZ); Xg,Ug=np.meshgrid(X,U,indexing='ij'); x=Xg.ravel(); u=Ug.ravel(); g=grid(NX,NZ); n=nz(np.column_stack([x,u*6]),1.5,2); n2=nz(np.column_stack([x,u*6]),8,3)
o=cmesh('lin',np.zeros((NX*NZ,3)),g,np.tile(A_([.9,.6,.5]),(NX*NZ,1)),vmat('lim',rough=.42,bump=.18,ns=5,coat=.3)); YT=np.linspace(0,3.,40); Xt,Yt=np.meshgrid(X,YT,indexing='ij'); ot=cmesh('lit',np.zeros((NX*40,3)),grid(NX,40)[:,::-1],np.tile(A_([.94,.58,.54]),(NX*40,1)),vmat('lis',rough=.30,bump=.35,ns=4,coat=.6))
def my(x,z,d): q=np.column_stack([x,z]); m=nz(q,1.1,8); s_=np.sin(z*7+1.5*np.sin(x*.9)+1.4*m); c=mix((.70,.28,.27),(.84,.44,.40),np.clip(.5+.5*s_,0,1)); return paint(c,(s_<-.93)*.6,(.94,.74,.66))
section((-4.2,4.2),lambda x,y:0*x+ZB,-8.,my,y=0.,nx=420,nz_=300,back=3.)
GX=np.arange(-4.4,4.6,1.10); GX=GX+r.uniform(-.10,.10,len(GX)); ph=r.uniform(0,6,len(GX)); AX_=(GX[:-1]+GX[1:])/2
def T(f): return 3.55-2.80*ss(f,6,58)+2.05*ss(f,64,134)+.75*ss(f,132,190)-.12*ss(f,212,239)
def rag(f): return ss(f,3,20)*(1-ss(f,58,84))   # broken surface
def paintl(f):
    t=T(f); sec=max(ss(f,134,190),1-ss(f,6,44)); h=u*t; dead=ss(f,207,239) if f>100 else 1-ss(f,30,60); fz=np.clip((u-.42)/.12,0,1)
    top=t*(1+.03*np.sin(x*1.7)+.02*np.sin(x*4.1))+rag(f)*(.30*nz(np.column_stack([x,0*x]),2.2,17)+.16*nz(np.column_stack([x,0*x]),6,18)); z=u*top
    c=mix((.95,.66,.60),(.90,.50,.48),np.clip(.5+.55*n,0,1))*(1+.05*n2)[:,None]; c=paint(c,(h<.45)*.55,(.80,.40,.42)); c=paint(c,(np.hypot((x*7)%1-.5,(z*7+.5*np.floor(x*7))%1-.5)<.17)*.55,(.56,.26,.42)); y=0*x
    c=c*(1-.45*dead*fz)[:,None]+(.45*dead*fz)[:,None]*A_([.86,.78,.72])
    wd=.050+.115*sec; am=.02+.17*sec
    for k,(gx,p) in enumerate(zip(GX,ph)):
        pth=gx+am*np.sin(z*(4.6)+p)*np.clip(z/.8,0,1)*np.clip((top-z)/.5,0.15,1)+.03*np.sin(z*2+p); w=wd*(1+.42*sec*np.sin(z*11+p*2))*np.clip((z-.10)/.20,0,1)**.5; d=np.abs(x-pth); on=z>.10; c=paint(c,on*(d<w+.080),(.70,.30,.46)); c=paint(c,on*(d<w+.080)*(np.abs(((z*9+k*.3)%1)-.5)<.20)*(d>w+.018),(.34,.12,.32)); c=paint(c,on*(d<w),(.99,.90,.80)); y=y+on*(d<w)*.16*np.clip((w-d)/.05,0,1); c=paint(c,on*(d<w*.72)*sec*(np.sin(z*23+x*31+k)>.35)*.7,(.99,.78,.40))
    hA=(.45+.42*max(ss(f,70,190),1-ss(f,5,40)))*t; thin=1-.62*(ss(f,205,232) if f>100 else (1-ss(f,20,60))*.8)
    for k,p in enumerate(AX_):
        a=(.03+.12*sec)*np.clip(z/.6,0,1); q=p+a*np.sin(z*8.4+k*1.7); d=np.abs(x-q)/np.sqrt(1+(a*8.4*np.cos(z*8.4+k*1.7))**2); w=.050*thin*np.clip((hA-z)/.5,0,1)**.5; c=paint(c,(z<hA)*(d<w+.022),(.96,.66,.52)); c=paint(c,(z<hA)*(d<w),(.76,.10,.08)); y=y-(z<hA)*.05*np.clip((w+.022-d)/.03,0,1)
    c=paint(c,(top-z<.075)*(1-rag(f)),(.70,.30,.46)); c=paint(c,(top-z<.16)*rag(f),(.62,.08,.09)); return z,y,c,top.reshape(NX,NZ)[:,-1]
RB=[(inst(rbcd(.15)),r.uniform(),r.uniform(-1,1,3),r.uniform(0,6,3)) for _ in range(120)]; fr=[ball(F_('fr%d'%i,col,bump=.5,rough=.5),4,(.30,.18,.20),b=.22,fr=3,seed=i) for i,col in enumerate(((.88,.50,.48),(.70,.22,.22),(.90,.62,.54)))]; FR=[(inst(fr[i%3]),r.uniform(),r.uniform(-1,1,3),r.uniform(0,6,3),r.uniform(.5,1.1)) for i in range(34)]
view=std((.5,-13.0,1.9),(0,0,.45),fs=3.5)
def frame(f):
    z,y,c,top=paintl(f); setv(o,np.column_stack([x,y-.012,ZB+z])); setc(o,np.clip(c,0,1)); ty=np.repeat(top,40); yt=Yt.ravel(); setv(ot,np.column_stack([Xt.ravel(),yt,ZB+ty+.05*np.sin(yt*2+Xt.ravel()*2)*np.clip(yt/.5,0,1)])); rr=rag(f); setc(ot,np.tile(A_([.94,.58,.54])*(1-rr)+A_([.58,.08,.09])*rr,(NX*40,1)))
    for i,(e,p,v,rt) in enumerate(RB): t0=4+p*46; k=(f-t0)/54.; x0=3.4*v[0]; tz=ZB+T(t0)+.05; put(e,(x0+3.6*max(0,k)**1.5+.1*math.sin(f*.1+i),-.25+.35*v[1],tz+(1.1+.8*abs(v[2]))*min(1,max(0,k)*2.2)**.7-.5*max(0,k)),rt+f*.05,s=float(ss(k,0,.06))+1e-3,hide=k<0 or k>1.4 or f>112)
    for i,(e,p,v,rt,s) in enumerate(FR): t0=6+p*40; k=(f-t0)/60.; x0=3.3*v[0]; tz=ZB+T(t0)-.05; put(e,(x0+3.8*max(0,k)**1.6,-.18+.2*v[1],tz+(.8+.7*abs(v[2]))*min(1,max(0,k)*1.8)**.8-.6*max(0,k)),rt+f*.025,s=float(s*ss(k,0,.10))+1e-3,hide=k<0 or k>1.4 or f>112)
