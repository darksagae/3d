# three finger ends (0-140): the skin and the nail bed turn pale, the nails become flat and then hollow like a spoon
exec(open(HERE+'/lib.py').read()); r=R3(2); na,nl=120,150; TH=np.linspace(0,2*np.pi,na); L=np.linspace(0,1,nl); Tg,Lg=np.meshgrid(TH,L,indexing='ij'); vs_=vmat('skn',rough=.55,bump=.30,ns=22,coat=.06); vn=vmat('nai',rough=.22,bump=.04,ns=3,coat=.55); FG=[]
def finger(x0,zt,s,rz,sd):   # finger pointing up, back of the finger towards us
    z=-7.4+ (7.4+0)*Lg; t=np.clip((z+1.05)/1.05,0,1); R=1.06*np.sqrt(np.clip(1-t**2.3,0,1))*(1+.05*np.exp(-((z+3.2)/.5)**2)-.03*np.exp(-((z+2.1)/.6)**2)); y=np.sin(Tg)*R*.86; x=np.cos(Tg)*R; back=np.clip(-np.sin(Tg),0,1); fold=.045*np.sin((z+3.2)*22+.6*np.sin(x*5))*np.exp(-((z+3.25)/.42)**2)*back; y=y-fold; V=np.stack([x,y,z],-1).reshape(-1,3); n=nz(V,2.2,sd); fr=nz(V,9,sd+1); e=empty((x0,.0,zt)); e.rotation_euler=(0,rz,0); e.scale=(s,)*3
    o=cmesh(f'f{sd}',V,grid(na,nl),np.tile(A_([.36,.20,.13]),(len(V),1)),vs_); o.parent=e; nn=70; U=np.linspace(-1,1,nn); W=np.linspace(0,1,nn); Ug,Wg=np.meshgrid(U,W,indexing='ij'); no=cmesh(f'n{sd}',np.zeros((nn*nn*2,3)),np.vstack([grid(nn,nn)[:,::-1],grid(nn,nn)+nn*nn]),np.zeros((nn*nn*2,3))+.7,vn); no.parent=e; FG.append((o,V,n,fr,no,Ug,Wg))
finger(-1.95,2.55,.94,-.07,11); finger(.12,3.35,1.,.0,12); finger(2.15,2.75,.93,.07,13)
def surf(x,z):   # height of the finger back under a point
    t=np.clip((z+1.05)/1.05,0,.985); R=1.06*np.sqrt(np.clip(1-t**2.3,0,1)); return -.86*np.sqrt(np.clip(R**2-x**2,.02,None))
HW=lambda W:.68*(1-.10*np.clip(1-W/.22,0,1)**2*1.0-.05*W**3)*np.sqrt(np.clip(1-np.clip(1-W/.16,0,1)**3*.55,0,1))
def nailV(Ug,Wg,k):   # k 0 convex, 1 flat, 2 spoon
    x=Ug*HW(Wg); z=-1.52+1.64*Wg+.09*Ug**2*(np.exp(-(Wg/.15)**2)-1.1*np.exp(-((1-Wg)/.15)**2)); y0=surf(x,np.minimum(z,-.42))-.035+.10*np.clip(z+.42,0,1)**1.3; mid=surf(0*x,np.minimum(z,-.42))-.035+.10*np.clip(z+.42,0,1)**1.3; yf=mid+.10+.10*Ug**2; ys=mid+.20-.02*Ug**2-.20*Ug**4-.13*np.clip(Wg-.62,0,1)**1.4*2.4; q=np.clip(k,0,1); y=y0*(1-q)+yf*q; q=np.clip(k-1,0,1); y=y*(1-q)+ys*q; a=np.stack([x,y,z],-1).reshape(-1,3); return np.vstack([a,a+A_([0,.05,0])])
view=std((6.6,-9.6,4.6),(.15,-.2,.95),fs=3)
def frame(f):
    pal=ss(f,8,80); k=2*ss(f,36,132)
    for o,V,n,fr,no,Ug,Wg in FG:
        c=A_([.25,.125,.078])*(1-pal)+A_([.37,.235,.155])*pal; c=c[None]*(1+.06*n+.05*fr)[:,None]; kn=np.exp(-((V[:,2]+3.25)/.45)**2)*(V[:,1]<0); c=paint(c,.45*kn*(np.sin((V[:,2]+3.2)*22)>.2),(.17,.085,.055)); bed=(V[:,1]<0)*np.exp(-np.clip(np.maximum(np.abs(V[:,0])/.80,np.abs(V[:,2]+.85)/.95),0,2)**8); c=paint(c,.55*bed,A_([.74,.36,.31])*(1-pal)+A_([.80,.62,.53])*pal); setc(o,np.clip(c,0,1)); hw_=.71; m_=sm((hw_-np.abs(V[:,0]))/.07)*sm((V[:,2]+1.56)/.09)*sm((-.10-V[:,2])/.22)*(V[:,1]<0); rim=np.exp(-((np.abs(V[:,0])-.78)/.09)**2)*sm((V[:,2]+1.7)/.1)*sm((-.35-V[:,2])/.2)*(V[:,1]<0)+np.exp(-((V[:,2]+1.63)/.08)**2)*sm((.78-np.abs(V[:,0]))/.1)*(V[:,1]<0); Vn=V.copy(); Vn[:,1]+=m_*(.08+.09*min(1,k)+.11*max(0,k-1))-.05*rim; setv(o,Vn)
        setv(no,nailV(Ug,Wg,k)); u=Ug.ravel(); w=Wg.ravel(); cn=np.tile(A_([.86,.50,.46])*(1-pal)+A_([.90,.80,.72])*pal,(len(u),1)); cn=paint(cn,sm((.17-np.hypot(u*.55,w-.02))/.05)*.8,(.93,.84,.78)); cn=paint(cn,sm((w-.90+.03*u**2)/.03),(.94,.90,.82)); cn=cn*(1+.03*np.sin(u*46))[:,None]; setc(no,np.clip(np.vstack([cn,cn*.8]),0,1))
