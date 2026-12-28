# one see-through red cell (0-200): oxygen leaves, ropes grow and push it into a sickle (16-80); oxygen returns, the ropes melt (92-126); again and again, until it stays bent (140-200)
exec(open(HERE+'/lib.py').read()); r=R3(5); Xq,Fq=SL.cell_grid(120,64); Fq=np.array(Fq); R=1.72; mm=see('msk',(.62,.035,.030),.40,rough=.25,coat=.5); mm.node_tree.nodes['Principled BSDF'].inputs['Specular IOR Level'].default_value=.6; CEL=obj(Xq*R,Fq,mm); fm=F_('fbr',(.93,.62,.34),rough=.35,bump=.5,nscale=30,coat=.3); FPT=SL.fibre_paths(30); NF=22; FO=[obj(np.zeros((NF*8,3)),grid(NF,8)[:,::-1],fm) for _ in FPT]; TT=np.arange(8)/7*2*np.pi
o2=O2(.07); OX=[(inst(o2),r.normal(0,1,3),r.uniform(),r.uniform(0,6,3)) for _ in range(70)]; BG=[(inst(rbcd(.75)),r.uniform(-8,8),r.uniform(3.5,7),r.uniform(-6,7),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(20)]
SM=data(FACE_(SL.sickled(SL.cell_grid(44,24)[0],1.,1.62,.31,.62,.23))*.75,np.array(SL.cell_grid(44,24)[1]),F_('sbg',(.34,.012,.02),bump=.3)); BG+=[(inst(SM),r.uniform(-8,8),r.uniform(3.5,7),r.uniform(-6,7),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(9)]
S=A_([0,0,.75]); fog(3.0,.30); view=std((.6,-12.0,1.7),(0,0,.55),fs=2); n9=nz(Xq,7,4)
def frame(f):
    k=ss(f,30,80)*(1-ss(f,98,128))+ss(f,142,176); g=ss(f,16,72)*(1-ss(f,92,120))+ss(f,134,168); dm=ss(f,150,190); tl=A_(Euler((.30+.12*math.sin(f*.03),.35*math.sin(f*.021)-.15*0+.35*k,.10*math.sin(f*.026)-.45*k*0+.25*ss(f,120,180))).to_matrix())
    V=SL.sickled(Xq,k,1.62,.31,.62,.23)*R; V=V*(1+.010*np.sin(18*Xq[:,0]+3*f/12)*k*(1-k)*4+.022*dm*n9)[:,None]; V=FACE_(V)@tl.T+S; setv(CEL,V)
    for o,p in zip(FO,FPT):
        if g<.03: o.hide_render=True; continue
        o.hide_render=False; q=SL.fibre_pts(p,k,max(.02,g),L=1.50,W=.215,tz=.13,m=NF)*R; q=FACE_(q)@tl.T+S; T=np.gradient(q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; N=np.cross(T,[0,1,.1]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; B=np.cross(T,N); rr=.036*np.sqrt(np.clip(1-np.linspace(-1,1,NF)**10,.02,1))*min(1,g*5); setv(o,(q[:,None]+rr[:,None,None]*(np.cos(TT)[None,:,None]*N[:,None]+np.sin(TT)[None,:,None]*B[:,None])).reshape(-1,3))
    for o,v,u,rt in OX:   # oxygen: out, in, out again
        n=v/np.linalg.norm(v)*A_([1,.5,1]); a=ss(f,4+30*u,34+34*u)*(1-ss(f,84+18*u,108+18*u))+ss(f,126+22*u,156+24*u); put(o,S+n*(.95+4.9*a)+A_([.12*math.sin(f*.06+rt[0]),-.25,.12*math.cos(f*.055+rt[1])]),rt+f*.03)
    for o,x,y,z,rt,sp in BG: X_=-8+(x+8+f*.05*sp)%16; put(o,(X_,y,z),rt+X_*.25)
