# real heart. 0-90 the small feeding vessels on the aorta close; 60-120 the wall turns to scar; 90-175 the first part widens; 130-200 the wall is shown see-through: blood goes up and part of it falls back. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(4); D=np.load(ROOT+'/heart/heart_data.npz',allow_pickle=True); K=1/21.; S_=lambda V:(A_(V,float)-[0,0,36.])*K+[0,0,.55]; pt=lambda k:(D[f'p_FMA{k}_v'].astype(float),D[f'p_FMA{k}_f'])
def subd(V,F):
    E=np.sort(np.vstack([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]),1); eu,iv=np.unique(E,axis=0,return_inverse=True); m=len(F); iv=iv.ravel(); a,b,c=[iv[i*m:(i+1)*m]+len(V) for i in range(3)]; return np.vstack([V,(V[eu[:,0]]+V[eu[:,1]])/2]),np.vstack([np.column_stack(q) for q in ((F[:,0],a,c),(F[:,1],b,a),(F[:,2],c,b),(a,b,c))])
V1,F1=pt('3736'); V2,F2=pt('3768'); AV=np.vstack([V1,V2]); AF=np.vstack([F1,F2+len(V1)]); q_=AV[AF]; nq=np.cross(q_[:,1]-q_[:,0],q_[:,2]-q_[:,0]); nq/=np.linalg.norm(nq,axis=1)[:,None]+1e-9; zz_=q_[:,:,2]; AF=AF[~((np.abs(nq[:,2])>.85)&(zz_.min(1)>63)&(zz_.max(1)<70))]   # no lids between the two parts

for _ in range(2): AV,AF=subd(AV,AF)
P=AV[AF]; fn=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]); N=np.zeros_like(AV); [np.add.at(N,AF[:,i],fn) for i in range(3)]; j_=cKDTree(AV).query(AV,24)[1]; N=N[j_].mean(1); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9
zs=np.linspace(14,80,12); ax_=A_([V1[np.abs(V1[:,2]-z)<6].mean(0) if (np.abs(V1[:,2]-z)<6).sum()>5 else V1[V1[:,2]>55].mean(0) for z in zs]); ctr=lambda z:np.column_stack([np.interp(z,zs,ax_[:,0]),np.interp(z,zs,ax_[:,1])])
if ((N[:,:2]*(AV[:,:2]-ctr(AV[:,2])))[(AV[:,2]>25)&(AV[:,2]<60)].sum())<0: N=-N
def bul(V,g): c=ctr(V[:,2]); d=V[:,:2]-c; L=np.linalg.norm(d,axis=1)+1e-6; w=np.exp(-(np.abs(V[:,2]-46)/19)**2.6)*np.exp(-(np.clip(L-30,0,None)/12)**2); e=d/L[:,None]; am=(19.+6.*(-e[:,0]*.6-e[:,1]*.5))*w*g; return np.column_stack([V[:,0]+e[:,0]*am,V[:,1]+e[:,1]*am,V[:,2]])
n=nz(AV,.12,3); n2=nz(AV,.45,4); base=mix((.86,.42,.34),(.94,.62,.50),np.clip(.5+.5*n,0,1)); scar=mix((.80,.70,.60),(.97,.92,.82),np.clip(.5+.8*n2,0,1)); sw=np.exp(-(np.abs(AV[:,2]-46)/24)**3)*np.clip(.75+.5*n,0,1); am=vmat('aom',rough=.38,bump=.30,ns=4,coat=.4); AO=cmesh('aor',S_(AV),AF,base,am)
HV=D['wall_v'].astype(float); mu=F_('myo',(.66,.24,.20),bump=.35,nscale=5,coat=.4); HO=obj(S_(HV),D['wall_f'],mu); HB=S_(HV); obj(S_(pt('3784')[0]),pt('3784')[1],F_('dao',(.90,.50,.42),bump=.25,coat=.4)); sv=pt('4720'); SV=obj(S_(sv[0]),sv[1],F_('svc',(.36,.38,.62),bump=.25,coat=.4)); obj(S_(pt('66326')[0]),pt('66326')[1],F_('pul',(.46,.46,.66),bump=.25,coat=.4)); [obj(S_(pt(k)[0]),pt(k)[1],F_('cor',(.86,.20,.12),coat=.5)) for k in('3895','4707')]
kd=cKDTree(AV); vm=F_('vas',(.70,.04,.05),coat=.5); VS=[]
def path(a,z0,z1,w,ph): z=np.linspace(z0,z1,70); t=a+w*np.sin(z*.22+ph)+.10*np.sin(z*.6+ph*2); c=ctr(z); p=np.column_stack([c[:,0]+30*np.cos(t),c[:,1]+30*np.sin(t),z]); q=kd.query(p)[1]; Q=AV[q]+N[q]*.35; k=np.ones(9)/9; return np.column_stack([np.convolve(np.pad(Q[:,i],4,mode='edge'),k,'valid') for i in range(3)])
for i,a in enumerate(np.linspace(np.pi*1.02,np.pi*1.98,9)): p=path(a,22 if i%2 else 30,82,.10,i*1.3); VS.append((p,.75)); VS+=[(path(a+.12*s,28+8*i%30,50+8*i%30,.16,i+s),.42) for s in (-1,1)]
def tv(p,rd): T=np.gradient(p,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]+1e-9; B=np.cross(T,[.3,.9,.2]); B/=np.linalg.norm(B,axis=1)[:,None]+1e-9; C=np.cross(T,B); t=np.linspace(0,2*np.pi,9); return (p[:,None]+rd[:,None,None]*(np.cos(t)[None,:,None]*B[:,None]+np.sin(t)[None,:,None]*C[:,None])).reshape(-1,3)
VO=[obj(S_(tv(p,np.full(70,w))),grid(70,9),vm) for p,w in VS]; me=trepd(.34,.022,7,.009); GE=[(inst(me[0]),r.integers(0,len(VS)),r.integers(8,62),r.uniform(0,6)) for _ in range(16)]
rb=rbcd(.15); RB=[(inst(rb),r.uniform(),r.uniform(0,6.28),r.uniform(0,1)**.5,i,r.uniform(0,6,3)) for i in range(80)]
view=std((.4,-13.4,1.9),(.10,0,.42),fs=5.); al=am.node_tree.nodes['Principled BSDF'].inputs['Alpha']
def frame(f):
    b=.5-.5*math.cos(2*np.pi*f/40.); setv(HO,HB*A_([1-.012*b,1-.012*b,1-.004*b])); g=ss(f,88,176)*(1+.02*b); s=ss(f,58,122); setv(AO,S_(bul(AV,g))); setc(AO,np.clip(base*(1-sw*s)[:,None]+scar*(sw*s)[:,None],0,1)); a=1-.84*ss(f,130,152); al.default_value=a
    q=sv[0].copy(); q[:,0]-=13.*g*np.exp(-((q[:,2]-52)/16)**2); setv(SV,S_(q))
    for i,((p,w),o) in enumerate(zip(VS,VO)): u=np.linspace(0,1,70); cl=sm(np.clip((f-14-(i*7%23)-34*np.abs(u-.45))/26.,0,1)); setv(o,S_(tv(bul(p,g),w*(1-.97*cl)))); o.hide_render=f>112
    for o,i,k,h in GE: p=bul(VS[i][0][k:k+2],g); d=S_(p[1:])[0]-S_(p[:1])[0]; turn(o,me,f,h); put(o,S_(p[:1])[0]+A_([.0,-.07,0]),(0,math.atan2(-d[2],d[0]),0),s=float(ss(f,2,14)*(1-ss(f,92,118)))+1e-3,hide=f>118)
    for o,u,t,q_,i,rt in RB:
        k=(f/54.+u)%1; bk=i%5<2; z=14+66*k if not bk else (14+46*ss(k,0,.48) if k<.48 else 60-46*ss(k,.48,1)); c=ctr(A_([z]))[0]; R_=(7.0+16.*g*math.exp(-(abs(z-46)/19)**2.6))*q_; put(o,S_(A_([[c[0]+R_*math.cos(t),c[1]+R_*math.sin(t)-1.,z]]))[0],rt+f*.06,s=float(ss(k,0,.08)*(1-ss(k,.92,1)))+1e-3,hide=f<128)
