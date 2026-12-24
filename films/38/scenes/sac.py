# one air sac cut open, with a capillary around it. 0..119 loop: oxygen in, carbon dioxide out, dark cells turn bright.
# 120..240: the small airway closes; oxygen runs out, the blood stays dark, then carbon dioxide piles up in sac and blood
exec(open(HERE+'/lib.py').read()); r=R3(12); C=A_([0,0,.35]); R=1.78; wm=F_('wal',(.90,.56,.50),bump=.35,nscale=4,coat=.5); th=np.linspace(np.radians(107),np.radians(433),200)
bk=obj(A_([[-12,6,-14],[12,6,-14],[12,6,14],[-12,6,14]],float),A_([[0,1,2,3]]),F_('bk',(.42,.16,.15),bump=.6,nscale=1.2,mottled=.4,coat=0,rough=.9))
v,f_=ico(5); k=(v[:,1]>-.01)&~((v[:,2]>.945)&(v[:,1]<.4)); w=1+.03*nz(v,2.2,3); obj(v*(R*w)[:,None]*A_([1,.85,1])+C,f_[k[f_].all(1)][:,::-1],wm)
a_=np.column_stack([np.cos(th),0*th,np.sin(th)]); rimP=a_*(R*(1+.03*nz(a_,2.2,3)))[:,None]+C; tube(rimP,.060,F_('rim',(.96,.70,.62),coat=.4),10)
# other sacs around, out of the way
for x,z,s in ((-3.3,3.1,1.2),(3.4,3.2,1.25),(-3.9,-3.6,1.4),(3.8,-3.9,1.4),(0,-4.7,1.45)): kk=v[:,1]>-.01; obj(v*A_([s,s*.8,s])*(1+.05*nz(v,2,int(s*9)))[:,None]+A_([x,2.2,z]),f_[kk[f_].all(1)][:,::-1],wm); q=np.linspace(0,2*np.pi,80); tube(np.column_stack([x+np.cos(q)*s,0*q+2.2,z+np.sin(q)*s]),.05,F_('rim',(.96,.70,.62)),8)
# airway stalk with a muscle ring, cut open
zS=np.linspace(C[2]+R*.95,8,50); aa=np.linspace(0,np.pi,30); ST=obj(np.zeros((1500,3)),grid(50,30),wm); SR=[obj(np.zeros((50*9,3)),grid(50,9),F_('rim',(.96,.70,.62))) for _ in (0,1)]; b9=np.linspace(0,2*np.pi,9); mus=F_('mus',(.70,.13,.11),bump=.45,nscale=9); MB=[(inst(ball(mus,3,(.17,.24,.13),b=.05)),s,z) for s in (-1,1) for z in (3.15,3.45,3.75,4.05,4.35)]
# capillary
PH=curve([[-6.4,-.05,3.6],[-4.1,-.05,2.55],[-2.75,-.05,1.55]]+[[C[0]+(R+.52)*math.cos(math.radians(a)),-.05,C[2]+(R+.52)*math.sin(math.radians(a))] for a in (186,210,240,270,300,330,354)]+[[2.75,-.05,1.55],[4.1,-.05,2.55],[6.4,-.05,3.6]],600); PH=arcl(PH,600); T=cKDTree(PH); RC=.36; tg=np.gradient(PH,axis=0); tg/=np.linalg.norm(tg,axis=1)[:,None]; nn=np.column_stack([-tg[:,2],0*tg[:,0],tg[:,0]]); vw=F_('vwl',(.80,.26,.22),bump=.3,nscale=5); vr=F_('vrim',(.92,.50,.42)); g=grid(600,24); A2=np.linspace(0,np.pi,24)
obj((PH[:,None]+RC*(np.cos(A2)[None,:,None]*nn[:,None]+np.sin(A2)[None,:,None]*A_([0,1,0]))).reshape(-1,3),g,vw); [tube(PH+s*nn*(RC+.045),.05,vr,8) for s in (-1,1)]
SH=[rbcd(.29,F_(f'rs{i}',tuple(A_([.15,.012,.045])*(1-i/7.)+A_([.66,.012,.012])*(i/7.)),bump=.2,nscale=9,mottled=.25,coat=.15)) for i in range(8)]; NC=20; TV=12.; CE=[(inst(SH[0]),i,r.uniform(0,6,3)) for i in range(NC)]; s_at=lambda ang:float(T.query(C+A_([(R+.52)*math.cos(ang),-.05,(R+.52)*math.sin(ang)]))[1]/599.); sL,sR=s_at(math.radians(195)),s_at(math.radians(345)); vS=1/(NC*TV)
o2,co=O2(.075),CO2(.062); OX=[(inst(o2),(i+.3*r.uniform())/54.,math.radians(r.uniform(200,342)),r.normal(0,1,3)) for i in range(54)]; CD=[(inst(co),(i+.3*r.uniform())/36.,math.radians(r.uniform(196,335)),r.normal(0,1,3)) for i in range(36)]; XC=[(inst(co),r.uniform(124,232),math.radians(r.uniform(196,344)),r.normal(0,1,3)) for _ in range(62)]
BC=[(inst(co),r.uniform(),r.uniform(170,235),r.normal(0,1,3)) for _ in range(26)]   # carbon dioxide that stays in the blood
view=std((.3,-12.4,1.3),(0,0,.45),fs=30); rad=lambda z,c:.42+.05*np.sin(z*2)-c*.36*np.exp(-((z-3.75)/.62)**2)+.30*np.clip(1-(z-zS[0])/.35,0,1)**2
inp=lambda v,sc=1.:C+A_([.62*R*np.clip(v[0],-1.3,1.3)*.72,-.15-.25*abs(v[1])*.5,.62*R*np.clip(v[2],-1.3,1.3)*.72])*sc
def frame(f):
    c=ss(f,118,142); rr=rad(zS,c); setv(ST,np.stack([rr[:,None]*np.cos(aa)[None],rr[:,None]*np.sin(aa)[None],np.repeat(zS[:,None],30,1)],-1).reshape(-1,3)); cy=2*np.pi*f/60.
    for s,o in zip((1,-1),SR): Q=np.column_stack([s*(rr+.05),0*zS,zS]); setv(o,(Q[:,None]+.06*np.stack([np.cos(b9),np.sin(b9),0*b9],-1)[None]).reshape(-1,3))
    for o,s,z in MB: put(o,(s*(float(rad(z,c))+.24),.0,z)); o.scale=(1+.45*c,1,1+.1*c)
    for o,i,rt in CE:
        s=(i/NC+f*vS)%1; tm=f-(s-(sL+sR)/2)/vS; A=1-ss(tm,132,176); ox=sm((s-sL)/(sR-sL)*1.05)*A; o.data=SH[int(round(ox*7))]; p=on(PH,s); put(o,p+A_([0,-.02,0]),A_(CE[0][2])+A_([0,s*14,0]),hide=s<.004 or s>.996)
    for o,u,a,v in OX:
        n=f/120.+u; k=n%1; b=f-k*120; ent=b+.20*120; ok=ent<128; top=A_([.12*v[0],-.12,7.0]); nk=A_([.10*v[0],-.12,3.3]); m=inp(v); W=C+A_([math.cos(a),0,math.sin(a)])*(R-.12)+A_([0,-.12,0]); B=C+A_([math.cos(a),0,math.sin(a)])*(R+.46)+A_([0,-.22,0])
        p=[np.interp(k,[0,.20,.45,.62,.74,.80],[top[d],nk[d],m[d],W[d],B[d],B[d]]) for d in range(3)]; p=A_(p)+A_([.06*math.sin(k*30+v[1]),0,.06*math.cos(k*26+v[2])])*(k<.62); put(o,p,v+k*6,s=max(1-sm((k-.74)/.06),1e-3),hide=k>=.80 or not ok)
    for o,u,a,v in CD:
        n=f/120.+u; k=n%1; b=f-k*120; new=b>=120; b-=120*new; k=1. if new else k; B=C+A_([math.cos(a),0,math.sin(a)])*(R+.46)+A_([0,-.22,0]); W=C+A_([math.cos(a),0,math.sin(a)])*(R-.14)+A_([0,-.12,0]); m=inp(v[::-1]); nk=A_([.14*v[0],-.12,3.3]); top=A_([.14*v[0],-.12,7.2]); K=[0,.05,.17,.45,.70,.95]; stuck=b+.62*120>132
        kk=min(k,.45) if stuck else k; p=A_([np.interp(kk,K,[B[d],B[d],W[d],m[d],nk[d],top[d]]) for d in range(3)]); lv=ss(f,b+.45*120,b+.45*120+10) if stuck else 0
        put(o,p+A_([.07*math.sin(f*.10+v[1]*3),0,.07*math.cos(f*.09+v[2]*3)])*(k>.17),v+k*5,s=min(1,max(k/.05,1e-3)),hide=k>.95 and not stuck)
    for o,t0,a,v in XC:
        k=(f-t0)/60.; B=C+A_([math.cos(a),0,math.sin(a)])*(R+.46)+A_([0,-.22,0]); W=C+A_([math.cos(a),0,math.sin(a)])*(R-.14)+A_([0,-.12,0]); m=inp(v,1.); K=[0,.1,.35,1.]; kk=min(max(k,0),1); p=A_([np.interp(kk,K,[B[d],B[d],W[d],m[d]]) for d in range(3)]); put(o,p+A_([.07*math.sin(f*.10+v[1]*3),0,.07*math.cos(f*.09+v[2]*3)])*kk,v+f*.03,s=min(1,max(k*8,1e-3)),hide=k<=0)
    for o,u,t0,v in BC: s=(u+f*vS)%1; e=min(1,max((f-t0)/14.,1e-3)); put(o,on(PH,s)+A_([.0,-.30,.0])+nn[int(s*599)]*.20*np.clip(v[0],-1.2,1.2),v+f*.03,s=e,hide=f<t0)
