# the gate stays closed; the tube slowly widens and fills with old food above a thin point. 0-120. Then a balloon opens the gate and the tube empties. 125-240
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-14.2,1.5),(0,0,-.40),fs=2.8); E=Eso((-9.5,7.6)); backwall(); ZG=-2.75; z=E.z; Z=E.Z; fl=.6+2.6*sm((ZG-.75-z)/2.6)**1.15
fm=[F_('fo%d'%i,c,rough=.6,bump=.55,nscale=8,coat=.3) for i,c in enumerate(((.88,.70,.42),(.66,.42,.22),(.50,.56,.26),(.92,.84,.66)))]; ms=[lump(30+i,1.,fm[i%4],.20,4) for i in range(8)]
wid=lambda zz,g:.50+g*1.42*sm((zz-ZG-.15)/2.1)**1.0*(1-.25*sm((zz-3)/4))
P=[]; q_=R3(3)
for i in range(9000):
    s=q_.uniform(.20,.40); zz=q_.uniform(ZG+.9,3.1); w=float(wid(zz,1.))-s-.12
    if w<.05: continue
    a=q_.uniform(-1,1); p=A_([a*w,q_.uniform(-.55,.35)*min(1,w),zz])
    if all(np.linalg.norm(p-b[0])>.80*(s+b[1]) for b in P): P.append((p,s))
P.sort(key=lambda b:b[0][2]); N=len(P); FO=[(inst(ms[i%8]),p,s,q_.uniform(0,6,3),i/N,q_.uniform(-.3,.3)) for i,(p,s) in enumerate(P)]
liq=ball(F_('liq',(.74,.66,.42),rough=.2,coat=.8),2); LQ=[(inst(liq),q_.uniform(-1,1),q_.uniform(),q_.uniform(ZG+.3,2.9),q_.uniform(.04,.09)) for _ in range(150)]
bm=see('balo',(.72,.86,.96),.42,rough=.08,coat=1.); BL=inst(ball(bm,5)); gw=tube(np.c_[np.linspace(0,1,60)*0,np.linspace(0,1,60)*0,np.linspace(0,1,60)],.06,F_('cath',(.30,.46,.70),coat=.7),12); mk=ball(F_('mk',(.85,.86,.9),rough=.15,coat=1.),3,(.10,.10,.07)); MK=[inst(mk) for _ in range(2)]
def frame(f):
    g=ss(f,0,112); bal=ss(f,150,168)*(1-ss(f,178,188)); op=.60*ss(f,152,170); emp=ss(f,186,238); g2=g*(1-.30*emp)
    R=wid(z,g2); gate=np.exp(-(np.abs(z-ZG)/.85)**2.6); R=np.where(z<ZG,np.maximum(fl,.6),R); R=R*(1-gate)+gate*(.085+op+.16*bal); k_=np.ones(11)/11; R[8:-8]=np.convolve(np.pad(R,5,mode='edge'),k_,'valid')[8:-8]
    st=sm((ZG-.35+.14*np.sin(E.U*8)-Z)/.10+.5); fo=E.folds(.16,11)*np.clip(1.-R,.06,.8)*(1-st)+.20*st*E.ET*np.abs(np.sin(E.U*7+.8*np.sin(Z*1.3)))*np.clip(R-.5,0,1); q=np.maximum(R[None]-fo,.04)
    c=paint(E.base(),st.ravel(),STOM); c=paint(c,(sm((Z-ZG)/1.)*(1-st)*.35*g*(1-emp)*(.7+.5*E.N1)).ravel(),(.76,.34,.28)); E.go(q,c,out=R+.47+.16*gate*(1-.5*op/.6)-.12*g*sm((z-ZG-1)/2))
    for o,p,s,rt,u,j in FO:
        a0=2+104*u; a=ss(f,a0,a0+16); wn=float(wid(p[2],g2)); sc=min(1,(wn-.10)/max(float(wid(p[2],1.))-.10,.1)); x=A_([p[0]*sc,p[1]*sc,p[2]]); fall=(1-a)*(7.8-p[2]); x=x+A_([-(x[0])*(1-a)**.6,0,fall]); 
        t0=188+30*u; d=max(0,f-t0)/18.; low=ss(f,t0-14,t0); x[2]=x[2]+(ZG+.95-x[2])*low*(1 if p[2]>ZG+1 else .4); x[0]*=1-low; x[2]-=1.2*d+1.6*d*d; x[0]+=j*2.4*max(0,d-1.)
        put(o,x,rt+A_([.8*(1-a),1.5*d,0]),s=s*(1-.22*low*0),hide=x[2]<-8.6 or f<a0-1)
    for o,x,u,zz,s in LQ:
        a0=10+90*u; a=ss(f,a0,a0+16); w=float(wid(zz,g2))-.12; d=max(0,f-(186+34*(zz-ZG)/6-6*u))/16.; z1=zz+(1-a)*(7.8-zz)-.9*d-1.5*d*d; w=min(w,.45 if z1<ZG+.8 else 9); put(o,(x*w,-.62*min(1,w),z1),s=s,hide=z1<-8.6 or f<a0)
    # balloon on its thin tube
    dn=ss(f,122,148); up=ss(f,188,212); zt=7.9-(7.9-(ZG-1.45))*dn*(1-up); hide(gw,f<122 or f>212); rebuild(gw,np.c_[np.zeros(60),np.full(60,-.30),np.linspace(zt,8.4,60)],.055,12)
    put(BL,(0,-.30,zt+1.40),s=(.10+.66*bal,.10+.60*bal,1.05),hide=f<122 or f>212); [put(o,(0,-.30,zt+1.40+k*1.05),hide=f<122 or f>212) for o,k in zip(MK,(-1,1))]
