# the same head in section. MODE=ngt: a soft feeding tube goes along the floor of the nose, behind the voice box, down the oesophagus; then food flows in it. 0..190
# MODE=pouch: closer; above the tight upper gate the lining is pushed out backwards into a bag; food falls into it. 0-130. The wall between bag and tube is cut and the bag empties. 135-210
exec(open(HERE+'/scenes/throat.py').read().split('def frame(f):')[0]); PO=os.environ.get('MODE')=='pouch'; hide(fb,True)
if not PO:
    NG=CubicSpline(np.linspace(0,1,11)**.95,A_([(-4.3,1.9),(-3.3,2.45),(-2.6,2.74),(-1.2,2.72),(.25,2.76),(.93,2.35),(1.0,1.2),(.96,-.1),(.86,-1.35),(.78,-3.2),(.77,-9.2)]))(np.linspace(0,1,400)); D_=np.r_[0,np.cumsum(np.linalg.norm(np.diff(NG,axis=0),axis=1))]; at_=lambda s:A_([np.interp(s,D_,NG[:,0]),-.14,np.interp(s,D_,NG[:,1])]); LN_=D_[-1]
    TU=inst(tubed(np.c_[np.zeros(160),np.zeros(160),np.linspace(0,1,160)],.085,see('ngt',(.98,.86,.52),.50,rough=.12,coat=.9),14)); wt=ball(F_('mlk',(.98,.94,.84),rough=.3,coat=.6,mottled=.03),2); MK=[(inst(wt),i/70.) for i in range(70)]; tip=inst(ball(F_('tipx',(.94,.62,.20),coat=.6),3),s=.10)
else:
    view((.55,-9.6,-.9),(.45,0,-1.35)); fm=[F_('pf%d'%i,c,rough=.6,bump=.5,nscale=7,coat=.3) for i,c in enumerate(((.92,.74,.42),(.66,.42,.22),(.90,.86,.70)))]; q=R3(6); FO=[(inst(lump(20+i%5,1.,fm[i%3],.18,3)),q.uniform(.10,.17),i/20.,q.uniform(-1,1),q.uniform(0,6,3)) for i in range(20)]
    TGT=[A_([1.27+.15*(1 if i%2 else -1)+.03*b[3],-.10-.1*(i%3),-2.98+.145*(i//2)*1.0]) for i,b in enumerate(FO)]
    kn=empty(); inst(tubedr(np.c_[0*np.linspace(0,1,20),0*np.linspace(0,1,20),np.linspace(0,5,20)],.05,F_('knf',(.30,.34,.42),coat=.8),10),par=kn); inst(ball(glow('spark',(1.,.92,.70),2.),2),s=.06,par=kn)
def frame(f):
    if not PO:
        go=ss(f,6,116); lar=ss(f,62,74)*(1-ss(f,84,98)); c,y=paintall(shapes(0,.25*lar,.5*lar,lar,.9*lar,.25+.5*lar,-3.,.0,0)); y=np.where(STAT['H']>.5,y,9.+0*y); setv(S,np.stack([XX,y,ZZ],-1).reshape(-1,3)); setc(S,np.clip(c,0,1)); s1=.05+(LN_-.05)*go; s=np.linspace(0,s1,160); rebuild(TU,np.array([at_(a) for a in s]),.085,14); put(tip,at_(s1),s=.10)
        for o,u in MK: k=((f-128)/60.*1.0-u*.9); kk=k%1 if k>0 else 0; put(o,at_(LN_*min(1,kk)),s=.066*min(1,12*kk)+1e-3,hide=k<=0)
        ph=f/95.
    else:
        g=ss(f,2,78); cut=ss(f,142,170); em=ss(f,166,204); sh=shapes(0,0,0,0,0,.10+.55*cut,-2.2,.25*cut,0); zb=-1.35-1.95*g*(1-.35*em); w_=.62*g*(1-.45*em)
        z=np.linspace(-1.22,zb,60); u=np.linspace(0,1,60); W=w_*np.clip(np.sin(np.pi*np.clip(u*.92+.08,0,1))**.55,0,1)*(.55+.45*u)+.04; pou=np.vstack([np.c_[1.0+.02*u,z],np.c_[1.0+W,z][::-1]]); sh['vent']=pou[::6]; m=fill(pou); c,y=paintall(sh); ring=np.clip(blur(cv2.dilate(m,np.ones((13,13),np.uint8)),1.2)-m,0,1); mk=fill([(.84,-1.15),(1.12,-1.15),(1.12,-1.2-1.85*cut),(.84,-1.2-1.85*cut)])*(cut>.01); c=paint(c,(ring*(1-mk)*(XX>.93)*.9).ravel(),(.92,.58,.52)); c=paint(c,(m*.9).ravel(),(.52,.21,.19)); c=paint(c,mk.ravel()*.9,(.54,.20,.18)); y=y+blur(np.maximum(m,mk).astype(np.float32),1.4)*np.clip(.95-y,0,1); y=np.where(STAT['H']>.5,y,9.+0*y); setv(S,np.stack([XX,y,ZZ],-1).reshape(-1,3)); setc(S,np.clip(c,0,1))
        for i,(o,s_,u_,j,rt) in enumerate(FO):
            t0=36+72*u_; k=ss(f,t0,t0+24); a=A_([.78+.12*j,-.15,2.0]); b=A_([1.02,-.15,-1.25]); p=(a*(1-min(1,k*2))+b*min(1,k*2))*(k<.5)+(b*(2-2*k)+TGT[i]*(2*k-1))*(k>=.5); t1=168+1.5*i; k2=max(0,(f-t1)/20.); e=A_([.80,-.2,-2.4]); 
            if k2>0: p=p*(1-min(1,k2*2))+e*min(1,k2*2)+A_([0,0,-6.5*max(0,k2-.5)**1.3])
            put(o,p,rt+A_([0,2*k+2*k2,0]),s=s_*ss(f,t0-6,t0+2)+1e-3,hide=f<t0-6 or p[2]<-7.5)
        kz=ss(f,128,140)*(1-ss(f,172,184)); put(kn,(.98,-.35,-1.15+3.6*(1-kz)-1.85*cut*kz),(0,0,0),hide=f<128 or f>184); [hide(o,f<128 or f>184) for o in kn.children]; ph=f/95.
    for o,u,j,rt in OX: k=(u+2*ph)%1; q_=BR(k); put(o,(q_[0]+j*.14,-.02+.2*j,q_[1]+.06*j),rt+A_([0,ph*6,0]),s=.85*min(1,10*k,10*(1-k))+1e-3)
