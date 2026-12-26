# white Candida patches spread on the red lining; seen on them, threads and buds. 0-95. Medicine arrives and the patches melt away. 100-200
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.3,-13.4,1.6),(0,0,-.40),fs=2.8); E=Eso((-9.5,7.2)); backwall(); z=E.z; Z=E.Z; U=E.U; R0=1.72
PT=[(p[0],p[1],r.uniform(.16,.44),r.uniform(0,.75)) for p in spread(70,((-1.5,1.5),(-6.2,6.4)),.42,4)]; D=np.stack([np.sqrt(((U-u)*R0)**2+((Z-z0)*.72)**2)/w+.22*E.N1+.14*E.N2 for u,z0,w,_ in PT]); CB=nz(np.stack([U*2,Z],-1).reshape(-1,2),11,8).reshape(U.shape)
hm=F_('hyp',(.97,.95,.86),rough=.45,bump=.2,mottled=.06); HY=[]; bud=ball(hm,3,(1,1,1.25))
for i,(u,z0,w,b) in enumerate(PT):
    if abs(u)>1.25 or w<.24: continue
    for j in range(5): a=r.uniform(0,6.28); L=r.uniform(.35,.8); t=np.linspace(0,1,16); uu=u+w*.55*math.cos(a)/R0; zz=z0+w*.7*math.sin(a); lz=zz+L*t*math.sin(a)+.05*np.sin(t*9+j); lu=uu+(L*t*math.cos(a)+.05*np.cos(t*8+i))/R0; rr=R0-.12-.30*np.sin(t*2.2)*r.uniform(.4,1); HY.append((inst(tubedr(np.c_[rr*np.sin(lu)-R0*math.sin(uu),rr*np.cos(lu)-R0*math.cos(uu),lz-zz],.026*(1-.4*t),hm,7),(R0*math.sin(uu),R0*math.cos(uu),zz)),b,z0)); [HY.append((inst(bud,((rr[k])*math.sin(lu[k]),rr[k]*math.cos(lu[k])-.05,lz[k]),(a,j,0)),b+.1,z0,.055)) for k in (7,15)]
dm=beads(A_([[-.10,0,0],[0,0,.03],[.10,0,0],[0,0,.13]]),A_([.075,.07,.075,.055]),F_('flu',(.34,.60,.90),coat=.6),l=2); DR=[(inst(dm),r.uniform(-1.3,1.3),r.uniform(),r.uniform(-6,6),r.uniform(0,6,3),r.uniform(.25,1.2)) for _ in range(90)]
def frame(f):
    q=R0+0*U-E.folds(.05,10); w=np.zeros_like(U); s_=ss(f,0,30)*.0
    for d,(u,z0,wd,b) in zip(D,PT): g=.35*(b<.2)+(1-.35*(b<.2))*ss(f,b*70,b*70+34); cl=ss(f,112+7*(6-z0)*.9,146+7*(6-z0)*.9); gg=g*(1-cl); w=np.maximum(w,sm((gg*1.08-d)/.16)) if gg>.01 else w
    q=q-w*(.12+.05*CB)*E.ET; inf=.35+.65*ss(f,0,80); inf*=1-.85*ss(f,130,198); c=paint(E.base(),(inf*(.62+.25*E.N1)).ravel(),(.78,.25,.20)); c=paint(c,(np.clip(w*1.1,0,1)*.96).ravel(),(.97,.94,.84)); c=c*(1-.10*(w*np.clip(CB,0,1)).ravel())[:,None]; E.go(q,c,out=R0+.47)
    for h in HY: o,b,z0=h[:3]; g=ss(f,b*70+18,b*70+44)*(1-ss(f,104+7*(6-z0)*.9,132+7*(6-z0)*.9)); o.scale=(g*(h[3] if len(h)>3 else 1)+1e-3,)*3; hide(o,g<.02)
    for o,x,u,z0,rt,dp in DR: t=(f-(96+46*u))/46.; zz=7.4-(7.4-z0)*t if t<1 else z0; zz=7.6-13.5*max(t,0); put(o,((R0-dp)*math.sin(x),(R0-dp)*math.cos(x)*.6-.35,zz),rt+A_([0,f*.05,0]),s=1.,hide=t<0 or zz<-7)
