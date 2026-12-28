# how a steroid works: 0..59 inflamed genes send out messages (loop); 60..150 the steroid passes the cell skin, joins its receptor, enters the nucleus and sits on the DNA; 150..230 the messages stop
exec(open(HERE+'/lib.py').read()); r=R3(9); ZT=3.15; ZN=-.35
X=np.linspace(-8,8,160); Z=np.linspace(-12,10,300); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); n1=nz(q,.8,3,20); z_=q[:,1]+.12*n1; arc=lambda x:ZN+.30-.055*x**2
w1=sm((z_-3.5)/.7+.5); w2=sm((z_-(-.3-.03*q[:,0]**2))/.9+.5); c=A_([.20,.10,.095])*w1[:,None]+A_([.40,.20,.17])*(w2*(1-w1))[:,None]+A_([.17,.07,.20])*(1-w2)[:,None]; cmesh('bed',np.column_stack([q[:,0],5.2+0*n1,q[:,1]]),grid(160,300)[:,::-1],np.clip(c*(1+.10*n1)[:,None],0,1),vmat('bed',rough=.9,bump=.35,ns=1.6,coat=0,mott=.25))
M1=Mem(h=.17,r=.088,col=(.90,.60,.48)); [setattr(o.location,'z',o.location.z+ZT) for o,*_ in M1.o]
PX=(-2.3,.35,2.75); ho=lambda x,y,rr:np.min([np.hypot(x-p,y+.55) for p in PX],0)<.40
M2=Mem(h=.17,r=.080,col=(.62,.44,.74),tails=True); P0=A_([[x,y,z] for _,x,y,z,_ in M2.o])
for (o,*_),p in zip(M2.o,P0): o.location=(p[0],p[1],p[2]+arc(p[0])); o.hide_render=bool(ho(p[0],p[1],0))
pm=F_('pore',(.36,.60,.62),bump=.3,coat=.3)   # pores in the wall of the nucleus
for p in PX: [inst(ball(pm,3,(.15,.15,.30),b=.05),(p+.38*math.cos(a),-.55+.38*math.sin(a),arc(p)-.16)) for a in np.linspace(0,2*np.pi,9)[:-1]]
DZ=-2.75; dfn=lambda P:P+np.column_stack([0*P[:,0],-.35+0*P[:,0],DZ+.16*np.sin(P[:,0]*.8)]); dna(L=13,r=.40,turns=7.5,fn=dfn)
# gene switches on the DNA, reading machines, and message strands
SX=(-2.05,.45,2.85); tf=F_('tf',(.84,.24,.16),bump=.3,coat=.3); TFb=[inst(beads([[-.20,0,.05],[.20,0,.05],[0,-.05,.30]],[.22,.22,.20],tf),(x,-.42,DZ+.52)) for x in SX]
pl=F_('pol',(.86,.66,.30),bump=.3); PO=[inst(beads([[-.17,0,0],[.17,0,0],[0,.05,.24],[0,.0,-.24]],[.25,.25,.24,.22],pl),(x+.75,-.5,DZ+.18)) for x in SX]
rm=glow('rna',(1.,.70,.22),.35); t=np.linspace(0,1,30); RN=tubed(np.column_stack([.10*np.sin(t*17),.06*np.cos(t*13),(t-.5)*1.05]),.050,rm,8); MR=[(inst(RN),j,u) for j in range(3) for u in (0,1/3.,2/3.)]
# steroid (teal, four joined rings) and its receptor (grey blue, two arms)
sm_=glow('ster',(.10,.74,.74),.35); a6=np.arange(6)*np.pi/3; rg=lambda cx,cz:np.column_stack([cx+.085*np.cos(a6),0*a6,cz+.085*np.sin(a6)]); ST=cen(beads(np.vstack([rg(0,0),rg(.15,0),rg(.23,.13),rg(.38,.13)]),.052,sm_,l=2))
rc=F_('gr',(.50,.58,.76),bump=.3,coat=.35); GR=beads([[-.30,0,.02],[-.20,.04,-.24],[.30,0,.02],[.20,.04,-.24],[0,.12,.0],[0,.05,-.44]],[.20,.19,.20,.19,.22,.17],rc)
RS=[(inst(GR),A_([x,-.75,z]),j) for j,(x,z) in enumerate(((-2.55,1.55),(-.35,1.35),(2.15,1.6)))]; SS=[(inst(ST),j,1.) for j in range(3)]+[(inst(ST),3+i,0) for i in range(9)]; V=[r.normal(0,1,3) for _ in range(12)]
view=std((.7,-12.4,2.2),(0,0,.25),fs=30); W=[62,70,78]
def frame(f):
    for o,j,u in MR:   # messages: made at the gene, leave through the pore, go up to the ribosomes
        P=60.; n=f/P+u; k=n%1; born=f-k*P; on_=born<W[j]+76; a=A_([SX[j]+.80,-.75,DZ+.55]); b=A_([PX[j],-.62,arc(PX[j])-.2]); c_=A_([PX[j]+.5*math.sin(j*2.+1),-.85,1.95]); s=sm(k/.55) if k<.55 else 1; p=a*(1-s)+b*s if k<.55 else b*(1-(k-.55)/.45)+c_*(k-.55)/.45; put(o,p,(0,.35*math.sin(k*9+j),k*3),s=max(min(k*6,(1-k)*7,1),1e-3),hide=not on_)
    for j,o in enumerate(PO): k=1-ss(f,W[j]+72,W[j]+92); o.location=(SX[j]+.75+.10*math.sin(2*np.pi*f/30.+j)*k+.35*(1-k),-.5-.5*(1-k),DZ+.18+.75*(1-k))
    for j,o in enumerate(TFb): k=ss(f,W[j]+66,W[j]+88); o.location=(SX[j]-.55*k,-.42-.55*k,DZ+.52+.95*k); o.rotation_euler=(0,.7*k,0)
    for o,p0,j in RS:   # receptor waits in the cell, then carries the steroid through the pore on to the DNA
        a=W[j]+22; k1,k2=ss(f,a,a+22),ss(f,a+22,a+44); w=1-ss(f,a-4,a); b=A_([PX[j],-.62,arc(PX[j])+.05]); d=A_([SX[j],-.62,DZ+.62]); p=p0*(1-k1)+b*k1 if k2<=0 else b*(1-k2)+d*k2; p=p+A_([.08*math.sin(2*np.pi*f/60.+j),0,.08*math.cos(2*np.pi*f/60.+j)])*w; put(o,p,(0,.3*math.sin(k1*3.14),0)); so=SS[j][0]
        s0=A_([p0[0]+.3,-1.2,6.6]); u=ss(f,W[j]-30,W[j]+18); seat=A_(p)+A_([0,-.22,.10]); put(so,s0*(1-u)+seat*u,(0,2.5*(1-u),0),hide=f<W[j]-30)
    for i,(o,_,_2) in enumerate(SS[3:]):
        v=V[i]; t0=34+i*7; k=(f-t0)/130.; put(o,(-3.4+i*.85,-1.35-.1*v[0],6.6-(3.0+.45*v[1])*min(max(k,0)*2.2,1)**.8+.12*math.sin(k*20+v[1])-1.1*max(k-.45,0)),(0,k*5+v[2],0),hide=k<0)
