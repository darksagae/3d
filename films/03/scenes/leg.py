# pitting oedema: 0-60 the leg fills with water, 70-92 a thumb comes, 92-128 presses, 128-150 leaves, the pit stays (150-199)
exec(open(HERE+'/leglib.py').read()); m=vmat('skin',rough=.44,bump=.16,ns=7,coat=.18,mott=.10); V,F,N=legmesh(.06); c=legcol(V); LO_=cmesh('leg',V,F,c,m); sw=swellf(V); nails()
PT=A_([-.62,-.75,3.35]); PT=V[np.argmin(np.linalg.norm(V+N*(sw)[:,None]-PT,axis=1))]; i0=int(np.argmin(np.linalg.norm(V-PT,axis=1))); NP=N[i0]; P1=PT+NP*sw[i0]; D0=np.linalg.norm(V+N*sw[:,None]-P1,axis=1)
nm=F_('nail',(.70,.46,.38),bump=.05,mottled=.05,coat=.6,rough=.25)
KT=.60; NPt=NP; up=A_([0,0,1.]); lf=A_([-1.,-.15,0]); u_=NP*.62+up*.72+lf*.30; u_/=np.linalg.norm(u_)
T=[((0,0,.02),(1.05,0,.10),.40,.46,1.06),((1.05,0,.10),(2.5,0,.40),.46,.48,1.05),((2.5,0,.40),(4.4,.35,.55),.50,.80,1.1),((4.4,.35,.35),(6.6,.5,.2),.95,1.0,1.3),((6.4,.5,.2),(7.6,.5,.1),1.0,.9,1.3),((5.8,1.2,.2),(5.6,3.4,.2),1.10,.95,1),((5.6,3.4,.2),(5.4,12.,.2),.92,1.25,1)]
T+=[((x,-.95,-.35),(x,.75,-1.15),.52,.47,1) for x in (4.35,5.35,6.33,7.22)]+[((x,-.95,-.35),(x+.02,-.75,.55),.52,.50,1) for x in (4.35,5.35,6.33,7.22)]
TV,TF,_=solid(T,(-.8,-2.2,-2.2),(8.8,11.,2.2),.085,.22); b=np.exp(-((TV[:,0]-1.15)/.22)**2)*(TV[:,2]>.15); TV[:,2]-=.03*b*(1+np.sin(TV[:,0]*40)); tc=np.tile(SKIN,(len(TV),1))*(1+.10*nz(TV,1.2,4))[:,None]; tc=paint(tc,(1-sm((TV[:,2]+.12)/.22))*np.exp(-np.maximum(TV[:,0]-2,0)*1.5),(.58,.33,.23)); tc=paint(tc,.35*b,(.10,.045,.03)); th=empty(); o=cmesh('thumb',TV,TF,tc,m); o.parent=th
g=np.linspace(-1,1,24); Xn,Yn=np.meshgrid(g,g,indexing='ij'); rr=np.sqrt(np.clip(1-Xn**2*.9,0,1)); na=obj(np.stack([.20+.36*Xn,.27*Yn*np.sqrt(np.clip(1.1-.55*Xn**2,0,1)),.385+.035*(1-Xn**2)-.30*(.27*Yn)**2*3.2],-1).reshape(-1,3),grid(24,24)[:,::-1],nm); na.parent=th
zz_=NP-(NP@u_)*u_; zz_/=np.linalg.norm(zz_); yy_=np.cross(zz_,u_); M3=np.column_stack([u_,yy_*(1 if yy_@lf>0 else -1),zz_]);
th.matrix_world=Matrix(np.block([[M3*KT,np.zeros((3,1))],[np.zeros((1,3)),1.]]).tolist()); TH3=M3*KT
view=std((-10.2,-13.4,6.2),(-.75,0,2.55),lens=48,fs=20); cyc.area('sk',(-10,-12,9),(0,0,3),4,900,(1,.93,.86)); cyc.area('rim',(7,8,7),(0,0,4),4,1500,(1,.80,.66))
def frame(f):
    s=ss(f,4,60); a=ss(f,66,92); p=ss(f,90,108); q=ss(f,126,152); depth=.38*(p if f<126 else 1-.18*ss(f,126,150))
    W=V+N*(sw*s)[:,None]; w=np.exp(-(D0/.30)**2.6); ri=np.exp(-((D0-.50)/.20)**2); W=W-NP*(depth*w)[:,None]+NP*(.05*depth/.3*ri)[:,None]; setv(LO_,W); setc(LO_,paint(paint(c,s*np.clip(sw/.3,0,1)*.30,(.36,.19,.125)),w*depth*.9,(.40,.23,.16)))
    away=(1-a)+q; P=P1+NP*(.36*KT+.03-depth)+NP*5.*away+u_*4.*away; P=P if f<126 else P1+NP*(.36-.40)*KT+NP*5.*away+u_*4.*away; W4=np.eye(4); W4[:3,:3]=TH3; W4[:3,3]=P; th.matrix_world=Matrix(W4.tolist()); hide(th,away>.985)
