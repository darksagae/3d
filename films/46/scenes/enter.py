# HBV finds NTCP on the liver cell, the membrane folds around it (56-118), the bubble pinches off, opens, and the core goes in. 0..200
# VAC=1: antibodies cover the coat, it cannot hold the door and drifts away. 0..160
exec(open(HERE+'/lib.py').read()); VC=bool(os.environ.get('VAC')); Rv=.92; HX=.02
M_=Mem(x=(-5.4,5.5),h=.155,r=.080,col=(.80,.46,.34)); V=hbv(Rv,None,n=170); core_=V['core']['e']; nt=beads([[.13*math.cos(a),.13*math.sin(a),z] for a in np.arange(9)*2*np.pi/9 for z in (-.44,-.24,-.04,.10)],.075,F_('ntcp',(.30,.62,.56),bump=.2,coat=.35))
NT=[(inst(nt),x,y,0) for x,y in ((-.42,-1.05),(.46,-1.0),(-2.5,-.9),(2.75,-.7),(-3.6,.8),(-1.3,1.5),(1.7,1.4),(3.9,1.5),(.2,.7))]; bs=blob(F_('bsalt',(.80,.78,.26),coat=.4),3,.075,2,l=2); BS=[(inst(bs),i,u) for i in (2,3) for u in (0,.33,.66)]
rb=LoopRed(5,(-15,15),(10,16),(4,13),3.0,200,4); view=std((.7,-12.6,2.1),(0,0,-.35)); hm=ball(F_('hd(0.8, 0.46, 0.34)',(.80,.46,.34),rough=.38,bump=.12,nscale=8,mottled=.12,coat=.25),2)
VE=[(inst(hm),d,q) for d,q in zip(fib(420),R3(5).uniform(0,1,420)) if d[1]>-.30]; RB=Rv*1.28; q_=R3(6); mi=[inst(ball(MI(),4,(.62,.34,.32),b=.06,fr=6,seed=i),p,(0,a,0)) for i,(p,a) in enumerate((((-2.5,1.2,-3.1),.3),((2.6,.9,-2.6),-.5),((1.9,1.3,-5.),.2),((-2.1,.8,-5.3),-.3)))]
AB=[(inst(antibody(.42)),d,q_.uniform(0,1),q_.uniform(0,6,3)) for d in fib(26)] if VC else []
def path(f):
    if VC: a=ss(f,0,70); b=ss(f,92,160); return A_([1.5*(1-a)-2.1*b,-1.0,4.6*(1-a)+2.05*a+.10*math.sin(f*.12)*a+2.0*b])
    a=ss(f,0,46); w=ss(f,56,112); dn=ss(f,112,136); return A_([1.3*(1-a)+HX,-1.0,4.6*(1-a)+(Rv+.30)*a-(2.45)*w-.35*dn])
def frame(f):
    rb.go(f); c=path(f); w=0 if VC else ss(f,56,112); pin=0 if VC else ss(f,106,118); op=0 if VC else ss(f,136,166); dn=0 if VC else ss(f,158,200)
    put(V['e'],c,(0,.10*math.sin(f*.09)+(.9*(1-ss(f,0,46))),.2*math.sin(f*.05)))
    for o,d in V['S']: k=1-ss(op*1.6-(d@A_([.3,-.4,.8])+1)*.3,0,.55); o.location=tuple(d*Rv*1.03*(1+.30*(1-k))); o.scale=tuple(A_([1,1,1.5])*Rv*.10*max(k,1e-3)); o.hide_render=k<=.01
    for o in V['shell']: o.scale=(1,)*3; o.hide_render=op>.30
    put(core_,(0,-.1*dn,-1.35*dn),(0,.8*dn,0))
    def zf(x,y):
        q=np.sqrt((x-HX)**2+(y+1.0)**2); cz=c[2]; z=0*x; dx=0*x; dy=0*y
        if VC: return z
        dep=max(0,RB-cz)*(1-pin) if w>0 else 0
        if dep>0:
            s=np.clip(q/2.0,0,1); th=np.pi*(1-s)**1.0*min(1,dep/(1.9*RB)); m=q<2.0; zz=cz-RB*np.cos(np.pi-0*th)*0
            t=np.clip((2.0-q)/2.0,0,1); L_=t*np.pi*min(1,dep/(1.75*RB)); r_=RB*np.sin(np.pi-L_) if False else None
            a0=min(np.pi*.93,math.acos(max(-1,min(1,(cz-dep*0)/RB))) if abs(cz)<RB else np.pi*.93)   # opening angle of the cup, measured from the bottom
            A=a0*(q/1.55); inside=q<1.55; rr=RB*np.sin(A); zz=cz-RB*np.cos(A); rim=RB*math.sin(a0); ztop=min(0,cz-RB*math.cos(a0)); out=(q>=1.55)&(q<2.6); u=(q-1.55)/1.05; r_out=rim+(2.6-rim)*u; z_out=ztop*(1-sm(u))
            rn=np.where(inside,rr,np.where(out,r_out,q)); z=np.where(inside,zz,np.where(out,z_out,0)); k=np.where(q>1e-6,rn/np.maximum(q,1e-6),1); g=ss(f,56,64); k=1+(k-1)*g; z=z*g; dx=(x-HX)*(k-1); dy=(y+1.0)*(k-1)
        z=z*(1-pin); dx=dx*(1-pin); dy=dy*(1-pin); return z,np.column_stack([dx,dy])
    M_.go(zf,(lambda x,y,q:(np.sqrt((x-HX)**2+(y+1.0)**2)<1.5)&(f>=106)&(f<112+10*q[:,1])) if not VC else None)
    for o,d,q in VE: k=ss(f,104,108)*(1-ss(f,126+26*q,132+26*q)); put(o,c+d*RB,s=.085*k+1e-4,hide=k<=.01 or VC)
    for o,x,y,_ in NT:
        z,D=(zf(A_([x]),A_([y])) if not VC else (A_([0.]),np.zeros((1,2)))); near=abs(x-HX)<.7 and y<-.9 and not VC; put(o,(x+D[0,0],y+D[0,1],z[0]),(0,(.25*np.sign(x)*w if near else 0),0),hide=near and f>104)
    for o,i,u in BS: k=(f/50.+u)%1; x,y=NT[i][1:3]; put(o,(x+.25*(1-k)*math.sin(6*u+4*k),y-.12,1.9-4.0*k),s=min(1,6*k,6*(1-k))+1e-3)
    for o,d,u,rt in AB: a=ss(f,28+34*u,62+34*u); far=A_([(4.2+abs(d[0]))*(1 if d[0]>0 else -1) if d[2]<.35 else 4*d[0],2*d[1],.2+4*max(d[2],0)]); p=(c+far)*(1-a)+(c+d*(Rv+.40))*a; aim(o,-d) if a>=1 else None; e0=Vector(-d).to_track_quat('Z','Y').to_euler(); put(o,p,A_(e0)+rt*(1-a),hide=False)
