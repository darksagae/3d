# in the shallow water. An egg opens (22-44), the larva swims to the snail (44-84) and goes in (84-98). Weeks later: cercariae leave the snail (112-175) and swim to the foot (150-239)
exec(open(HERE+'/lib.py').read()); r=R3(4)
fv,ff,fj=foot(0.,leg=13.,h=.058); S_=.62; FP=A_([1.10,.9,-1.55]); FO=handobj(None,fv,ff,footcol(fv,ff,fj),'ft'); FO.scale=(S_,)*3; FO.location=tuple(FP)
fv2,ff2,fj2=foot(0.,leg=13.,h=.075); FO2=handobj(None,fv2*A_([1,-1,1]),ff2[:,::-1],footcol(fv2,ff2,fj2),'ft2'); FO2.scale=(S_,)*3; FO2.location=(1.75,3.3,-1.45)
BZ=-2.52
xg=np.linspace(-9,9,150); yg=np.linspace(-4.2,15,130); X,Y=np.meshgrid(xg,yg,indexing='ij'); P=np.column_stack([X.ravel(),Y.ravel()]); Z=BZ+.13*nz(P,.9,3)+.04*nz(P,3.4,5)-.02*(Y.ravel()); c=np.tile(A_([.30,.23,.14]),(len(P),1))*(1+.13*nz(P,2.4,6)+.09*nz(P,9,7))[:,None]; cmesh('bed',np.column_stack([P,Z]),grid(150,130)[:,::-1],c,vmat('bedm',rough=.85,bump=.6,ns=18,coat=0,mott=.15))
fz_=np.linspace(0,-7,50); Fx,Fz=np.meshgrid(xg,fz_,indexing='ij'); z0=Z.reshape(150,130)[:,0]; Q2=np.column_stack([Fx.ravel(),(z0[:,None]+Fz).ravel()]); lay=np.sin(Fz.ravel()*5+1.2*nz(Q2,.8,4)); cmesh('cutb',np.column_stack([Q2[:,0],-4.2+.05*nz(Q2,3,3)+.10*np.minimum(-Fz.ravel(),1)*0,Q2[:,1]]),grid(150,50),np.tile(A_([.17,.125,.075]),(len(Q2),1))*(1+.14*lay+.12*nz(Q2,6,8))[:,None],vmat('bedm'))
pb=[ball(F_(f'pb{k}',q,rough=.6,bump=.3,nscale=8,coat=.1),3,(1,.8,.6),b=.12,fr=2,seed=k) for k,q in enumerate(((.36,.30,.24),(.24,.21,.18),(.44,.36,.26)))]
for k in range(120): x,y=r.uniform(-6,6),r.uniform(-3.4,9); inst(pb[k%3],(x,y,BZ+.04-.02*y),r.uniform(0,3,3),r.uniform(.05,.22))
wd=F_('weed',(.13,.30,.08),rough=.45,bump=.3,nscale=6,mottled=.3,coat=.3); lf=data(np.vstack([np.column_stack([np.linspace(0,1,12),.13*np.sin(np.pi*np.linspace(0,1,12))**.7*g,.10*np.sin(np.linspace(0,2.6,12))]) for g in (-1,0,1)]),np.vstack([grid(3,12)]),wd)
WE=[]
for k in range(17):
    x,y=(-2.35,-.35) if k==0 else (r.uniform(-4.2,3.8),r.uniform(1.8,7)); h=2.9 if k==0 else r.uniform(1.5,3.3); e=empty((x,y,BZ-.03*y)); z=np.linspace(0,h,40); Q=np.column_stack([.22*np.sin(z*.9+k),.1*np.cos(z+k),z]); inst(tubedr(Q,np.linspace(.055,.02,40),wd,8),par=e)
    for j in range(int(h*6)): u=(j+.5)/(h*6); i=int(u*39); inst(lf,Q[i],(r.uniform(-.3,.3),-.45-.3*r.uniform(),j*2.4),(.75-.35*u)*r.uniform(.8,1.1),par=e)
    WE.append((e,k))
SN,mth,hd=snail(R=.92,col=(.27,.145,.065)); SP=A_([-1.75,-.95,-.75]); SN.location=tuple(SP); inst(ball(F_('leafb',(.16,.36,.10),bump=.3,coat=.3),4,(1.25,.62,.05),b=.10,fr=2),(-1.55,-.80,-1.98),(0,-.05,0))
hdw=SP+hd*1.; mthw=SP+mth
W0=2.35; wx=np.linspace(-9,9,110); wy=np.linspace(-4.5,16,90); WX,WY=np.meshgrid(wx,wy,indexing='ij'); wm=see('surf',(.55,.80,.80),.20,rough=.05,coat=1.); WS=obj(np.column_stack([WX.ravel(),WY.ravel(),0*WX.ravel()+W0]),grid(110,90)[:,::-1],wm)
motes=[(inst(ball(F_('mote',(.62,.66,.50)),1),A_([r.uniform(-4,4),r.uniform(-3,6),r.uniform(-2.3,2.2)])),r.uniform(0,6),r.uniform(.010,.026)) for _ in range(110)]
for o,_,s in motes: o.scale=(s,)*3
EG,lv,ey=egg(.42,.17); EPp=A_([.35,-1.7,-2.02]); EG.location=tuple(EPp); EG.rotation_euler=(0,-.12,.25); cap=inst(ball(see('eggs',(.86,.62,.26),.42),3,(.10,.15,.15)),(.36,0,0),par=EG); MI=mirac()
CM=[cercaria_me(k*np.pi/4,.36) for k in range(8)]; CE=[]
for k in range(74): t0=112+62*r.uniform(); v=r.normal(0,1,3); u=r.uniform(); fz=r.uniform(-1.05,1.55); tg=FP+S_*A_([-.42 if fz>-.2 else r.uniform(-.4,1.9),-.62-.12*r.uniform(),fz if fz>-.2 else -.55]); CE.append((inst(CM[0]),t0,v,u,tg,k))
world(col=(.16,.30,.30),k=1.0,bg=(.022,.075,.075)); cyc.area('sun',(-3,-5,11),(0,0,-1),3.5,2300,(1.,.97,.84)); cyc.area('f',(3,-14,3),(0,0,-.5),8,520,(.78,.95,1)); cyc.area('r',(7,9,6),(0,0,0),5,900,(.7,.95,.9)); c_=kit.camera(44); c_.data.dof.use_dof=True; c_.data.dof.aperture_fstop=5.
def frame(f):
    setv(WS,np.column_stack([WX.ravel(),WY.ravel(),W0+.05*np.sin(WX.ravel()*1.6+f*.10)+.035*np.sin(WY.ravel()*2.1-f*.13+WX.ravel())]))
    for e,k in WE: e.rotation_euler=(0,.05*math.sin(f*.05+k),0)
    for o,p,s in motes: o.location.z+=0
    SN.rotation_euler=(0,.035*math.sin(f*.05),0)
    op=ss(f,22,40); cap.location=(.36+.30*op,0,.16*op); cap.rotation_euler=(0,1.4*op,0); lv.hide_render=f>=30; ey.hide_render=f>=30; EG.rotation_euler=(0,-.12+.03*math.sin(f*.5)*(f<34),.25)
    u=ss(f,30,46); w=float(np.clip((f-44)/42.,0,1)); d0=EPp+A_([.10,-.02,0]); d1=EPp+A_([.95,-.25,.12]); path=sp([d1,(.75,-1.9,-.9),(-.35,-1.8,-.35),(-.80,-1.6,-.95),mthw+A_([.55,-.25,-.30])],90); p=lerp(d0,d1,u) if f<44 else path[int(w*89)]; q=path[min(89,int(w*89)+3)]-path[max(0,int(w*89)-3)] if f>=44 else A_([1,-.2,.1]); g=ss(f,84,98); p=lerp(p,mthw+A_([.28,.0,-.24]),g)
    put(MI,p,(f*.25,-math.atan2(q[2],q[0]),0),.62*(1-.55*g),hide=f<30 or f>97); MI.rotation_euler=(f*.25,-math.atan2(q[2],q[0]),0)
    for o,t0,v,u0,tg,k in CE:
        a=float(np.clip((f-t0)/(66.+16*u0),0,1)); s0=mthw+A_([.35,-.12,-.25]); m1=A_([-.35+.7*v[0],-1.9-.5*abs(v[1]),.15+1.0*v[2]]); P=(1-a)**2*s0+2*a*(1-a)*m1+a*a*tg; T=2*(1-a)*(m1-s0)+2*a*(tg-m1); T=T/(np.linalg.norm(T)+1e-9); wob=.07*(1-a)*A_([math.sin(f*.3+k),0,math.cos(f*.27+k)]); o.data=CM[int((f*1.1+k*3)%8)] if a<1 else CM[int((f*.7+k*3)%8)]; X=A_(T); 
        Y=np.cross([0,0,1.],X); Y/=np.linalg.norm(Y)+1e-9; basis(o,X,Y,np.cross(X,Y),P+wob-X*.18*(a>=1),max(.35,min(1,(f-t0)/10.+.35))); o.hide_render=f<t0
    z=ss(f,150,225); loc=lerp((-.4,-14.2,1.0),(.75,-12.4,.6),z); t=lerp((-.10,0,-.55),(.45,0,-.62),z); kit.look(c_,tuple(loc),tuple(t)); c_.data.dof.focus_distance=float(np.linalg.norm(loc-t))-1.1
