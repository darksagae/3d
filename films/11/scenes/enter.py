# bowel lining cut open (0-160): rusty iron is changed, goes through the gate, through the cell, out of the door at the base into the blood. MODE=flood: far too much iron, the lining is burned
exec(open(HERE+'/lib.py').read()); FL=os.environ.get('MODE')=='flood'; r=R3(5); W=2.15; ZT=1.75; ZB=-1.75; vm=vmat('ent',rough=.5,bump=.22,ns=6,coat=.15); NX,NZ=640,260
X=np.linspace(-6.2,6.2,NX); U=np.linspace(0,1,NZ); Xg,Ug=np.meshgrid(X,U,indexing='ij'); x=Xg.ravel(); u=Ug.ravel(); i_=np.floor(x/W+.5); lx=x/W+.5-i_; e=np.abs(lx-.5)*2; top=ZT+.10*np.sin(np.pi*lx)**.5; z=ZB+(top-ZB)*u-.05*np.sin(np.pi*lx)*(1-u); P2=np.column_stack([x,z]); n1=nz(P2,2.5,3); n2=nz(P2,8,4)
C=A_([.93,.68,.62])*(1+.04*n1+.03*n2)[:,None]; C=paint(C,sm((e-.955)/.02),(.66,.32,.32)); C=paint(C,sm((u-.955)/.02),(.80,.42,.40)); C=paint(C,(u<.018),(.70,.36,.36))
q=((lx-.5)*W/.44)**2+((z+.62+.12*np.sin(i_*2))/.60)**2; C=paint(C,sm((1-q)/.10),A_([.46,.22,.48])*(1+.12*n2)[:,None]); C=paint(C,(np.abs(q-1)<.06),(.32,.14,.36)); rel=.10*(1-e**6).clip(0,1)**.5+.10*np.sqrt(np.clip(1-q,0,1))
for k in range(5): a=1.3*k+i_*.9; mx=.5+(.30 if k%2 else -.30)+.03*np.sin(a); mz=[.95,.45,.15,-.45,-1.2][k]+.1*np.cos(a); t=((lx-mx)*W*np.cos(a)+(z-mz)*np.sin(a))**2/.040+(-(lx-mx)*W*np.sin(a)+(z-mz)*np.cos(a))**2/.011; C=paint(C,sm((1-t)/.2)*.8,(.74,.40,.30)); rel+=.03*np.sqrt(np.clip(1-t,0,1))
FACE=cmesh('ent',np.column_stack([x,-.9-rel,z]),grid(NX,NZ),np.clip(C,0,1),vm)
# upper side with its brush border
mv=F_('mv',(.92,.62,.58),bump=.15,coat=.3); mvm=tubedr(np.column_stack([np.zeros(12),np.zeros(12),np.linspace(0,.50,12)]),.052*np.sqrt(np.clip(1-np.linspace(0,1,12)**8,.02,1)),mv,8); MV=[]
for yy in np.arange(-.95,1.7,.17):
    for xx in np.arange(-5.4,5.4,.17):
        l=(xx/W+.5)%1; 
        if abs(l-.5)<.475: MV.append((inst(mvm,(xx+r.uniform(-.02,.02),yy,ZT+.10*math.sin(np.pi*l)**.5-.05),(r.uniform(-.05,.05),r.uniform(-.05,.05),0),r.uniform(.9,1.08)),xx,yy,r.uniform()))
gm=F_('dmt',(.22,.50,.72),bump=.3,nscale=7,coat=.4); GT=beads([[-.13,0,.0],[.13,0,.0],[-.12,.0,.22],[.12,0,.22],[-.14,0,-.2],[.14,0,-.2]],[.115,.115,.10,.10,.10,.10],gm); GX=[k*W+d for k in (-2,-1,0,1,2) for d in (-.52,.55)]; [inst(GT,(gx,-1.10,ZT+.02)) for gx in GX]
dm=F_('fpn',(.90,.56,.16),bump=.3,nscale=7,coat=.4); DR=beads([[-.14,0,.0],[.14,0,.0],[-.12,0,.22],[.12,0,.22],[-.12,0,-.2],[.12,0,-.2]],[.12,.12,.10,.10,.10,.10],dm); DX=[k*W+d for k in (-2,-1,0,1,2) for d in (0,)]; [inst(DR,(gx,-1.10,ZB-.02)) for gx in DX]
TV=Tube(x=(-6.4,6.4),z=-2.85,y=-.5,wall=.06,m=F_('si',(.78,.32,.30),bump=.3,nscale=4),m2=F_('so',(.84,.54,.46),bump=.3,nscale=4),n=7,Rc=.27,seed=3,sp=1.6,q=.8); closeloop(TV)
f3,f2=FE3(.085),FE(.085); TR=transf(.17); N=130 if FL else 46; A=[]
for i in range(N): g=int(r.integers(1,9)); k=int(round((GX[g]-(.0))/W)); A.append((inst(f3),inst(f2),GX[g],DX[int(np.argmin(np.abs(A_(DX)-GX[g])))],-18+i*(172./N) if not FL else -30+i*1.35,r.normal(0,1,3),r.uniform(0,6,2)))
HM=[(inst(haem(.21)),inst(f2),r.uniform(-2.6,2.6),4+i*24,r.uniform(0,6,3)) for i in range(0 if FL else 6)]
VC=[(inst(blob(F_('vc',(.98,.80,.20),coat=.4),5,.12,4)),r.uniform(-3.5,3.5),r.uniform(2.6,4.6),r.uniform(0,6,3)) for _ in range(0 if FL else 14)]; LEAK=[(inst(rbcd(.20)),r.uniform(-3.2,3.2),40+i*2.2,r.uniform(0,6,3),r.normal(0,1,2)) for i in range(48 if FL else 0)]
CAR=[(inst(TR),i) for i in range(12)]
view=std((.7,-12.6,2.0),(0,0,.15),fs=2.0)
def frame(f):
    TV.set(lambda x:.62+0*x,f,T=20,v=1.); bn=ss(f,30,140) if FL else 0
    if FL:
        c=paint(C,.75*bn*sm((u-(1-.55*bn)+.10*n1)/.12),(.50,.06,.05)); setc(FACE,np.clip(c,0,1))
        for o,xx,yy,h in MV: k=1-.92*ss(f,24+80*h,60+80*h)*(1 if h<.75 else 0); o.scale=(1,1,max(.05,k))
    for a,b,gx,dx,t0,v,ph in A:
        d=f-t0; s0=A_([gx+1.1*v[0],-1.25+.10*v[1],4.9+.4*v[2]]); g1=A_([gx,-1.30,ZT+.62]); g2=A_([gx,-1.32,ZT-.45]); m=A_([gx+.08*v[0],-1.28,-.75]); g3=A_([dx,-1.30,ZB+.40]); g4=A_([dx,-1.30,ZB-.42]); pts=[s0,g1,g2,m,g3,g4]; T=[0,44,62,86,108,122]
        if d<=0: put(a,s0,hide=d<-24); a.location=(s0[0],s0[1],s0[2]+max(0,-d)*.03); put(b,hide=True); continue
        k=min(4,int(np.searchsorted(T,d,'right'))-1) if d<122 else 5
        if k<5: h=ST((d-T[k])/(T[k+1]-T[k])) if k in(0,) else (d-T[k])/(T[k+1]-T[k]); p=pts[k]*(1-h)+pts[k+1]*h
        else: e_=d-122; zq=-2.85+.18*v[2]*.5; w=ST(cl(e_/16.)); p=A_([dx+.055*max(0,e_-6)*1.2,-1.25,(ZB-.42)*(1-w)+zq*w])
        p=p+A_([.06*math.sin(f*.13+ph[0]),0,.06*math.cos(f*.11+ph[1])])*(1 if d<40 else .4); new=d>38; put(a,p,hide=new or p[0]>6); put(b,p,hide=(not new) or p[0]>6)
    for h_,b,hx,t0,rt in HM:
        d=f-t0; hx=round(hx/W)*W+.85; u1=ST(cl(d/50.)); u2=ST(cl((d-50)/40.)); p=A_([hx,-1.32,4.8])*(1-u1)+A_([hx,-1.32,ZT-.1])*u1; p=p+A_([-.25,0,-1.35])*u2; sp=ss(d,78,96); put(h_,p,(rt[0]*(1-u2)+.3,rt[1]*(1-u2),rt[2]*.2),s=1-.55*sp,hide=d<-10 or d>130); e_=max(0,d-84); put(b,p+A_([-.15*min(1,e_/20.),-.05,-.045*e_]),hide=d<-10 or p[2]-.045*e_<ZB+.3)
        if d>112: h_.scale=(max(1e-3,.45*(1-(d-112)/18.)),)*3
    for o,x_,z_,ph in VC: put(o,(x_+.3*math.sin(f*.04+ph[0]),-1.2,z_+.25*math.cos(f*.05+ph[1])),ph+f*.02)
    for o,x0,t0,rt,v in LEAK: d=max(0,f-t0); w=1-math.exp(-d/26.); put(o,(x0+.5*v[0]*w,-1.35-.1*abs(v[1]),ZT-.3+(1.2+.7*abs(v[1]))*w),rt+w*2,s=min(1,d/8.)+1e-3,hide=d<=0)
    for o,i in CAR: xx=-6.6+((i*1.1+f*.066)%13.2); put(o,(xx,-1.22,-2.85+.22*math.sin(i*2.3)),(i,i*2+f*.02,i*.7))
