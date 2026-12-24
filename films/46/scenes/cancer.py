# 0-58 close to one liver cell's nucleus: a piece of viral DNA (green) is pasted into our DNA (violet), aflatoxin (yellow) sticks to it; 58-84 the camera moves back; 84-190 this cell divides again and again and pushes its neighbours; 130-215 new arteries grow to it. 0..220
exec(open(HERE+'/lib.py').read()); r=R3(7); view=std((.0,-13.0,1.2),(0,0,-.4)); CX=A_([.10,.55]); q=R3(3)
# growth, worked out beforehand in the plane
F1=221; pos=[]; rad=[]; tum=[]; born=[]; RN=.86; RT=.60
for i in range(-4,5):
    for j in range(-5,6): p=A_([i*1.70+(j%2)*.85,j*1.47])+CX+q.normal(0,.05,2)*(abs(i)+abs(j)>0); pos.append(p); rad.append(RN); tum.append(i==0 and j==0); born.append(-99)
pos=A_(pos); rad=A_(rad); tum=np.array(tum); born=A_(born); lv=[]; i0=int(np.where(tum)[0][0]); pos[i0]=CX; H_=[]; Rd=[]; bt={92:1,108:2,122:4,135:8,148:14,162:18,176:16}; home=pos.copy()
for f in range(F1):
    if f in bt:
        T=np.where(tum)[0]; T=T[np.argsort(q.uniform(size=len(T)))][:bt[f]]; 
        for i in T: a=q.uniform(0,6.28); pos=np.vstack([pos,pos[i]+.05*A_([math.cos(a),math.sin(a)])]); home=np.vstack([home,pos[i]]); rad=np.r_[rad,.05]; tum=np.r_[tum,True]; born=np.r_[born,f]
    tg=np.where(tum,RT if f>92 else RN,RN); 
    if f>=88: rad=np.where(tum,rad+(RT*(1+.15*np.sin(np.arange(len(rad))*2.3))-rad)*.12,rad)
    for _ in range(14):
        d=pos[:,None]-pos[None]; n=np.linalg.norm(d,axis=2)+np.eye(len(pos))*9; ov=np.clip((rad[:,None]+rad[None])*.96-n,0,None); mv=(d/n[...,None]*ov[...,None]*.24).sum(1); pos=pos+np.clip(mv,-.08,.08)
    H_.append(pos.copy()); Rd.append(rad.copy())
cs=A_([h[tum[:len(h)]].mean(0) for h in H_])-CX; cs[:88]=0; ks=np.ones(21)/21; cs=np.column_stack([np.convolve(np.pad(cs[:,i],10,'edge'),ks,'valid') for i in (0,1)]); H_=[h-c for h,c in zip(H_,cs)]
NC_=len(pos); tm,tc=F_('tm',(.50,.24,.12),bump=.4),F_('tc',(.86,.62,.36),rough=.55,bump=.5,nscale=6,mottled=.4); C=[]; r2=R3(9)
for i in range(NC_):
    p=home[i]
    if not tum[i]: C.append(hepatocyte(1.,i,l=3,n=(14,8)) if np.linalg.norm(H_[0][min(i,len(H_[0])-1)]-A_([0,-.4]))<8.2 and abs(H_[0][i][0])<4.6 else None)
    elif i!=i0: C.append(Cell(1.,i,mem=tm,cyt=tc,nucm=F_('tn',(.26,.07,.30),bump=.5,nscale=5,mottled=.4),nuc=((r2.uniform(-.14,.14),r2.uniform(-.12,.12),r2.uniform(.42,.56),r2.uniform(.40,.54),0),),gran=((MI(),5,.03,.05),),rough=.09,squash=(1,.8,1),l=3))
    else: C.append(None)
om,oc,on=F_('om',(.62,.26,.16),bump=.35),F_('oc',(.80,.46,.32),rough=.6,bump=.5,nscale=7,mottled=.35),F_('on',(.34,.12,.30),bump=.3,mottled=.3)
C0=Cell(1.,30,mem=om,cyt=oc,nuc=(),gran=((MI(),30,.03,.055),(GL(),18,.025,.05)),rough=.03,squash=(1,.8,1),l=5); 
for g in list(C0.G):
    if abs(g[0].location.x)<.44 and abs(g[0].location.z)<.44: g[0].scale=(1e-3,)*3
ne=empty(); ne.parent=C0.e; NR=.38; v,f_=ico(5); w=v*NR*(1+.03*nz(v,3,2))[:,None]; k=v[:,1]>-.1; G=f_[k[f_].all(1)]; NY=-.72; inst(data(w,G,on),(0,NY,0),par=ne); inst(data(w*.95,G[:,::-1],F_('oi',(.24,.12,.30),rough=.7,bump=.4,nscale=9,mottled=.3)),(0,NY,0),par=ne); a=np.linspace(0,2*np.pi,90); inst(tubed(np.column_stack([np.cos(a)*NR*.99,0*a-NR*.1,np.sin(a)*NR*.99]),.018,F_('orim',(.52,.30,.52)),8),(0,NY,0),par=ne)
def helix(x0,x1,z0,r_,m1,m2,par,n=160): t=np.linspace(x0,x1,n); O=[]; [O.append(inst(tubed(np.column_stack([t-(x0+x1)/2,r_*np.cos(t*46+k*2.4),z0+r_*np.sin(t*46+k*2.4)]),r_*.34,m,7),((x0+x1)/2,0,0),par=par)) for k,m in enumerate((m1,m2))]; return O
hd=empty((0,NY-.09,.02)); hd.parent=ne; h1,h2=F_('hd1',(.56,.38,.84),coat=.4),F_('hd2',(.82,.74,.92),coat=.4); LFT=empty(); LFT.parent=hd; RGT=empty(); RGT.parent=hd; helix(-.27,0,0,.030,h1,h2,LFT); helix(0,.27,0,.030,h1,h2,RGT); VD=empty(); VD.parent=hd; helix(-.075,.075,0,.030,F_('vd1',(.10,.66,.52),coat=.4),F_('vd2',(.62,.90,.80),coat=.4),VD); af=blob(glow('afl',(.96,.80,.16),.35),6,.034,4,l=2); AF=[(inst(af,par=hd),x,zz,x2) for x,zz,x2 in ((.21,.05,.5),(-.19,-.045,-.6),(.13,-.045,.3))]
# arteries
AR=[]; am_=F_('art',(.80,.12,.10),bump=.25,coat=.5)
def art(P,rad_,t0,t1):
    P=A_(P); cu=bpy.data.curves.new('a','CURVE'); cu.dimensions='3D'; cu.bevel_depth=rad_; cu.bevel_resolution=4; cu.resolution_u=12; s=cu.splines.new('BEZIER'); s.bezier_points.add(len(P)-1)
    for b,p,i in zip(s.bezier_points,P,range(len(P))): b.co=tuple(p); b.handle_left_type=b.handle_right_type='AUTO'; b.radius=1-.55*i/(len(P)-1)
    cu.materials.append(am_); cu.use_fill_caps=True; o=bpy.data.objects.new('a',cu); scn.collection.objects.link(o); AR.append((o,t0,t1)); return P
for k,(x,z_,b) in enumerate(((-4.2,3.6,2.5),(4.2,2.9,.6),(-4.2,-2.4,3.7),(4.3,-2.9,5.5))):
    e_=lambda q_,bb:A_([CX[0]+q_*math.cos(bb),-1.05,CX[1]+q_*math.sin(bb)]); p0=A_([x,-.95,z_]); mid=(p0+e_(1.9,b))/2+A_([.3*math.sin(k*2),-.05,.35*math.cos(k*3)]); P=art([p0,mid,e_(2.15,b),e_(1.35,b+.35),e_(.6,b+.1)],.12,124+k*5,180+k*4)
    for d,j in ((.55,0),(-.6,1)): art([P[2],e_(1.8,b+d),e_(1.45,b+d*1.7),e_(.95,b+d*1.8)],.062,166+k*4+j*5,206+k*3); 
    art([P[1],P[1]+A_([.35*math.cos(b+1.6),0,.35*math.sin(b+1.6)]),e_(2.35,b+.95),e_(1.6,b+1.05)],.055,160+k*4,204+k*3)
def frame(f):
    cu=ss(f,56,88); L0=A_([CX[0]+.02,-3.55,CX[1]+.10]); T0=A_([CX[0],-.8,CX[1]-.10]); view(tuple(L0*(1-cu)+A_([.0,-13.0,1.2])*cu),tuple(T0*(1-cu)+A_([0,0,-.4])*cu))
    P=H_[f]; R_=Rd[f]
    for i,c in enumerate(C):
        if c is None: continue
        if i>=len(P): c.e.location=(0,90,0); continue
        c.e.location=(P[i][0],.10*math.sin(i*2.) ,P[i][1]); s=R_[i]; c.e.scale=(s,s,s); c.e.rotation_euler=(0,.05*math.sin(f*.05+i),0)
    C0.e.location=(P[i0][0],0,P[i0][1]); s=R_[i0]; C0.e.scale=(s,s,s); sick=ss(f,56,100)
    for m,a0,a1 in ((om,(.62,.26,.16),(.50,.24,.12)),(oc,(.80,.46,.32),(.86,.62,.36))): R2=[n for n in m.node_tree.nodes if n.type=='VALTORGB'][0].color_ramp.elements; c_=A_(a0)*(1-sick)+A_(a1)*sick; R2[1].color=(*c_,1); R2[0].color=(*(c_*.65),1)
    ne.scale=(1+.30*sick,)*3
    op=ss(f,10,24); ins=ss(f,16,36); LFT.location=(-.075*op,0,0); RGT.location=(.075*op,0,0); VD.location=(0,-.10*(1-ins),.42*(1-ins)); VD.rotation_euler=(0,.9*(1-ins),0); VD.scale=(max(ss(f,-4,6),.001),)*3; hd.rotation_euler=(.12*math.sin(f*.06),0,.03*math.sin(f*.05))
    for o,x,zz,x2 in AF: k=ss(f,24+30*abs(x-.2),44+30*abs(x-.2)*.8); put(o,((x+(.075 if x>0 else -.075)*0)*k+x2*(1-k),-.03-.14*(1-k),zz*k+(-.36+.1*x2)*(1-k)),(k*2,x*9,0),s=1)
    for o,t0,t1 in AR: g=ss(f,t0,t1); o.data.bevel_factor_end=max(g,1e-3); o.hide_render=g<=.002
