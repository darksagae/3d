# liver cell surface: LDL receptors catch LDL and carry it in. frames 0..160; more receptors appear after 50 (statin)
r=np.random.default_rng(6); v3,f3=kit.icosphere_pts(3); f3=np.array(f3); v5,f5=kit.icosphere_pts(5); f5=np.array(f5)
hd=cyc.flesh('hd',(.80,.42,.30),sss=0,rough=.38,bump=.12,nscale=8,mottled=.12,coat=.25); tl=cyc.flesh('tl',(.92,.80,.55),sss=0,rough=.5,bump=.1,nscale=8,mottled=.1,coat=.1); rc=cyc.flesh('rc',(.10,.46,.52),sss=0,rough=.38,bump=.25,nscale=9,mottled=.15,coat=.3); ld=cyc.flesh('ld',(.93,.55,.06),sss=0,rough=.35,bump=.35,nscale=14,mottled=.2,coat=.3); ap=cyc.flesh('ap',(.42,.55,.66),sss=0,rough=.4,bump=.2,nscale=9,mottled=.1,coat=.2)
# membrane sheet: two rows of lipid heads, section edge at the front
hm=kit.mesh_obj('hm',v3*.105,f3,hd,link=False).data; HP=[]
XS=np.arange(-5.4,5.5,.165); YS=np.arange(-1.2,4.4,.165)
def tpos(q): return -4.4+2.2*q
PIT=.9
for i,x in enumerate(XS):
    for j,y in enumerate(YS):
        xx=x+(j%2)*.1
        HP.append((kit.instance('h',hm),xx,y,0)); 
        if j<3: HP.append((kit.instance('h',hm),xx,y,1))
tm=kit.mesh_obj('tm',v3*np.array([.035,.035,.20]),f3,tl,link=False).data
for x in XS:
    for q in (0,1): HP.append((kit.instance('t',tm),x,-1.2,2+q))
# receptor: stem, bent arm of small beads
def bead(P,R): return np.vstack([v3*R[i]*(1+.05*nz(v3,5,i))[:,None]+P[i] for i in range(len(P))]),np.vstack([f3+len(v3)*i for i in range(len(P))])
th=np.linspace(0,1,9); P=np.column_stack([.62*np.sin(th*2.2)*.8,0*th,1.05*th+.05-.25*th**3]); P=np.vstack([[0,0,-.75],[0,0,-.62],[0,0,-.49],[0,0,-.36],[0,0,-.23],[0,0,-.1],P]); RV,RF=bead(P,[.13]*2+[.10]*4+[.10]*3+[.15,.17,.17,.15,.13,.12]); rme=kit.mesh_obj('rc',RV,RF,rc,link=False).data
R_=.36; lme=kit.mesh_obj('lme',v3*R_*(1+.03*nz(v3,6,2))[:,None],f3,ld,link=False).data; t=np.linspace(0,2*np.pi*.86,60); b=np.column_stack([np.cos(t),np.sin(t),.28*np.sin(3*t)]); b=b/np.linalg.norm(b,axis=1)[:,None]*R_*1.03; bme=kit.tube_mesh('bme',b,.055,8); bme.materials.clear(); bme.materials.append(ap)
SP=[(-1.55,-.75,-40),(.95,-.55,-40),(2.6,.9,-40),(-.25,.75,50),(-2.75,.55,58),(2.15,-.85,66),(-.45,-.95,74),(1.2,2.1,82),(-1.7,2.3,90),(3.4,2.5,70)]
RS=[(kit.instance('r',rme),kit.instance('l',lme),kit.instance('b',bme),x,y,t0,max(t0+22,8+18*i),r.uniform(-3,3),r.uniform(0,6,3)) for i,(x,y,t0) in enumerate(SP)]
FL=[(kit.instance('l',lme),kit.instance('b',bme),r.uniform(-6,6),r.uniform(0,4),r.uniform(2.3,4.8),r.uniform(0,6,3)) for _ in range(22)]
cam=kit.camera(40); world(bg=(.040,.012,.014)); area3()
def frame(f):
    for a,b,x,y,z,rt in FL: 
        for o in (a,b): o.location=((x+f*.03+6)%12-6,y,z+.1*math.sin(f*.05+x)); o.rotation_euler=tuple(rt+f*.02)
    dips=[]
    for o,l,b,x,y,t0,ta,x0,rt in RS:
        k=float(sm((f-t0)/14)); u=(f-ta)/26.; e=float(sm((u-1.3)/1.6)); dz=-1.15*e; dips.append((x,y,e)); o.hide_render=k<=.02; o.location=(x,y,-1.5*(1-k)+dz); hid=u<-.5
        end=np.array([x+.42,y,1.18+dz]); p=np.array([x+x0*.6,y+.6,4.6])*(1-float(sm(u)))+end*float(sm(u))
        for q in (l,b): q.hide_render=hid; q.location=tuple(p); q.rotation_euler=tuple(rt+(1-min(max(u,0),1))*3)
    for o,x,y,k in HP:
        z=.0
        for dx,dy,e in dips: z-=1.15*e*math.exp(-((x-dx-.2)**2+(y-dy)**2)/.55)
        o.location=(x,y,z+(0,-.62,-.19,-.43)[k])
    kit.look(cam,(.6,-11.6,4.6),(0,.4,.35),(0,0,1)); cam.data.dof.use_dof=True; cam.data.dof.focus_distance=11.6; cam.data.dof.aperture_fstop=1.
