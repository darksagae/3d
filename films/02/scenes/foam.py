# the wall in section: LDL slips between endothelial cells, a macrophage eats it and fills with fat. frames 0..160
from scipy.spatial import cKDTree
en=cyc.flesh('en',(.80,.30,.24),sss=0,rough=.4,bump=.3,nscale=4,mottled=.2,coat=.25); nu=cyc.flesh('nu',(.34,.12,.30),sss=0,rough=.45,bump=.3,nscale=6,mottled=.25,coat=.2); ld=cyc.flesh('ld',(.93,.55,.06),sss=0,rough=.35,bump=.35,nscale=14,mottled=.2,coat=.3); ap=cyc.flesh('ap',(.42,.55,.66),sss=0,rough=.4,bump=.2,nscale=9,mottled=.1,coat=.2)
mc=cyc.flesh('mc',(.60,.34,.52),sss=0,rough=.42,bump=.45,nscale=5,mottled=.2,coat=.25); cy=cyc.flesh('cy',(.74,.50,.60),sss=0,rough=.55,bump=.3,nscale=6,mottled=.25,coat=.1); fat=cyc.flesh('fat',(.96,.68,.16),sss=0,rough=.25,bump=.06,nscale=4,mottled=.08,coat=.5); co=cyc.flesh('co',(.86,.68,.58),sss=0,rough=.5,bump=.2,nscale=5,mottled=.15,coat=.1)
rb=cyc.flesh('rb',(.46,.010,.010),sss=0,rough=.42,bump=.2,nscale=9,mottled=.3,coat=.1,nscale2=2.); r=np.random.default_rng(4); v5,f5=kit.icosphere_pts(5); f5=np.array(f5); v3,f3=kit.icosphere_pts(3); f3=np.array(f3)
# endothelium: tiles, each a flat cell with a nuclear bulge
N_=56; gx=np.linspace(-1,1,N_); GX,GY=np.meshgrid(gx,gx,indexing='ij'); GXF=grid(N_,N_); GAP=0
def ecell(cx,cy_,w,l,seed):
    e=np.maximum(np.abs(GX)**5,np.abs(GY)**5); edge=(1-e).clip(0,1)**.5; top=.10*edge+.30*np.exp(-(GX/.42)**2-(GY/.42)**2)*edge; X=cx+GX*w*.5; Y=cy_+GY*l*.5; wob=.05*nz(np.stack([X,Y],-1).reshape(-1,2),1.2,3).reshape(X.shape)
    V=np.vstack([np.stack([X,Y,top+wob],-1).reshape(-1,3),np.stack([X,Y,-.14*edge+wob],-1).reshape(-1,3)]); kit.mesh_obj('e',V,np.vstack([GXF[:,::-1],GXF[:,::1]+N_*N_]),en)
MC=np.array([-1.15,.1,-2.15]); MR=1.28; w=2.05; xc=[]
for j in range(4):
    for i in range(-5,6): x=i*w+(j%2)*w/2+(.32 if i+(j%2)*.5>0 else -.0); ecell(x,-1.2+j*2.35,w*.985,2.32,i+20*j)
gapx=w*.5+.16
# collagen of the intima
for i in range(150):
    y=r.uniform(-1.4,5); z=-.35-abs(r.normal(0,1))*2.6; t=np.linspace(-8,8,50); c=np.column_stack([t,y+.35*np.sin(t*r.uniform(.4,.9)+r.uniform(0,6)),z+.22*np.sin(t*r.uniform(.4,1.1)+r.uniform(0,6))]); 
    if z>-3.6 and y<-.6: continue
    if (((c-MC)*[1,.75,1])**2).sum(1).min()<(MR*1.28)**2 and y<1.6: continue
    kit.link_mesh('col',kit.tube_mesh('col',c,r.uniform(.018,.05),7),co) if hasattr(kit,'link_mesh') else (lambda me:(me.materials.clear(),me.materials.append(co),kit.instance('col',me)))(kit.tube_mesh('col',c,r.uniform(.018,.05),7))
# LDL: round particle with a belt of apoB
R_=.17; lme=kit.mesh_obj('lme',v3*R_*(1+.03*nz(v3,6,2))[:,None],f3,ld,link=False).data; t=np.linspace(0,2*np.pi*.86,60); belt=np.column_stack([np.cos(t),np.sin(t),.28*np.sin(3*t)]); belt=belt/np.linalg.norm(belt,axis=1)[:,None]*R_*1.03; bme=kit.tube_mesh('bme',belt,.030,8); bme.materials.clear(); bme.materials.append(ap)
LD=[]
for i in range(52):
    y0=r.uniform(-1.6,3.5); z0=r.uniform(.6,2.4); kind=i<26; st=-66+i*8.4 if kind else 0; LD.append((kit.instance('l',lme),kit.instance('b',bme),y0,z0,st,kind,r.uniform(0,6,3),np.array([r.normal(gapx-1.0,1.5),r.uniform(-1.35,.4),r.uniform(-2.9,-.55)]),r.uniform(-5,5)))
# macrophage, front cut away
def mshape(P): d=P/np.linalg.norm(P,axis=1)[:,None]; return 1+.085*nz(d,3.2,5)+.05*nz(d,8,6)+.42*np.exp(-((d-np.array([.72,-.1,.69]))**2).sum(1)/.05)+.30*np.exp(-((d-np.array([.97,-.1,.1]))**2).sum(1)/.03)
V=v5*mshape(v5)[:,None]*MR; k=V[:,1]>-.42; mask=k[f5].all(1); V2=V.copy(); kit.mesh_obj('mac',V2+MC,f5[mask],mc)
ang=np.linspace(0,2*np.pi,200); hy=np.full(200,-.3)
for _ in range(25): dirs=np.column_stack([np.cos(ang)*np.sqrt(1-hy**2),hy,np.sin(ang)*np.sqrt(1-hy**2)]); hy=.5*hy+.5*(-.42/(mshape(dirs)*MR))
bd=dirs*mshape(dirs)[:,None]*MR; 
rad=np.linspace(0,1,26); FV=(rad[:,None,None]*(bd*[1,0,1])[None]).reshape(-1,3); FV[:,1]=-.42-.05*nz(FV,2.5,3)*(1-np.repeat(rad,200)**4); T_=cKDTree(bd); near=np.unique(f5[mask]); e_=np.sort(np.vstack([f5[mask][:,[0,1]],f5[mask][:,[1,2]],f5[mask][:,[2,0]]]),1); eu,ec=np.unique(e_,axis=0,return_counts=True); bv=np.unique(eu[ec==1]); V2[bv]=bd[T_.query(V2[bv])[1]]; [o for o in bpy.data.objects if o.name.startswith('mac')][0].data.vertices.foreach_set('co',(V2+MC).astype(np.float32).ravel()); kit.mesh_obj('cyt',FV+MC,grid(26,200),cy)
kit.mesh_obj('nuc',v5*np.array([.50,.34,.40])*(1+.04*nz(v5,4,3))[:,None]+MC+np.array([-.45,-.42,-.40]),f5,nu)
DR=[]; pts=[]
for _ in range(6000):
    a,q=r.uniform(0,6.28),r.uniform(0,1)**.5; b=bd[int(a/6.283*199)]; p=np.array([b[0],0,b[2]])*q*.86; s=r.uniform(.07,.23)
    if ((p[0]+.45)/.6)**2+((p[2]+.40)/.5)**2<1.15: continue
    if np.hypot(p[0]-b[0],p[2]-b[2])<s+.05: continue
    if all(np.hypot(p[0]-u[0],p[2]-u[2])>(s+u[1])*.93 for u in pts): pts.append((p[0],s,p[2]))
fme=kit.mesh_obj('fme',v3,f3,fat,link=False).data
for x,s,z in pts: DR.append((kit.instance('d',fme),MC+np.array([x,-.44,z]),s,r.uniform(20,150)))
Xr,Fr=SL.cell_grid(40,22); rme=kit.mesh_obj('rme',Xr*1.0,Fr,rb,link=False).data; RC=[(kit.instance('c',rme),r.uniform(-7,7),r.uniform(2.2,7),r.uniform(2.1,4.6),r.uniform(0,6,3)) for _ in range(16)]
sm_=cyc.flesh('smc',(.62,.15,.13),sss=0,rough=.42,bump=.35,nscale=5,mottled=.25,coat=.2)
for i in range(46):
    c=np.array([r.uniform(-6,6),r.uniform(-1.6,3.5),-4.25-.47*(i%5)-r.uniform(0,.2)]); q=v5*np.array([2.3,.34,.27]); q[:,0]*=1; q*=np.column_stack([np.ones(len(q)),*(2*[1.15-.75*np.abs(v5[:,0])**1.5])]); q[:,2]+=.13*np.sin(q[:,0]*1.6+i); kit.mesh_obj('sm',q*(1+.02*nz(v5,7,i))[:,None]+c,f5,sm_)
cam=kit.camera(40); world(bg=(.040,.012,.014)); area3(); cyc.area('u',(0,-7,-3),(-.5,0,-2),4,260,(1,.86,.78))
def frame(f):
    for o,x,y,z,rt in RC: o.location=((x+f*.05+7)%14-7,y,z); o.rotation_euler=tuple(rt+f*.02)
    for a,b,y0,z0,st,kind,rt,dst,x0 in LD:
        u=(f-st)/70.
        if kind:
            K=np.array([[gapx-4.5,y0*.3-.4,z0],[gapx-1.4,-.9,.75],[gapx-.03,-1.25,.30],[gapx-.01,-1.25,-.15],[gapx-.1,-1.2,-.55],dst]); sl=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))]; q=float(np.clip(u,0,1))*sl[-1]; i=min(int(np.searchsorted(sl,q,'right'))-1,4); fr=(q-sl[i])/(sl[i+1]-sl[i]); p=K[i]*(1-fr)+K[i+1]*fr; hid=u<0
            if u>1: p=dst+(MC+np.array([1.15,-.3,.5])-dst)*float(sm((u-1.15)/.9)); hid=u>2.0
        else: p=np.array([(x0+f*.055+6)%12-6,y0,z0]); hid=False
        for o in (a,b): o.hide_render=hid; o.location=tuple(p); o.rotation_euler=tuple(rt+f*.03)
    for o,p,s,t0 in DR: k=float(sm((f-t0)/14)); o.hide_render=k<=.02; o.location=tuple(p); o.scale=(s*k,)*3
    kit.look(cam,(.9,-10.6,1.15),(-.05,0,-1.0),(0,0,1)); cam.data.dof.use_dof=True; cam.data.dof.focus_distance=9.6; cam.data.dof.aperture_fstop=.9
