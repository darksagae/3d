# four lipoproteins by size: chylomicron, VLDL, LDL, HDL, slowly turning in plasma. frames 0..119 is a loop
r=np.random.default_rng(3); v5,f5=kit.icosphere_pts(5); f5=np.array(f5); v3,f3=kit.icosphere_pts(3); f3=np.array(f3); v2,f2=kit.icosphere_pts(2); f2=np.array(f2)
hd=cyc.flesh('hd',(.86,.60,.28),sss=0,rough=.4,bump=.12,nscale=8,mottled=.12,coat=.25); ap=cyc.flesh('ap',(.30,.46,.62),sss=0,rough=.38,bump=.2,nscale=9,mottled=.1,coat=.3); apH=cyc.flesh('apH',(.16,.52,.40),sss=0,rough=.38,bump=.2,nscale=9,mottled=.1,coat=.3); tg=cyc.flesh('tg',(.96,.80,.40),sss=0,rough=.3,bump=.05,nscale=4,mottled=.06,coat=.4); ce=cyc.flesh('ce',(.90,.42,.05),sss=0,rough=.35,bump=.1,nscale=5,mottled=.1,coat=.3)
hm=kit.mesh_obj('hm',v2,f2,hd,link=False).data; tm=kit.mesh_obj('tm',v2,f2,tg,link=False).data; cm=kit.mesh_obj('cm',v2,f2,ce,link=False).data
def fib(n): i=np.arange(n)+.5; ph=np.arccos(1-2*i/n); th=np.pi*(1+5**.5)*i; return np.column_stack([np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)])
P=[('chylo',(-1.05,.6,2.35),2.05,.085,.90,ap),('vldl',(1.45,0,-.75),1.15,.085,.72,ap),('ldl',(-1.55,-.4,-1.75),.62,.075,.15,ap),('hdl',(.05,-.6,-3.0),.36,.07,.12,apH)]; OB=[]
for nm,c,R,h,tgf,am_ in P:
    e=bpy.data.objects.new(nm,None); scn.collection.objects.link(e); e.location=c; OB.append((e,nm))
    def add(me,p,s): o=kit.instance('i',me); o.parent=e; o.location=tuple(p); o.scale=(s,)*3
    cut=np.array([-.10,-.86,.50]); cut/=np.linalg.norm(cut); n=int(4*np.pi*R*R/(h*h*2.7)); D_=fib(n)
    for d in D_:
        if d@cut>.62: continue        # window that shows the fat inside
        add(hm,d*R,h)
    m=int(170 if R>1.5 else 130 if R>1 else 90 if R>.5 else 50); s=R*.17 if R>.5 else R*.21
    for _ in range(m*4):
        d=r.normal(0,1,3); d/=np.linalg.norm(d); q=R-h-s-abs(r.normal(0,.12))*R; p=d*q
        if d@cut>.62: p=p-cut*max(0,(p@cut)-.62*R+s*.2)
        add(tm if r.uniform()<tgf else cm,p,s*r.uniform(.8,1.15))
    if nm!='hdl': t=np.linspace(0,2*np.pi*.9,120); b=np.column_stack([np.cos(t),np.sin(t),.30*np.sin(3*t)]); b=b/np.linalg.norm(b,axis=1)[:,None]*(R+h*.7); bs=[b]
    else: bs=[np.column_stack([np.cos(t:=np.linspace(0,2*np.pi,90))*.95,np.sin(t)*.95,np.full(90,z)+.06*np.sin(5*t)])*(R+h*.7) for z in (.18,-.22)]
    for b in bs:
        Rm=np.array([[1,0,0],[0,.35,-.94],[0,.94,.35]]); me=kit.tube_mesh('b',b@Rm.T,max(.035,R*.055),8); me.materials.clear(); me.materials.append(am_); o=kit.instance('b',me); o.parent=e
rb=cyc.flesh('rb',(.36,.010,.010),sss=0,rough=.42,bump=.2,nscale=9,mottled=.3,coat=.1,nscale2=2.); Xr,Fr=SL.cell_grid(40,22); rme=kit.mesh_obj('rme',Xr*1.9,Fr,rb,link=False).data; RC=[(kit.instance('c',rme),x,y,z,r.uniform(0,6,3)) for x,y,z in ((-4.5,9,4.5),(3.6,8,4.8),(4.6,9,-3.6),(-4.4,8,-4.6),(0,11,.2))]
cam=kit.camera(40); world(bg=(.040,.012,.014)); area3()
def frame(f):
    a=2*np.pi*f/120
    for i,(e,nm) in enumerate(OB): e.rotation_euler=(.10*math.sin(a+i),.08*math.cos(a+i*2),.30*math.sin(a+i*1.3)); e.location.z=P[i][1][2]+.06*math.sin(a+i*1.7)
    for o,x,y,z,rt in RC: o.location=(x,y,z+.15*math.sin(a+x)); o.rotation_euler=tuple(rt+.15*math.sin(a))
    kit.look(cam,(0,-17.5,0),(0,0,-.1),(0,0,1)); cam.data.dof.use_dof=True; cam.data.dof.focus_distance=17.2; cam.data.dof.aperture_fstop=.8
