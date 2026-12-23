# inside a dying heart muscle cell: actin threads with troponin; the membrane tears and troponin leaks to the blood. frames 0..160
r=np.random.default_rng(8); v2,f2=kit.icosphere_pts(2); f2=np.array(f2); v3,f3=kit.icosphere_pts(3); f3=np.array(f3)
ac=cyc.flesh('ac',(.78,.36,.30),sss=0,rough=.42,bump=.15,nscale=9,mottled=.15,coat=.2); tmy=cyc.flesh('tmy',(.90,.74,.42),sss=0,rough=.4,bump=.1,nscale=6,mottled=.1,coat=.2); my=cyc.flesh('my',(.44,.10,.14),sss=0,rough=.42,bump=.25,nscale=6,mottled=.2,coat=.2)
TI_=cyc.flesh('TI_',(.10,.55,.62),sss=0,rough=.32,bump=.12,nscale=8,mottled=.08,coat=.35); TT_=cyc.flesh('TT_',(.16,.28,.66),sss=0,rough=.32,bump=.12,nscale=8,mottled=.08,coat=.35); TC_=cyc.flesh('TC_',(.86,.86,.80),sss=0,rough=.32,bump=.12,nscale=8,mottled=.08,coat=.35)
hd=cyc.flesh('hd',(.80,.42,.30),sss=0,rough=.38,bump=.12,nscale=8,mottled=.12,coat=.25); rb=cyc.flesh('rb',(.46,.010,.010),sss=0,rough=.42,bump=.2,nscale=9,mottled=.3,coat=.1,nscale2=2.)
am=kit.mesh_obj('am',v2*.125,f2,ac,link=False).data; hm=kit.mesh_obj('hm',v2*.085,f2,hd,link=False).data
ti=kit.mesh_obj('ti',v3*np.array([.20,.11,.12])*(1+.10*nz(v3,4,1))[:,None],f3,TI_,link=False).data; tt=kit.mesh_obj('tt',v3*np.array([.30,.075,.08])*(1+.08*nz(v3,4,2))[:,None],f3,TT_,link=False).data; tc=kit.mesh_obj('tc',v3*np.array([.16,.12,.12])*(1+.10*nz(v3,4,3))[:,None],f3,TC_,link=False).data
CO=((ti,(0,0,.02)),(tt,(-.30,0,-.04)),(tc,(.14,-.06,.15)))
FA=[(-1.0,-.9),(-2.5,-.9),(-1.75,.35),(-3.25,.35),(-1.0,1.6),(-2.5,1.6),(-4.,-.9),(-4.75,.35)]; BND=[]
for z,y in FA:
    n=100
    for i in range(n):
        for s_ in (0,1): a=i*.36+s_*np.pi; kit.instance('a',am).location=(-5+i*.105+s_*.05,y+.10*math.cos(a),z+.10*math.sin(a))
    x=np.linspace(-5.2,5.6,160)
    for s_ in (0,1): c=np.column_stack([x,y+.215*np.cos((x+5)/.105*.36+s_*np.pi+1.4),z+.215*np.sin((x+5)/.105*.36+s_*np.pi+1.4)]); me=kit.tube_mesh('tm',c,.035,7); me.materials.clear(); me.materials.append(tmy); kit.instance('tm',me)
    for i in range(6): 
        x0=-4.6+i*1.75+r.uniform(-.1,.1); BND.append([(kit.instance('t',m),np.array(o)) for m,o in CO]+[(np.array([x0,y-.12,z+.25]),r.uniform(95,260))])
for z,y in ((-1.75,-1.1),(-3.25,-1.1),(-1.0,.7),(-2.5,.7),(-4.7,-1.1)):  # thick filaments with heads
    if y<0: y=.05*0-.55
    t=np.linspace(-6,6,40); me=kit.tube_mesh('my',np.column_stack([t,0*t+y+.35,0*t+z]),.17,12); me.materials.clear(); me.materials.append(my); kit.instance('my',me)
    for i in range(34): a=i*1.05; o=kit.instance('mh',am); o.data=am; o.location=(-5+i*.31,y+.35+.30*math.cos(a),z+.30*math.sin(a)); o.scale=(1.1,.8,.8); o.material_slots[0].link='OBJECT'; o.material_slots[0].material=my
MB=[]
for i,x in enumerate(np.arange(-5.2,5.3,.165)):
    for j,y in enumerate(np.arange(-1.3,4.2,.165)):
        for k in ((0,1) if j<3 else (0,)): MB.append((kit.instance('h',hm),x+(j%2)*.08,y,k,r.uniform(0,1,3)))
FREE=[([(kit.instance('t',m),np.array(o)) for m,o in CO],np.array([r.uniform(-3.,3.4),r.uniform(-1.3,-.2),r.uniform(-3.8,-.35)]),18+i*7.4+r.uniform(-1,1),r.uniform(0,6,3),np.array([r.uniform(-3.,3.6),r.uniform(-1.2,2.2),r.uniform(1.1,3.6)])) for i in range(16)]
Xr,Fr=SL.cell_grid(40,22); rme=kit.mesh_obj('rme',Xr*.95,Fr,rb,link=False).data; RC=[(kit.instance('c',rme),r.uniform(-7,7),r.uniform(2.4,6),r.uniform(1.9,4.4),r.uniform(0,6,3)) for _ in range(14)]
from mathutils import Euler
def put(parts,p,e,s=1.):
    R=np.array(Euler(tuple(e)).to_matrix())
    for o,q in parts: o.location=tuple(p+R@q*s); o.rotation_euler=tuple(e); o.scale=(s,)*3
cam=kit.camera(40); world(bg=(.040,.012,.014)); area3(); cyc.area('u',(0,-8,-4),(0,0,-2),4,300,(1,.86,.78))
def frame(f):
    k=float(sm((f-12)/40)); hx=.35
    for o,x,y,l,q in MB:
        d=math.hypot((x-hx)/1.05,(y+.7)/1.7); g=k*max(0,1.18-d+.16*(q[0]-.5)); o.hide_render=bool(g>.18); dx=(x-hx)*.18*k*math.exp(-d*d*.6); o.location=(x+dx,y,(0,-.34)[l]+.35*k*math.exp(-((d-1.1)/.35)**2)*(q[1]-.2)+.03*math.sin(f*.1+x*2))
    for o,x,y,z,rt in RC: o.location=((x+f*.05+7)%14-7,y,z); o.rotation_euler=tuple(rt+f*.02)
    for B in BND:
        p0,t0=B[-1]; u=float(sm((f-t0)/60)); put(B[:-1],p0+u*np.array([0,-.2,1.2]),(0,0,2*u))
    for P,p0,t0,rt,dst in FREE:
        u=np.clip((f-t0)/62.,0,1.)*2; m=np.array([hx+(p0[0]-hx)*.10+.3*math.sin(t0),-1.0+.25*math.cos(t0*2),.0]); p=p0+(m-p0)*float(sm(u)) if u<1 else m+(dst-m)*float(sm(u-1))
        if u>=2: p=p+np.array([(f-t0-62)*.02,0,0])
        put(P,p+.05*np.sin(f*.07+rt),rt+f*.015)
    kit.look(cam,(1.6,-12.4,2.4),(.15,0,-.75),(0,0,1)); cam.data.dof.use_dof=True; cam.data.dof.focus_distance=11.4; cam.data.dof.aperture_fstop=1.
