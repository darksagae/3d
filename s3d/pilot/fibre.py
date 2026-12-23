# 14-strand sickle fibre grows from the real molecule (positions after the published 14-strand helix: 4 inner, 10 outer, half-staggered, slow twist). 16 s
F2=globals().get('HBF',False)
low=S.tet_data(0,K,1.7,2.0,'lo'); o0=(S.tet_centre(0)-S.strand_centre())*K; import bmesh
v=np.empty(len(low.vertices)*3,np.float32); low.vertices.foreach_get('co',v); low.vertices.foreach_set('co',(v.reshape(-1,3)-o0).astype(np.float32).ravel()); low.update(); low.materials[0]=ma; low.materials[1]=mb
if F2: lf=low.copy(); lf.materials[0]=pm('fa',(.05,.42,.40)); lf.materials[1]=pm('fb',(.03,.25,.30))
lights(1.0)
s=.30; dz=3.17*s; sites=[]; L=24
for j in range(14):
    if j<4: r,a=.92*s*2.05,j*math.pi/2+.4
    else: r,a=3.05*s*1.62,(j-4)*2*math.pi/10
    rx,ry=r*1.06,r*.94
    for q in range(-L,L): z=(q+.5*(j%2))*dz; tw=math.radians(8.5)*z/dz; x,y=rx*math.cos(a),ry*math.sin(a); sites.append((x*math.cos(tw)-y*math.sin(tw),x*math.sin(tw)+y*math.cos(tw),z,j,tw))
obs=[]
for x,y,z,j,tw in sites:
    grow=.6+abs(z)/(L*dz)*8.5+(0 if j<2 else 1.2+.28*j)+rng.uniform(0,.7)
    if F2 and (abs(z)>2.6*dz or (j>7)): grow=1e9
    q=rng.uniform(-1,1,3); q[2]*=.3; q/=np.linalg.norm(q[:2])+.2; o=kit.instance('m',low,scale=s); obs.append((o,np.array([x,y,z]),grow,np.array([x,y,z])*[1,1,1]+q*rng.uniform(3.,7.),tw,rng.uniform(0,6,3)))
free=[]
for i in range(150):
    p=rng.uniform(-1,1,3)*[9,9,9.5]
    if np.hypot(p[0],p[1])<2.4: p[:2]*=2.6/max(.3,np.hypot(p[0],p[1]))
    free.append((kit.instance('w',lf if (F2 and i%5<3) else low,scale=s*(.96 if F2 and i%5<3 else 1)),p,rng.uniform(0,6,3)))
cam=kit.camera(42); haze(FOG,10,26)
def frame(f):
    t=f/FPS
    for o,p,g,st,tw,r0 in obs:
        k=ramp(t,g,g+1.5); d=.35*np.array([math.sin(t*1.2+r0[0]),math.cos(1.1*t+r0[1]),math.sin(.9*t+r0[2])]); o.location=tuple((st+d)*(1-k)+p*k); o.rotation_euler=tuple(np.array([r0[0]*(1-k),r0[1]*(1-k),tw+r0[2]*(1-k)])); o.hide_render=bool(g>1e8 or (k<=0 and np.linalg.norm(st)>13))
    for o,p,r0 in free: o.location=tuple(p+.4*np.array([math.sin(t*.9+r0[0]),math.cos(.8*t+r0[1]),math.sin(.7*t+r0[2])])); o.rotation_euler=tuple(r0+.4*t)
    k=rin(f,2,12); a=-1.4+.35*t*.35; d=(8.2+8.*k) if not F2 else 11.5; el=.30
    look(cam,(d*math.cos(a)*math.cos(el),d*math.sin(a)*math.cos(el),d*math.sin(el)),(0,0,0),(math.sin(a)*-.5,math.cos(a)*.5,.85),fs=1.0)
