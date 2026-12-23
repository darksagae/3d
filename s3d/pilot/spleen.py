# red pulp of the spleen: a stiff sickle cell cannot pass, and a macrophage swallows it. 14 s
cyc.setup((WW,WW*16//9),spp,3)
v0,f0=kit.icosphere_pts(6); f0=np.array(f0); u=np.array([.55,-.62,.56]); u/=np.linalg.norm(u)
from scipy.spatial import cKDTree
def noise(v,fr,seed):
    r=np.random.default_rng(seed); o=0
    for i in range(9): k=r.normal(0,fr,3); o=o+np.sin(v@k+r.uniform(0,6))/9**.5
    return o
n1,n2,n3=noise(v0,3,1),noise(v0,9,2),noise(v0,24,3); ang=np.arccos(np.clip(v0@u,-1,1))
mm=cyc.flesh('mac',(.66,.50,.60),sub=(1,.5,.55),sss=.25,scale=.35,rough=.45,bump=.35,nscale=9,mottled=.25,coat=.1,dark=(.44,.26,.42),nscale2=1.2)
mac=kit.mesh_obj('mac',v0*2.4,f0,mm)
X,Fc=S.cell_grid(110,60); red=cyc.flesh('red',(.31,.009,.017),sss=0,scale=.3,rough=.52,bump=.5,nscale=11,mottled=.35,coat=0,nscale2=2.2); nor=cyc.flesh('nor',(.42,.011,.012),sss=.0,rough=.5,bump=.25,nscale=14,mottled=.3,coat=0,nscale2=2.2)
Vs=S.sickled(X,1.,1.62,.29,.62,.21)*1.45; prey=kit.mesh_obj('prey',Vs,Fc,red)
tis=cyc.flesh('tis',(.50,.15,.14),sss=0,scale=.7,rough=.55,bump=.8,nscale=1.8,mottled=.45,coat=.05,nscale2=.6)
# cords: a net of thick strands behind and around
for i in range(34):
    a=np.array([rng.uniform(-9,9),rng.uniform(3.2,7.5),rng.uniform(-13,13)]); d=rng.normal(0,1,3)*[1,.25,1.2]; d/=np.linalg.norm(d); L_=rng.uniform(16,22); q=np.linspace(-1,1,44); pth=a+np.outer(q*L_/1.,d)+np.stack([np.sin(q*6+i),.4*np.cos(q*4+i),np.cos(q*5+i)],1)*.8
    me=kit.tube_mesh(f't{i}',pth,rng.uniform(.45,1.0),16); me.materials.clear(); me.materials.append(tis); o=kit.instance(f't{i}',me)
bm=kit.mesh_obj('bm',X*1.45,Fc,nor,link=False).data; bs=kit.mesh_obj('bs',Vs,Fc,nor,link=False).data; oth=[]
for i in range(15): oth.append((kit.instance('o',bs if i%3==0 else bm),np.array([rng.uniform(-6,6),rng.uniform(1.6,3.4),rng.uniform(-9,9)]),rng.uniform(0,6,3)))
[setattr(q[0],'hide_render',True) for q in oth]; oth=[q for q in oth if np.hypot(q[1][0]+.2,q[1][2]-.2)>4.4]; [setattr(q[0],'hide_render',False) for q in oth]
lights(1.1); cam=kit.camera(42); haze(FOG,14,34)
R0=2.35; C0=np.array([-1.0,.4,-.9]); PR=S.rotm('z',.5)@S.rotm('y',-.75)@S.rotm('x',1.2)
def frame(f):
    t=f/FPS; ap=rin(f,.5,5.); cup=rin(f,3.2,6.5); cl=rin(f,6.2,10.5)
    r=R0*(1+.07*n1*1+.045*np.sin(t*.8+3*n1)+.035*n2+.012*n3)
    rim=.62-.30*cl; h=cup*(1-.8*rin(f,10.2,12.6))*np.exp(-((ang-rim)/.20)**2)*1.45*(1+.25*n2); pit=cup*(1-.75*rin(f,8.5,11.5))*np.exp(-(ang/.42)**2)*.75
    V=v0*(r+h-pit)[:,None]; w=np.clip((np.linalg.norm(V,axis=1)-R0*1.02)/1.4,0,1); par=(V@u)[:,None]*u; V=par+(V-par)*(1-.55*(cl*w)[:,None]); kit.set_verts(mac,V+C0); mac.data.update()
    d=5.2*(1-ap)+2.55*ap-2.0*rin(f,7.,11.5); prey.data.update(); s_=1-.35*rin(f,8,11.5); P=Vs@PR.T@S.rotm('x',.5*(1-ap)).T*s_+C0+u*d; kit.set_verts(prey,P); prey.data.update()
    for o,p,q in oth: o.location=tuple(p+np.array([.10*t,0,-.07*t])); o.rotation_euler=tuple(q+.05*t)
    a=.10*math.sin(.3*t); look(cam,(14.5*math.sin(a),-14.5*math.cos(a),1.0),(.1,0,.1),fs=.8)
