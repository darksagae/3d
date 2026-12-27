# the neck from behind (the patient's left is on the left). gullet see-through. 0-90 slow turn: nerves in the groove, four parathyroid glands; 100-190 the gland is taken away to the front, nerves and parathyroids stay
exec(open(HERE+'/lib.py').read());  C0=A_([0,-100,1392.]); K=1/16.5; e=empty((0,0,.35)); mv=empty(); mv.parent=e; S_=lambda V:(A_(V,float)-C0)*K
TV,TF=organ('lungs')['tra']; TV[:,2]=np.where(TV[:,2]<1335,1335-(1335-TV[:,2])*2.3,TV[:,2]); ctr=A_([0,-98,0]); cart=F_('crt',(.86,.80,.72),bump=.25,nscale=3,coat=.3)
def rings(V): return V+(V-ctr)*A_([1,1,0])*(.045*np.sin(V[:,2]*1.25)*(V[:,1]<-86))[:,None]
TV=rings(TV); TO=cmesh('tra',S_(TV),TF,mix((.80,.44,.40),(.90,.84,.76),np.clip(.5+1.2*np.sin(TV[:,2]*1.25)*(TV[:,1]<-86),0,1)),vmat('trm',rough=.4,bump=.15,coat=.3)); TO.parent=mv
(LV,LF),RG=larynx(); 
for f_ in LF: o=obj(S_(LV),f_,cart); o.parent=mv
tube(S_(RG),3.4*K,cart,12,par=mv); q=np.linspace(0,1,30); t_=tube(S_(np.column_stack([0*q,-101+0*q,1416+44*q])),11.5*K,F_('mem',(.74,.40,.38)),24,par=mv)
GV,GF,GN=thyroid()
lob=np.abs(nz(GV,.16,4)); G0=GV+GN*(.40*np.minimum(lob,1.3)-.2)[:,None]; base=mix((.62,.17,.15),(.78,.32,.26),np.clip(lob,0,1)); GO=cmesh('thy',S_(G0),GF,base,vmat('thm',rough=.36,bump=.3,ns=3,coat=.5)); GO.parent=mv
from scipy.interpolate import CubicSpline as CS
z=np.linspace(1270,1424,80); tube(S_(np.column_stack([2.+1.2*np.sin(z*.03),-80+0*z,z])),7.6*K,see('oes',(.82,.46,.40),.30,rough=.35,coat=.4),26,par=mv)
yn=F_('nrv',(.98,.90,.55),bump=.1,coat=.4); ar=F_('art',(.72,.10,.08),coat=.45); pt=F_('ptg',(.90,.60,.20),bump=.35,nscale=8,coat=.45); u=np.linspace(0,1,120); cv=lambda P,n=120:CS(np.linspace(0,1,len(P)),A_(P,float))(np.linspace(0,1,n))
for s in (-1,1):   # recurrent laryngeal nerve: up in the groove between windpipe and gullet, into the larynx below the cricoid joint
    tube(S_(cv([[s*(17 if s<0 else 13),-79,1268],[s*13.5,-81,1310],[s*12.3,-82.5,1350],[s*12.2,-83.5,1385],[s*12.8,-85,1405],[s*13,-89,1420]])),1.0*K,yn,10,par=e)
    tube(S_(cv([[s*36,-80,1300],[s*37,-77,1360],[s*33,-75,1392],[s*24,-78,1391],[s*19.5,-83,1388]])),1.3*K,ar,10,par=e)
    for q_,sz in (((s*19.0,-79.5,1409.),(2.6,1.7,3.6)),((s*18.6,-82.5,1379.),(2.8,1.7,3.4))): inst(ball(pt,4,tuple(k*K for k in sz),b=.07,seed=int(q_[2]+s)),S_(q_),(0,.3*s,0),par=e); tube(S_(cv([[s*20.5,-81,1391],[s*21,-79.5,(1391+q_[2])/2],[q_[0],q_[1],q_[2]]],30)),.45*K,ar,7,par=e)
view=std((.4,24,3.),(0,0,.15),lens=86,fs=30)
for o in list(scn.objects):
    if o.type=='LIGHT': o.location.y*=-1; d=-Vector(o.location); o.rotation_euler=d.to_track_quat('-Z','Y').to_euler()
def frame(f):
    e.rotation_euler=(0,0,.36*math.sin(f/239*2*np.pi)); u=ss(f,105,190); GO.location=(0,-3.2*u,-1.0*u); GO.scale=(1-.0*u,)*3; GO.hide_render=False
    GO.location=(0,-2.2*u,-7.5*u*u)
