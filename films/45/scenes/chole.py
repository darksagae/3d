# the operation: the gallbladder with its stones; two clips on its duct and two on its artery, both are cut, the gallbladder comes away. The big bile duct stays whole and bile runs on. 0..200
os.environ['MODE']='stuck'; exec(open(HERE+'/scenes/tree.py').read().split('def frame(f):')[0]); exec(open(HERE+'/lib2.py').read().split("exec(open(HERE+'/lib.py').read())")[1])
view=std((-.95,-6.6,.62),(-1.0,-.35,-.30),fs=30)
am=F_('artc',(.78,.10,.08),bump=.2,coat=.5); AR=CubicSpline([0,.4,.75,1],np.vstack([HIL+A_([.75,-.25,-.55]),HIL+A_([.05,-.55,-.62]),CY+A_([-.30,-.70,.30]),gp[44]+A_([.03,-.12,.10])]))(np.linspace(0,1,60)); art=inst(tubedr(AR[:44],.040+0*AR[:44,0],am,10)); ar2=empty(); inst(tubedr(AR[45:],.038+0*AR[45:,0],am,10),par=ar2)
hid=[o for o in bpy.data.objects if o.type=='MESH' and o.data.materials and o.data.materials[0] and o.data.materials[0].name.startswith('cysd')]
for o in hid: o.hide_render=True
cm=see('cysd2',(.40,.54,.24),.75,rough=.2,coat=.8); c1=inst(tubedr(cyd[15:],.055+0*cyd[15:,0],cm,12)); GBE=empty(); GB.parent=GBE; c2=inst(tubedr(cyd[:15],.055+0*cyd[:15,0],cm,12),par=GBE); MS.hide_render=True
for o in ST: o.parent=GBE
ti=F_('clip',(.80,.83,.88),rough=.15,coat=1.,mottled=.03); cl=data(np.vstack([ico(2)[0]*A_([.034,.13,.040])+A_([s,0,0]) for s in (-.046,.046)]),np.vstack([ico(2)[1],ico(2)[1]+len(ico(2)[0])]),ti)
def clip(P,i,par=None): o=inst(cl,(0,0,0),par=par); d=P[min(i+1,len(P)-1)]-P[max(i-1,0)]; aim(o,d); o.rotation_euler=(0,math.atan2(d[0],d[2])+np.pi/2,0); return o,A_(P[i])
KC=[clip(cyd,18),clip(cyd,22),clip(cyd,9,GBE),clip(AR,36),clip(AR,40),clip(AR,49)]; sm_=F_('sciss',(.72,.75,.80),rough=.18,coat=1.); SC=empty(); BLD=[]
for s in (-1,1): h=empty(); h.parent=SC; t=np.linspace(0,1,24); inst(tubedr(np.c_[.05*s*np.sin(np.pi*t)*(1-t)+.012*s,0*t,.62*t-.62],.026*np.r_[np.full(16,1.),np.linspace(1,.25,8)][::1],sm_,8),par=h); inst(tubedr(np.c_[0*t,0*t,-.62-3.6*t],.050,sm_,12),par=SC) if s==1 else 0; BLD.append(h)
gall(np.ones(60))
def frame(f):
    for o,q in zip(ST,SP): i=int(q[0]*59); put(o,gp[i]+N1[i]*q[1]+N2[i]*q[2])
    for j,(o,p) in enumerate(KC): a=ss(f,10+11*j,24+11*j); put(o,p+A_([-.5,-2.2,-1.2])*(1-a),s=1.,hide=f<10+11*j)
    # scissors: first the duct, then the artery
    Q=[(cyd[14]+cyd[15])/2,AR[44]]; k=0 if f<108 else 1; t0=82 if k==0 else 108; ap=ss(f,t0,t0+12); bk=ss(f,t0+18,t0+26); cut=ss(f,t0+11,t0+16); tg=Q[k]+A_([0,-.10,.02]); far=tg+A_([-1.3,-1.6,-3.2]); put(SC,far*(1-ap+bk)+tg*(ap-bk),(-.35,.35,0),hide=f<80 or f>134); [setattr(h,'rotation_euler',(0,s*.30*(1-cut),0)) for s,h in zip((-1,1),BLD)]
    g=ss(f,136,190); GBE.location=tuple(A_([-1.0,-1.6,-4.6])*g*g+A_([-.15,-.55,-.10])*sm(min(1,g*2.4))); GBE.rotation_euler=(0,0,0)
    ar2.location=GBE.location
    for o,p in (KC[2],KC[5]): o.location=tuple(A_(o.location)+(A_(GBE.location) if o is KC[5][0] else 0)) if f>=66 else o.location
    for o,P,u_ in BI: q=(u_+f/120.)%1; p=at(P,q); put(o,p+A_([0,-.05,0]),s=.040*min(1,12*q,12*(1-q))+1e-3)
