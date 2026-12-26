# thyroid on the real trachea. no MODE: loop 120, one swallow (gland and airway go up together, arteries stay). MODE=goitre 0..200. MODE=nodule 0..160: one lump, then the needle
exec(open(HERE+'/lib.py').read()); MO=os.environ.get('MODE',''); C0=A_([0,-100,1392.]); K=1/16.5; e=empty((0,0,.35)); mv=empty(); mv.parent=e; S_=lambda V:(A_(V,float)-C0)*K
TV,TF=organ('lungs')['tra']; TV[:,2]=np.where(TV[:,2]<1335,1335-(1335-TV[:,2])*2.3,TV[:,2]); ctr=A_([0,-98,0]); cart=F_('crt',(.86,.80,.72),bump=.25,nscale=3,coat=.3)
def rings(V): return V+(V-ctr)*A_([1,1,0])*(.045*np.sin(V[:,2]*1.25)*(V[:,1]<-86))[:,None]
TV=rings(TV); TO=cmesh('tra',S_(TV),TF,mix((.80,.44,.40),(.90,.84,.76),np.clip(.5+1.2*np.sin(TV[:,2]*1.25)*(TV[:,1]<-86),0,1)),vmat('trm',rough=.4,bump=.15,coat=.3)); TO.parent=mv
(LV,LF),RG=larynx(); 
for f_ in LF: o=obj(S_(LV),f_,cart); o.parent=mv
tube(S_(RG),3.4*K,cart,12,par=mv); q=np.linspace(0,1,30); t_=tube(S_(np.column_stack([0*q,-101+0*q,1416+44*q])),11.5*K,F_('mem',(.74,.40,.38)),24,par=mv)
GV,GF,GN=thyroid()
lob=np.abs(nz(GV,.16,4)); G0=GV+GN*(.40*np.minimum(lob,1.3)-.2)[:,None]; base=mix((.62,.17,.15),(.78,.32,.26),np.clip(lob,0,1)); GO=cmesh('thy',S_(G0),GF,base,vmat('thm',rough=.36,bump=.3,ns=3,coat=.5)); GO.parent=mv
ar,ve_=F_('art',(.72,.10,.08),coat=.45),F_('vei',(.22,.26,.50),coat=.4); z=np.linspace(1280,1500,60); SA=[]
for s in (-1,1):
    tube(S_(np.column_stack([s*(33+2.*np.sin(z*.03)),-80+0*z,z])),3.6*K,ar,16,par=e); tube(S_(np.column_stack([s*(43+2.*np.sin(z*.03+1)),-78+0*z,z])),5.2*K,ve_,16,par=e)
    u=np.linspace(0,1,50)[:,None]; bz=lambda *p:sum(c*A_(q)*(1-u)**(3-i)*u**i for i,(c,q) in enumerate(zip((1,3,3,1),p))); o=inst(tubed(S_(bz((s*33,-83,1441),(s*30,-95,1452),(s*24,-100,1445),(s*20.5,-98,1424))),1.5*K,ar,10).copy(),par=e); SA.append((o,A_([v.co[:] for v in o.data.vertices])))
NR=len(SA[0][1])//50
view=std((.5,-24,3.),(0,0,.15),lens=78,fs=30)
q3=R3(5); ND=[(A_([s*q3.uniform(17,30),q3.uniform(-112,-92),q3.uniform(1374,1418)]),q3.uniform(3.8,6.5),q3.uniform(6,10),q3.uniform(0,1)) for s in (-1,1) for _ in range(7)]+[(A_([4.,-121,1386]),5.,6.,.6)]
NC=A_([-23.,-107.,1394.]); nm=F_('ndl',(.62,.64,.68),rough=.25,coat=.5); nm.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.9; ax_=A_([-.62,-.60,.50]); ax_/=np.linalg.norm(ax_); NE=empty(); NE.parent=e; tube(np.outer(np.linspace(0,1,20),ax_*36*K),.65*K,nm,10,par=NE); tube(np.outer(np.linspace(36*K,140*K,20),ax_),3.4*K,F_('hub',(.86,.90,.94),coat=.4),16,par=NE); hide(NE,True)
def frame(f):
    if MO=='':
        e.rotation_euler=(0,0,.42*math.sin(2*np.pi*f/120)); u=ss(f,48,60)*(1-ss(f,66,84)); mv.location=(0,-.03*u,13*K*u); [setv(o,V+A_([0,-.03*u,13*K*u])*np.repeat(sm(np.linspace(0,1,len(V)//NR)),NR)[:,None]) for o,V in SA]; return
    if MO=='goitre':
        g=ss(f,0,110); n=ss(f,70,195); R_=G0-A_([0,-98,0]); R_[:,2]=0; R_/=np.linalg.norm(R_,axis=1)[:,None]; IN=np.clip((GN*R_).sum(1)*.8+.45,0,1); V=G0+GN*(IN*(9.5*g+2.5*n)*(.45+.55*np.clip((np.abs(G0[:,0])-7)/9,0,1)))[:,None]+(G0-A_([0,0,1396]))*A_([0,0,1])*(np.where(G0[:,2]<1396,.50,.20)*np.clip((np.abs(G0[:,0])-6)/8,.2,1)*g)[:,None]; w=0
        for p,r,h,t in ND: p2=A_([p[0]*(1+.38*g),-96+(p[1]+96)*1.6,1396+(p[2]-1396)*1.35]); a=np.exp(-((V-p2)**2).sum(1)/(2*(r*1.15)**2)); V=V+GN*(a*h*IN*ss(f,70+50*t,140+50*t))[:,None]; w=np.maximum(w,a*ss(f,70+50*t,140+50*t))
        setv(GO,S_(V)); setc(GO,mix((.66,.19,.15),(.86,.48,.32),np.clip(w*1.1,0,1))*.55+base*.45); sq=np.exp(-((TV[:,2]-1364)/20)**2); T=TV.copy(); T[:,0]=T[:,0]*(1-.55*n*sq)+7.5*n*sq; setv(TO,S_(T)); e.rotation_euler=(0,0,.30*math.sin(f/200*np.pi*1.5)); return
    g=ss(f,0,70); a=np.exp(-((G0-NC)**2).sum(1)/(2*7.5**2)); V=G0+GN*(a*10.*g)[:,None]; setv(GO,S_(V)); setc(GO,base*(1-np.clip(a*1.3,0,1)*g)[:,None]+A_([.88,.62,.44])*(np.clip(a*1.3,0,1)*g)[:,None]); e.rotation_euler=(0,0,.22*ss(f,0,80)); hide(NE,f<84); u=ss(f,84,124); j=1.2*math.sin(f*.9)*(1 if 126<f<150 else 0); NE.location=tuple(S_(NC+A_([-2,-6,1])+ax_*(70*(1-u)+j)))
