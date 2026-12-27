# what a tracer camera shows on the gland. 0-50 healthy, even glow; 60-110 Graves, the whole gland bright; 120-170 one hot nodule, the rest asleep; 180-239 a cold nodule in an even gland
exec(open(HERE+'/lib.py').read());  C0=A_([0,-100,1392.]); K=1/16.5; e=empty((0,0,.35)); mv=empty(); mv.parent=e; S_=lambda V:(A_(V,float)-C0)*K
TV,TF=organ('lungs')['tra']; TV[:,2]=np.where(TV[:,2]<1335,1335-(1335-TV[:,2])*2.3,TV[:,2]); ctr=A_([0,-98,0]); cart=F_('crt',(.86,.80,.72),bump=.25,nscale=3,coat=.3)
def rings(V): return V+(V-ctr)*A_([1,1,0])*(.045*np.sin(V[:,2]*1.25)*(V[:,1]<-86))[:,None]
TV=rings(TV); TO=cmesh('tra',S_(TV),TF,mix((.80,.44,.40),(.90,.84,.76),np.clip(.5+1.2*np.sin(TV[:,2]*1.25)*(TV[:,1]<-86),0,1)),vmat('trm',rough=.4,bump=.15,coat=.3)); TO.parent=mv
(LV,LF),RG=larynx(); 
for f_ in LF: o=obj(S_(LV),f_,cart); o.parent=mv
tube(S_(RG),3.4*K,cart,12,par=mv); q=np.linspace(0,1,30); t_=tube(S_(np.column_stack([0*q,-101+0*q,1416+44*q])),11.5*K,F_('mem',(.74,.40,.38)),24,par=mv)
GV,GF,GN=thyroid()
lob=np.abs(nz(GV,.16,4)); G0=GV+GN*(.40*np.minimum(lob,1.3)-.2)[:,None]; base=mix((.62,.17,.15),(.78,.32,.26),np.clip(lob,0,1)); GO=cmesh('thy',S_(G0),GF,base,vmat('thm',rough=.36,bump=.3,ns=3,coat=.5)); GO.parent=mv
NC=A_([-22.,-108.,1392.]); view=std((.4,-24,3.),(0,0,.15),lens=86,fs=30); a=np.exp(-((G0-NC)**2).sum(1)/(2*7.5**2)); W_=np.clip(a*1.5,0,1); V1=G0+GN*(a*8.5)[:,None]; tx_=1+.10*nz(G0,.55,7)
P_=GO.data.materials[0].node_tree; b_=P_.nodes['Principled BSDF']; at=[n for n in P_.nodes if n.type=='ATTRIBUTE'][0]; P_.links.new(at.outputs['Color'],b_.inputs['Emission Color']); b_.inputs['Emission Strength'].default_value=1.05
KEY=A_([[.10,.04,.16],[.42,.10,.38],[.90,.30,.22],[1.,.68,.18],[1.,.96,.62]]); 
def heat(v): v=np.clip(v,0,1)*4; k=np.minimum(v.astype(int),3); u=(v-k)[:,None]; return KEY[k]*(1-u)+KEY[k+1]*u
def frame(f):
    gr=ss(f,55,85)*(1-ss(f,112,132)); ho=ss(f,114,142)*(1-ss(f,172,196)); co=ss(f,176,205); nd=max(ho,co); U=.42*tx_*(1-ho)+.42*gr+ho*(.05+.95*W_)-co*.42*W_; setv(GO,S_(G0*(1-nd)+V1*nd+GN*(2.0*gr))); setc(GO,heat(U)*.50); e.rotation_euler=(0,0,.26*math.sin(f/240*2*np.pi))
