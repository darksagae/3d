# where the kidneys are: spine, big vessels, two kidneys, ureters, bladder; the real liver above the right one. seen from the front. loop 0..119
exec(open(HERE+'/lib.py').read()); r=R3(3); K=1/41.; C0=A_([0,-75,985.]); W_=lambda p:(A_(p,float)-C0)*K; B=organ('bones'); bm=F_('bone',(.86,.76,.58),rough=.55,bump=.3,nscale=5,mottled=.15); dk=F_('disc',(.70,.72,.66),rough=.6)
for i in range(-2,7):   # lumbar vertebrae repeated upwards and downwards
    V,F=B['l3'] if i>=0 else B['l4']; s=1-.025*max(i,0); c=A_([0,-75,998.]) if i>=0 else A_([0,-75,970.]); z=998+28.5*i if i>=0 else 970+28.5*(i+1); V=(V-c)*s+A_([0,-62+(2.5*max(i,0)),z]); obj(W_(V),F,bm); D_=B['disc']; V=(D_[0]-A_([0,-97,984.]))*s+A_([0,-84+2.5*max(i,0),z-14.2]); obj(W_(V),D_[1],dk)
km=F_('kid',(.52,.13,.10),bump=.22,nscale=2.2,mottled=.2,coat=.5); v,f=ico(5); KP={}
for sd,cz in ((-1,1030.),(1,1046.)):   # sd -1: the patient's right kidney (left in the picture), lower
    P=bean(v,-sd,53.); a=-math.radians(13)*sd; P=np.column_stack([P[:,0]*math.cos(a)+P[:,2]*math.sin(a),P[:,1],-P[:,0]*math.sin(a)+P[:,2]*math.cos(a)]); c=A_([sd*63,-72,cz]); obj(W_(P+c),f,km); KP[sd]=c
    ad=v*A_([13,7,11])*(1+.10*nz(v,4,3))[:,None]; obj(W_(ad+c+A_([-sd*14,-6,55])),f,F_('adr',(.88,.66,.30),bump=.4,nscale=6))
O=organ('gut'); V,F=O['liv']; obj(W_(V+A_([0,0,16])),F,see('liv',(.52,.16,.12),.42,rough=.35,coat=.5))
ar,ve=F_('art',(.76,.07,.05),bump=.2,coat=.4),F_('vei',(.13,.17,.48),bump=.2,coat=.4); T=lambda P,R,m,n=80:inst(tubedr(W_(curve(P,n)),A_(R)*K if np.isscalar(R) else np.interp(np.linspace(0,1,n),np.linspace(0,1,len(R)),R)*K,m,16))
ZA=1300.; AO=curve([[4,-92,ZA],[7,-96,1120],[7,-100,1050],[5,-104,968],[1,-104,945]],120); aorta=obj(W_(AO),A_([[0,1,2]]),ar); g=grid(120,17); a16=np.linspace(0,2*np.pi,17)
def ao(R): N=A_([1,0,0]); 
def rg(P,R): return (P[:,None]+np.broadcast_to(R,len(P))[:,None,None]*np.stack([np.cos(a16),np.sin(a16),0*a16],-1)[None]).reshape(-1,3)
aorta.hide_render=True; aorta=obj(W_(rg(AO,9.)),g,ar); IV=curve([[-17,-92,ZA],[-18,-94,1120],[-18,-97,1040],[-16,-99,960],[-13,-98,938]],120); ivc=obj(W_(rg(IV,11.)),g,ve)
for sd in (-1,1): T([[1,-104,949],[sd*17,-104,925],[sd*40,-98,890],[sd*58,-92,845],[sd*62,-100,760],[sd*62,-100,600]],[7.,6,5.5,5,5,5],ar); T([[-13,-97,942],[sd*18-2,-95,918],[sd*39,-90,882],[sd*55,-85,840],[sd*60,-90,760],[sd*60,-90,600]],[8.5,7,6.5,6,6,6],ve)
T([[5,-99,1052],[-14,-82,1050],[-32,-80,1040],[-47,-76,1034]],[5,4.5,4.2,4],ar); T([[8,-99,1056],[24,-88,1056],[36,-80,1052],[47,-76,1050]],[5,4.5,4.2,4],ar)   # right artery passes behind the vena cava
T([[-19,-98,1042],[-32,-90,1036],[-47,-82,1028]],[6.5,5.5,5],ve); T([[-15,-100,1056],[6,-114,1056],[26,-100,1050],[47,-83,1044]],[6.5,5.8,5.5,5],ve)   # left vein passes in front of the aorta
um=see('ur',(.96,.84,.60),.55,rough=.25,coat=.7); UR={}
for sd in (-1,1):
    c=KP[sd]; P=curve([c+A_([-sd*20,-6,-2]),c+A_([-sd*27,-8,-9]),c+A_([-sd*31,-10,-32]),[sd*30,-92,970],[sd*33,-108,925],[sd*38,-98,885],[sd*30,-92,856],[sd*13,-94,846]],200); UR[sd]=P; inst(tubedr(W_(P),np.interp(np.linspace(0,1,200),[0,.05,.13,1],[9,9,3.6,3.3])*K,um,14))
bl=v*A_([33,26,25])*(1+.10*v[:,2:3])*(1+.03*nz(v,3,4))[:,None]; obj(W_(bl+A_([0,-112,850.])),f,see('bla',(.88,.52,.44),.62,rough=.35,coat=.6)); ur_=ico(4); lo=ur_[0].copy(); lo[:,2]=np.minimum(lo[:,2],.10); obj(W_(lo*A_([29,22,21])+A_([0,-112,850.])),ur_[1],glow('uri',(.95,.62,.14),.25)); T([[0,-112,828],[0,-112,812],[0,-116,790]],[6,4,4],F_('ureth',(.86,.52,.44)))
dm=ball(glow('gold2',(1.,.50,.03),1.),3); DP=[(inst(dm),sd,j) for sd in (-1,1) for j in range(7)]; view=std((0,-14.0,.95),(0,0,-.12),fs=30); cyc.area('b',(0,9,6),(0,0,0),7,900,(1,.7,.6))
def frame(f):
    z=np.linspace(0,1,120); p=2*np.pi*(f/30.); setv(aorta,W_(rg(AO,9.*(1+.05*np.clip(np.sin(p-z*2.2),0,1)**2))))
    for o,sd,j in DP:
        a=(j+f/120.*3+(.5 if sd>0 else 0))/7%1; q=on(UR[sd],a); e=sm((a-.0)/.04)*sm((1-a)/.03); put(o,W_(q),s=(.105*e+1e-4,.105*e+1e-4,.17*e+1e-4))
    view((.9*math.sin(2*np.pi*f/120.),-14.0,.95),(0,0,-.12))
