# the real lungs, breathing (one breath = 60 frames). MODE:
# first: 10..70 a small focus grows in the right lung, 40..110 rods travel to the node at the root and it swells, 135..210 both shrink and turn to chalk
# cavity: 0..110 a cavity forms at the top of the right lung, then loop 121..240: with each cough rods leave through the windpipe
# milia: 0..60 rods arrive with the blood, 40..170 hundreds of equal seeds grow in both lungs
exec(open(HERE+'/lib.py').read()); MD=os.environ.get('MODE','first'); O=organ('lungs'); C0=A_([0,-105,1244.]); K=1/36.; r=R3(3); tr=F_('trm',(.92,.80,.70),bump=.3,nscale=3); D=[]
lm=vmat('lungv',rough=.42,bump=.35,ns=3.2,coat=.35,mott=.14); lm.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=.27
for k,(V,F) in O.items():
    if k in('tra','bro'): D.append((obj((V-C0)*K,F,tr),V,k)); continue
    c=np.tile(A_([.86,.50,.46]),(len(V),1))*(1+.06*nz(V,.10,3)-.10*np.clip(nz(V,.22,4),0,9))[:,None]; D.append((cmesh(k,(V-C0)*K,F,c,lm),V,k))
from mathutils.bvhtree import BVHTree
BT=[BVHTree.FromPolygons([tuple(p) for p in O[k][0]],[tuple(int(i) for i in f) for f in O[k][1]]) for k in ('ll','rl','ru','lu','rm')]
def ins(p):
    for b in BT:
        n=0; o=Vector(p)
        for _ in range(20):
            h=b.ray_cast(o,Vector((0,0,1)))
            if h[0] is None: break
            n+=1; o=h[0]+Vector((0,0,.05))
        if n%2: return True
    return False
def warp(P,br): W=A_(P,float).reshape(-1,3).copy(); zc=1300.; W[:,2]=zc+(W[:,2]-zc)*(1+.045*br*np.where(W[:,2]<zc,1.25,.35)); W[:,:2]=(W[:,:2]-C0[:2])*(1+.028*br)+C0[:2]; return (W-C0)*K
view=std((0,-18.4,2.2),(0,0,-.1),fs=30); cyc.area('b',(0,9,6),(0,0,0),7,1500,(1,.7,.6))
v,f_=ico(4); lump=lambda s,m,a=.16:data(v*(1+a*nz(v,3.5,s)+.06*nz(v,9,s+1))[:,None],f_,m); case=glow('case',(.95,.78,.36),.25); chalk=glow('chalk',(.98,.97,.93),.55); rm=tbrod(.10,.022,.02)
bv=O['bro'][0]; GH=A_([-92,-150,1222.]); ND=A_([-33,-112,1270.])
if MD=='first':
    F1,F2=inst(lump(3,case)),inst(lump(3,chalk)); N1=[inst(lump(5+i,case,.08)) for i in range(3)]; N2=[inst(lump(5+i,chalk,.08)) for i in range(3)]; NO=[A_([0,0,0]),A_([-11,-3,-13]),A_([7,-4,-16])]; nm=F_('node',(.62,.34,.42),bump=.3); LY=arcl(curve([GH,[-74,-146,1232],[-55,-132,1250],ND+[-4,-4,0]],80),120); RO=[(inst(rm),i/16.,r.normal(0,1,3)) for i in range(16)]; tube((LY-C0)*K,.022,F_('lym',(.80,.86,.62),coat=.4),7)
if MD=='cavity':
    CP=A_([-52,-118,1335.]); kb=v[:,1]>-.15; sh=(1+.13*nz(v,3.,4)+.04*nz(v,9,5))[:,None]; CAV=obj(v*sh,f_[kb[f_].all(1)][:,::-1],F_('cavi',(.20,.035,.03),bump=.8,nscale=7,coat=.4)); CAO=obj(v*sh*1.32,f_[kb[f_].all(1)],case); e_=np.linspace(0,2*np.pi,90); SAT=[(inst(lump(20+i,case)),CP+A_(p),s) for i,(p,s) in enumerate((([26,8,-22],4.5),([-22,-8,-26],5.5),([4,-14,-40],3.8),([20,-10,10],3.2),([-30,6,-46],3.)))]
    PT=arcl(curve([CP+A_([6,0,-4]),[-38,-104,1322],[-22,-98,1304],[-3,-98,1322],[0,-98,1370],[0,-98,1420],[0,-98,1560]],200),400); RO=[(inst(tbrod(.13,.028,.02)),r.uniform(),r.normal(0,1,3)) for i in range(34)]; IN=[(inst(tbrod(.10,.022,.02)),r.uniform(0,6.28),r.uniform(.2,.75),r.uniform(0,3)) for _ in range(26)]
if MD=='milia':
    P=[]; 
    while len(P)<520:
        p=A_([r.uniform(-122,120),r.uniform(-185,-60),r.uniform(1122,1365)])
        if ins(p) and all(np.linalg.norm(p-q)>8.5 for q in P[-200:]): P.append(p)
    sd=ball(case,2,b=.10); SE=[(inst(sd),p,r.uniform(36,120),r.uniform(1.55,1.95)) for p in P]; RO=[]
    for i in range(60): t=P[int(r.integers(len(P)))]; s_=1 if t[0]>0 else -1; RO.append((inst(rm),arcl(curve([[0,-98,1262],[s_*24,-98,1284],(A_([s_*24,-98,1284])+t)/2+A_([0,0,8]),t],60),80),r.uniform(0,46),r.normal(0,1,3)))
def frame(f):
    br=.5-.5*math.cos(2*np.pi*f/60.)
    if MD=='cavity': q=(f%60)/60.; br=float(np.interp(q,[0,.42,.50,.56,.62,.68,.78,1.],[0,1.,.95,.55,.70,.25,.15,0]))
    for o,V,k in D:
        if k in('tra','bro'): W=V.copy(); W[:,2]=1310+(V[:,2]-1310)*(1+(.030*br if k=='bro' else 0)); setv(o,(W-C0)*K)
        else: setv(o,warp(V,br))
    if MD=='first':
        g,n,ch=ss(f,10,70),ss(f,62,116),ss(f,135,205); s=K*(9.5*g*(1-.42*ch)); put(F1,warp(GH,br)[0],s=max(s,1e-3)); F1.hide_render=ch>.97 or g<=0; put(F2,warp(GH,br)[0],s=max(s*(.2+.82*ss(ch,.05,.9)),1e-3)); F2.hide_render=ch<.05
        for a,b,of in zip(N1,N2,NO): p=warp(ND+of*(.6+.4*n),br)[0]; s=K*(5.5+7.5*n)*(1-.40*ch); put(a,p,s=s); a.hide_render=ch>.97; put(b,p,s=max(s*(.2+.82*ss(ch,.05,.9)),1e-3)); b.hide_render=ch<.05
        for o,u,w in RO: k=(f-38-u*52)/34.; put(o,(on(LY,k)-C0)*K+w*A_([.03,.02,.03])+A_([0,-.05,0]),(w[0],w[1]+k*2,w[2]),hide=k<=0 or k>=1)
    if MD=='cavity':
        g=ss(f,0,108); p=warp(CP,br)[0]; s=K*(5+18*g); setv(CAV,v*sh*s*(.15+.85*ss(g,.2,1))+p-A_([0,.02,0])); setv(CAO,v*sh*1.30*s+p); 
        for o,q,z in SAT: put(o,warp(q,br)[0],s=K*z*(.4+.7*g))
        for o,a,q,ph in IN: put(o,p+A_([math.cos(a)*q*s*.9,-.10*s-.06,math.sin(a)*q*s*.9]),(0,ph,0),s=max(ss(g,.45,.9),1e-3),hide=g<.45)
        for o,u,w in RO:
            k=((f/60.)-u*.35-.42)%1 if f>=60 else -1; k=k/.62; put(o,(on(PT,min(max(k,0),1)**1.3)-C0)*K+w*A_([.05,.03,.05])+A_([0,-.42 if k>.45 else -.12,0]),(w[0]+k*3,w[1]+k*5,w[2]),hide=k<=0 or k>=1 or g<.9)
    if MD=='milia':
        for o,p,t0,z in SE: g=ss(f,t0,t0+58); put(o,warp(p,br)[0],s=max(K*z*g*1.35,1e-3),hide=g<=.01)
        for o,Q,t0,w in RO: k=(f-t0)/52.; put(o,(on(Q,k)-C0)*K+w*A_([.04,.03,.04]),(w[0]+k*3,w[1],w[2]),hide=k<=0 or k>=1)
