# a nerve cell in the brain and its capillary. 0-60 sugar arrives, the cell sends signals; 60-120 the sugar falls; 100-165 the signals slow, stop, the cell goes dim; 165-239 sugar comes back, it wakes up
exec(open(HERE+'/lib.py').read()); r=R3(8); nm=glow('neh',(.50,.56,.82),.10); PM=nm.node_tree.nodes['Principled BSDF']; ncy=glow('nchy',(.80,.80,.94),.10); PC=ncy.node_tree.nodes['Principled BSDF']; az=(.75,2.3,3.5,5.75); e=empty((-.35,0,2.05)); q=R3(3); BR=[]
c=Cell(1.0,3,mem=nm,cyt=ncy,nuc=((0,.05,.36,.36,0),),nucm=F_('nnu',(.40,.44,.70)),gran=((F_('nis',(.42,.44,.72)),30,.04,.07),(F_('mit',(.60,.22,.18)),12,.05,.07)),feet=[((math.cos(a),0,math.sin(a)),.45,.05) for a in az],rough=.04,par=e,l=5); inst(ball(F_('ncl',(.20,.14,.40)),3),(0,-.62,.05),s=.13,par=c.e)
def br(P0,d,L,R,dep,chain):
    pts=[P0]
    for _ in range(12): d=d+q.normal(0,.13,3)*A_([1,.5,1]); d/=np.linalg.norm(d); pts.append(pts[-1]+d*L/12)
    inst(tubedr(A_(pts),np.linspace(R,R*.55,13),nm,9),par=e); ch=chain+pts
    if dep: [br(pts[-1],d+q.normal(0,.5,3)*A_([1,.5,1]),L*.75,R*.55,dep-1,ch) for _ in range(2)]
    else: BR.append(A_(ch))
for a in az: d=A_([math.cos(a),0,math.sin(a)]); br(d*1.2,d,2.0,.24,2,[d*.7])
e.scale=(1.05,)*3; sb=ball(glow('spk',(1.,.92,.62),3.),2,(.085,)*3); SP=[(inst(sb,par=e),i%len(BR),r.uniform()) for i in range(26)]
T=Tube(x=(-6,6),z=-3.3,y=-.35,wall=.10,n=2,Rc=.44,seed=2,sp=3.2,q=.45); gm=glucd(.064); G=[(inst(gm),r.uniform(),r.normal(0,1,3),i) for i in range(90)]; UPG=[(inst(gm),r.uniform(),r.normal(0,1,3),i) for i in range(34)]
view=std((.5,-13.2,1.9),(.05,0,.45),fs=2.8); LV=lambda b:1-.93*ss(b,55,100)*(1-ss(b,160,180))
def frame(f):
    T.set(lambda x:.92+.03*np.sin(x*1.1),f,T=46); act=1-ss(f,98,150)*(1-ss(f,186,214))
    PM.inputs['Emission Strength'].default_value=.02+.16*act; PC.inputs['Emission Strength'].default_value=.02+.16*act
    for o,u,v,i in G: k=(f/80.+u)%1; b=f-80*k*.6; put(o,(-6+12*k,-.75+.15*v[0],-3.3+.32*np.clip(v[2],-1.8,1.8)),v+f*.04,hide=(i*.618)%1>LV(b))
    for o,u,v,i in UPG: k=(f/70.+u)%1; b=f-70*k; a=A_([-2.2+4.2*((i*.37)%1),-1.0,-2.9]); h=A_([-.35+.55*np.clip(v[0],-1.2,1.2),-.75,2.0+.5*np.clip(v[2],-1.3,1.3)]); m=(a+h)/2+A_([.5*v[1],-.5,0]); w=sm(k); put(o,a*(1-w)**2+2*m*w*(1-w)+h*w*w,v+f*.05,s=ss(k,0,.08)*(1-ss(k,.86,1))+1e-3,hide=(i*.618)%1>LV(b))
    ph=f/30. if f<98 else None; ph=(min(f,98)+ (sum(1-ss(t,98,150)*(1-ss(t,186,214)) for t in range(98,int(f))) if f>98 else 0))/30.
    for i,(o,j,u) in enumerate(SP): P=BR[j]; k=(ph+u)%1; n=(len(P)-1)*(1-k); a=int(min(n,len(P)-2)); p=P[a]+(P[a+1]-P[a])*(n-a); put(o,p+A_([0,-.20,0]),s=max(1e-3,act*ss(k,0,.06)*(1-ss(k,.92,1))),hide=act<.05)
