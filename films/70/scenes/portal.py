# the portal vein from the front. Blood flows into the liver (0-30), scar closes the branches (30-90), veins widen, the spleen grows (60-150), varices in the gullet bulge (90-160), one bursts (176-239)
# units: 40 mm, BodyParts3D body coordinates
exec(open(HERE+'/lib.py').read()); r=R3(3); C_=A_([4,-100,1118]); K=1/36.; W=lambda v:(A_(v,float)-C_)*K; G=organ('gut')
lm=vmat('lvp',rough=.32,bump=.25,ns=8,coat=.4,mott=.10); lv=W(G['liv'][0]); LV=cmesh('liv',lv,G['liv'][1],np.tile(A_([.50,.15,.09]),(len(lv),1))*(1+.08*nz(lv,2,3))[:,None],lm); LA=lm.node_tree.nodes['Principled BSDF'].inputs['Alpha']; LA.default_value=.46
sm_=see('stp',(.86,.52,.44),.50,rough=.35,coat=.4); obj(W(G['sto'][0]),G['sto'][1],sm_); obj(W(G['duo'][0]),G['duo'][1],see('dup',(.84,.56,.46),.62,rough=.35,coat=.3)); sv=W(G['spl'][0]); SC0=sv.mean(0)+A_([.2,0,.75]); SP_=obj(sv-SC0,G['spl'][1],F_('spv',(.44,.12,.17),rough=.35,bump=.3,nscale=6,coat=.4)); SP_.location=tuple(SC0)
pvm=F_('pvn',(.34,.24,.56),rough=.30,bump=.10,nscale=6,coat=.5); scm=F_('cuf',(.93,.89,.84),rough=.5,bump=.35,nscale=8,coat=.15)
J=(6,-88,1088); H_=(-26,-104,1128); PV=sp([W(J),W((-6,-94,1106)),W(H_)],60); SV_=sp([W(J),W((34,-78,1094)),W((58,-72,1106)),W((74,-78,1116))],70); SMV=[sp([W(J),W((8,-96,1062)),W((4,-108,1030)),W(e)],80) for e in ((-34,-124,985),(8,-126,975),(48,-122,988))]
LB=[sp([W(H_)]+[W(p) for p in q],60) for q in (((-52,-112,1140),(-84,-120,1146),(-104,-112,1150)),((-50,-100,1122),(-76,-104,1106),(-96,-104,1084)),((-14,-124,1142),(20,-138,1152),(52,-142,1156)),((-44,-92,1146),(-62,-84,1170),(-74,-82,1186)),((-20,-128,1134),(-10,-148,1122),(6,-156,1112)))]; TWG=[]
for q in LB:
    for j,s in ((24,1),(36,-1),(46,1)): T=q[j+2]-q[j-2]; T/=np.linalg.norm(T); n=np.cross(T,[0,1.,0])*s; TWG.append(sp([q[j],q[j]+T*.25+n*.28,q[j]+T*.45+n*.62],24))
# gullet, open in front, and the vein that feeds it
OE=sp([W((10,-66,1330)),W((10,-68,1270)),W((13,-74,1220)),W((20,-84,1186)),W((34,-96,1168))],110); ag=np.linspace(-np.pi/2+.80,1.5*np.pi-.80,46)
def gul(R): T,S,N=frames(OE,(0,-1,0)); X_=np.broadcast_to(A_([1.,0,0]),T.shape); X_=X_-T*(X_*T).sum(1)[:,None]; X_/=np.linalg.norm(X_,axis=1)[:,None]; N=np.cross(X_,T); N*=np.sign(N[:,1])[:,None]; return (OE[:,None]+R[:,None,None]*(np.cos(ag)[None,:,None]*X_[:,None]+np.sin(ag)[None,:,None]*N[:,None])).reshape(-1,3),X_,N
R0=.40+0*OE[:,0]; gv,GX,GN=gul(R0); obj(gv,grid(110,46),F_('gui',(.90,.58,.52),rough=.28,bump=.3,nscale=7,coat=.6)); obj(gul(R0+.09)[0],grid(110,46)[:,::-1],F_('guo',(.74,.36,.32),bump=.3,coat=.3))
LGV=sp([W((2,-90,1098)),W((14,-76,1126)),W((8,-62,1160)),W((12,-60,1186)),OE[72]+A_([0,.42,0])],80)
def varix(k,sw):   # winding vein under the lining, lower gullet
    i=np.linspace(100,34,120); c=np.stack([np.interp(i,np.arange(110),OE[:,j]) for j in range(3)],-1); ii=i.astype(int); a=(-np.pi/2+np.array([1.05,1.75,2.55,3.6,4.4,5.15])[k])+.30*sw*np.sin(i*.42+k*1.7); R=.40-.055-.10*sw*(1+.4*np.sin(i*.9+k)); P=c+R[:,None]*(np.cos(a)[:,None]*GX[ii]+np.sin(a)[:,None]*GN[ii]) if np.ndim(R) else c; e=np.clip(np.minimum(i-34,100-i)/14.,0,1); return P,(.022+.105*sw*(1+.35*np.sin(i*.9+k)))*np.sqrt(e)+.006
rb=rbcd(.075); FLW=[]; 
for k in range(150): s=k%5; road=(np.vstack([SMV[s%3][::-1],PV,LB[k%5]]) if s<3 else np.vstack([SV_[::-1],PV,LB[k%5]])); FLW.append((inst(rb),road,r.uniform(),r.normal(0,1,3),r.uniform(0,6,3),k))
AL2=[(np.vstack([SMV[k%3][::-1],PV[:22],LGV]),k) for k in range(3)]; SPL=[(inst(rb),r.uniform(),r.normal(0,1,3),r.uniform(0,6,3)) for _ in range(330)]; ST=[]
world(col=(.30,.17,.16),k=.9,bg=(.032,.014,.018)); cyc.area('k',(-7,-11,9),(0,0,0),4,1700,(1,.95,.88)); cyc.area('r',(8,6,7),(0,0,0),4,1300,(1,.72,.60)); cyc.area('f',(6,-12,-4),(0,0,0),8,480,(.86,.91,1)); c_=kit.camera(46); c_.data.dof.use_dof=False
VP=[None]
def frame(f):
    for o in ST: bpy.data.objects.remove(o)
    ST.clear(); cl=ss(f,30,92); wd=ss(f,58,150); vr=ss(f,88,162); bu=ss(f,176,188); add=lambda P,R,m,n=12: ST.append(inst(tubedr(P,R,m,n)))
    add(PV,np.full(60,.17+.11*wd),pvm,18); add(SV_,np.linspace(.13+.09*wd,.10+.07*wd,70),pvm,14); [add(q,np.linspace(.12+.05*wd,.06+.03*wd,80),pvm) for q in SMV]; [add(q,np.linspace(.11,.035,60)*(1-.45*cl)+.0,pvm) for q in LB]; [add(q,np.linspace(.035,.012,24)*(1-.5*cl),pvm,8) for q in TWG]
    if cl>.03:
        for q in LB: n=max(6,int(60*min(1,cl*1.15))); add(q[-n:],(np.linspace(.11,.035,60)[-n:]*.62+.075*cl)*(1+.18*np.sin(np.arange(n)*.8)),scm,12)
        [add(q,(np.linspace(.035,.012,24)*.6+.045*cl)*(1+.2*np.sin(np.arange(24)*1.1)),scm,8) for q in TWG]
    add(LGV,np.full(80,.035+.085*wd)*(1+.15*wd*np.sin(np.arange(80)*.5)),pvm); 
    for k in range(6): P,R=varix(k,vr); add(P,R,F_('vrx',(.36,.16,.46),rough=.22,bump=.08,coat=.8),14); VP[0]=P if k==2 else VP[0]
    s=1+.85*ss(f,66,150); SP_.scale=(s*.96,s,s*1.10); LA.default_value=.46; c=np.tile(A_([.50,.15,.09]),(len(lv),1))*(1+.08*nz(lv,2,3))[:,None]; setc(LV,c); LV.data.update()
    t_=f/70. if f<40 else 40/70.+(f-40)/70.*(1-.55*cl)
    for o,road,q,v,rt,k in FLW:
        if k%5==4 and f>70: road=AL2[k%3][0]; 
        n=len(road)-1; u=(t_+q)%1; x=u*n; lim=1. if k%5==4 and f>70 else 1-.42*cl*.9; u2=u*lim if cl>0 else u; p=road[int(u2*n)]; put(o,p+v*A_([.05,.02,.05])+A_([0,-.20-.10*wd,0]),rt+f*.05,hide=u<.02 or u>.985 or (k%5==4 and f>70 and u2>.60))
    B=VP[0][58]; EX=OE[-1]
    for o,q,v,rt in SPL:
        w=(f-178-44*q)/38.; g=float(np.clip(w,0,1)); i=60+g*49; c=OE[int(min(109,i))]; p=lerp(B+A_([0,-.10,0]),c+A_([.20*v[0]*.8,-.12-.10*abs(v[1]),.12*v[2]]),sm(min(1,g*3))); 
        if g>=1: p=EX+A_([.75+.55*np.clip(v[0],-1.3,1.3),-.45-.15*abs(v[1]),-.95-.30*abs(v[2])]); p=lerp(c+A_([.1*v[0],-.15,.1*v[2]]),p,ss(w,1.,1.7))
        put(o,p,rt+f*.06,1.05,hide=w<=0)
    z=ss(f,96,166); a=-.10+.05*math.sin(f/240*6.28); D=16.5*(1-z)+9.2*z; T=lerp((-.15,0,-.95),(.62,0,1.75),z); kit.look(c_,(T[0]+D*math.sin(a),-D*math.cos(a),T[2]+1.6*(1-.4*z)),tuple(T))
