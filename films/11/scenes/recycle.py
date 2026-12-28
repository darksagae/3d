# spleen (0-200): the macrophage eats old red cells, breaks them down and gives the iron back through its doors to transferrin. MODE=lock: the doors are closed, the iron is locked in its stores
exec(open(HERE+'/lib.py').read()); LK=os.environ.get('MODE')=='lock'; r=R3(9); MP=A_([-.35,.15,.75]); RM_=2.05
MC=macrophage(RM_,3,rough=.045,feet=(((-.9,0,.45),.16,.05),((-.9,0,-.5),.14,.05),((.5,0,.85),.18,.05)),gran=((F_('mg',(.52,.30,.50)),18,.03,.055),),nuc=((.05,.42,.30,.24,.5),)); put(MC.e,MP)
fe=FE(.075); TR=transf(.25); PK=POCK(.25); hm=haem(.16); dm=F_('fpn',(.92,.56,.14),bump=.3,nscale=7,coat=.4); DR=beads([[-.12,0,.0],[.12,0,.0],[-.10,0,.19],[.10,0,.19],[-.10,0,-.19],[.10,0,-.19]],[.105,.105,.09,.09,.09,.09],dm); DA=[-.62,-.22,.20,-1.05]; DD=[A_([math.cos(a),0,math.sin(a)]) for a in DA]; DO=[inst(DR) for _ in DA]
CG=cage(.24); fb=F_('frt',(.52,.50,.72),bump=.2,coat=.3); FT=beads(CG,[.105]*24,fb,l=1); FP=[(.55,-.60),(.05,-.95),(.75,-.05),(-.35,-1.05),(.35,-.25),(-.95,-.75),(1.05,-.45)]; FO=[inst(FT) for _ in FP]
_X=_Xr; old=F_('old',(.40,.035,.030),bump=.5,nscale=9,mottled=.4,coat=.05); EAT=[]
for i in range(6): EAT.append((obj(_X*.62,_Fr,old),6+i*31,[.38,-.32,.10,-.5,.45,-.1][i],[A_([-.95,-.80,-.05]),A_([-.60,-.80,-.70]),A_([-1.0,-.80,.42]),A_([-.35,-.80,-.25]),A_([-.75,-.80,.75]),A_([-1.05,-.8,-.35])][i],r.uniform(0,6,3),[(inst(hm),r.normal(0,1,3)) for _ in range(5)],[(inst(fe),r.normal(0,1,3),j) for j in range(7)]))
FL=[(inst(rbcd(.55)),r.uniform(-8,8),r.uniform(1.8,3.6),r.uniform(-5.5,6),r.uniform(0,6,3),r.uniform(.8,1.2)) for _ in range(34)]
TC=[(inst(TR),d,k,[inst(fe) for _ in range(2)]) for d in range(4) for k in range(3)]; IL=[(inst(beads([[0,0,0],[.09,0,.05],[-.05,.04,.09]],[.09,.07,.06],glow('hep',(.92,.16,.52),.18),l=2)),i) for i in range(4 if LK else 0)]
collagen(14,(-7,7),(2.6,4.4),(-5.5,6),3,col=(.62,.46,.44)); fog(4.8,.4); view=std((.7,-12,1.6),(.05,0,.35),fs=1.4)
def frame(f):
    act=[]; sw=1+.012*math.sin(f*.09)
    def dig(o,k):   # the red cell crumbles
        pass
    for o,t0,z1,home,rt,HS,FS in EAT:
        d=f-t0; dr=A_([-math.cos(z1*.75),0,math.sin(z1*.75)]); edge=MP+dr*(RM_*1.02+.60)+A_([0,-.40,0]); st=edge+A_([-4.6,-.2,1.2*z1+.3]); u=ST(cl((d+44)/50.)); g=ss(d,8,40); bk=ss(d,48,96); p=st*(1-u)+edge*u if d<8 else edge*(1-g)+(MP+home)*g
        setv(o,_X*.62*(1+.35*bk*nz(_X,5,2)[:,None])); put(o,p,rt*(1-u)+A_([1.1,.02*f,0])*u,s=max(1e-3,1-bk),hide=bk>.97 or d<-46); act.append((dr,ss(d,-6,12)*(1-ss(d,28,48))))
        for h,v in HS: q=ss(d,56,92); x=ss(d,96,118); put(h,MP+home+v*A_([.42,.0,.36])*q+A_([0,-.16,0]),(v[0],v[1]+f*.03,0),s=max(1e-3,q*(1-x)),hide=d<56 or x>.98)
        for q_,v,j in FS:
            s0=MP+home+v*A_([.42,0,.36])+A_([0,-.20,0]); t1=100+j*4; a=ss(d,t1-4,t1+4)
            if d<t1-4: put(q_,hide=True); continue
            if LK or j%4==3: n=(j+EAT.index((o,t0,z1,home,rt,HS,FS)))%len(FP); tg=MP+A_([FP[n][0],-.92,FP[n][1]]); u2=ST(cl((d-t1)/34.)); put(q_,s0*(1-u2)+tg*u2,s=a*(1-.35*u2*(not LK)),hide=False)
            else:
                n=j%4; u2=ST(cl((d-t1)/30.)); u3=ST(cl((d-t1-30)/16.)); D_=DD[n]; ins=MP+D_*RM_*.86+A_([0,-.80,0]); out=MP+D_*RM_*1.26+A_([0,-.80,0]); u4=cl((d-t1-46)/40.); put(q_,(s0*(1-u2)+ins*u2)*(1-u3)+out*u3+A_([1.6*u4,-.1*u4,-.5*u4]),s=a*(1-ss(u4,.1,.35)),hide=u4>.4)
    def mf(V):
        n=V/(np.linalg.norm(V,axis=1)[:,None]+1e-9); W=V*sw
        for dr,k in act:
            if k<.002: continue
            ang=np.arccos(np.clip(n@dr,-1,1)); L_=np.linalg.norm(V,axis=1)/RM_; W=W+(dr[None]*(.95*np.exp(-((ang-.36)/.12)**2)-.25*np.exp(-(ang/.2)**2))[:,None])*k*np.clip(L_*1.6-.6,0,1)[:,None]
        return W
    MC.deform(mf); lk=ss(f,30,70) if LK else 0
    for i,(o,D_,a) in enumerate(zip(DO,DD,DA)): put(o,MP+D_*(RM_*1.03-.75*lk)+A_([0,-.74,0]),(0,np.pi/2-a,0),s=max(1e-3,1-ss(f,56,84)*LK),hide=LK and f>84)
    for o,i in IL: u=ST(cl((f-4-i*3)/30.)); D_=DD[i]; e_=MP+D_*(RM_*1.24)+A_([0,-.86,0]); put(o,(e_+A_([4.5,-.3,-1.5+i]))*(1-u)+(e_-D_*(.75*lk+.10))*u,s=1.2*max(1e-3,1-ss(f,56,84)),hide=f>84)
    for o,(x,z) in zip(FO,FP): put(o,MP+A_([x,-.80,z]),(.3*x,.4*z,0),s=1+.35*(ss(f,90,200) if LK else 0))
    for o,d_,k,fs_ in TC:
        D_=DD[d_]; t=(f+d_*19+k*70)%210-70.; w=MP+D_*(RM_*1.0+.72)+A_([0,-.86,0])
        if t<0: u=ST(cl(1+t/64.)); p=w+A_([4.8,-.2,2.0-.8*d_])*(1-u); ro=(0,0,.9*(1-u))
        elif t<40: p=w; ro=(0,.08*math.sin(t*.2),0)
        else: u=cl((t-40)/70.); u=u*u; p=w+A_([5.2,-.2,-3.4])*u; ro=(0,.6*u,.5*u)
        put(o,p,ro,hide=p[0]>6.6 or p[2]<-7); RR=rot(ro)
        for j,q in enumerate(fs_):
            tj=t-(2+j*18); born=(f-tj)>(44 if LK else 1e9)
            if tj<0 or born: put(q,hide=True); continue
            u=ST(cl(tj/14.)); a=MP+D_*RM_*1.12+A_([0,-.84,0]); put(q,a*(1-u)+(p+RR@PK[j])*u,s=min(1,tj/4.+.05),hide=p[0]>6.6)
    for o,x,y,z,rt,sp in FL: X_=-7.5+(x+8+f*.055*sp)%16; put(o,(X_,y,z),rt+X_*.4)
