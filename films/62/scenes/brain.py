# real brain from the left side (front on the left). 0-30 healthy; 30-150 the membranes over the front turn milky, the folds of the front shrink and the grooves open. 0..160
exec(open(HERE+'/lib.py').read()); r=R3(4); K=1/30.; B=organ('brain'); Y0=-92.; Z0=1563.; S_=lambda V:np.column_stack([(V[:,1]-Y0)*K,-V[:,0]*K+1.2,(V[:,2]-Z0)*K+.35]); MID=['cbl','pons','med','mid']; GY=[]
fw=lambda y:sm(np.clip((-84-y)/42.,0,1)); cols=((.90,.66,.60),(.74,.50,.46))
for k,(V,F) in B.items():
    if k in MID or k in('wm','BP51'): continue
    if V[:,0].mean()<0: continue
    c=V.mean(0); n=nz(V,.12,3); c0=mix((.80,.52,.48),(.94,.72,.66),np.clip(.55+.5*n,0,1)); o=cmesh('g'+k,S_(V),F,c0,vmat('gym',rough=.38,bump=.22,ns=4,coat=.45)); GY.append((o,V,c,c0,fw(V[:,1])))
wV,wF=B['wm']; WM=cmesh('wmx',S_(wV),wF,np.tile(A_([.60,.30,.30]),(len(wV),1)),vmat('wmm',rough=.45,bump=.25,ns=5,coat=.35))
for k,col in (('cbl',(.80,.54,.48)),('pons',(.93,.80,.68)),('med',(.93,.80,.68)),('mid',(.93,.80,.68))): obj(S_(B[k][0]),B[k][1],F_('b'+k,col,bump=.5 if k=='cbl' else .2,nscale=9,coat=.3))
AL=np.vstack([g[1] for g in GY]); C=AL.mean(0); v,f_=ico(5); d=AL-C; L=np.linalg.norm(d,axis=1); kd=cKDTree(d/L[:,None]); nb=kd.query_ball_point(v,.16); R_=A_([np.percentile(L[q],97) if len(q)>4 else 0 for q in nb]); j=cKDTree(v).query(v,16)[1]; R_=R_[j].mean(1); SH=C+v*(R_+1.2)[:,None]; k=(fw(SH[:,1])>.30)&(SH[:,0]>2)&(R_>30); mf=f_[k[f_].all(1)]
mm=see('mem',(.95,.93,.86),.0,rough=.28,coat=.6); ME_=obj(S_(SH),mf,mm); al=mm.node_tree.nodes['Principled BSDF'].inputs['Alpha']; me=trepd(.42,.026,7,.010); vis=[i for i in range(len(SH)) if k[i] and SH[i,0]>18]; GE=[(inst(me[0]),S_(SH[[q]]+[1.5,0,0])[0],r.uniform(0,6),r.uniform()) for q in r.choice(vis,min(22,len(vis)),replace=False)]
view=std((-.6,-14.2,1.4),(0,0,.35),lens=52,fs=8.)
def frame(f):
    g=ss(f,40,150); m_=ss(f,30,100)
    for o,V,c,c0,w in GY: q=c+(V-c)*(1-.23*g*w)[:,None]; q[:,0]-=2.2*g*w; setv(o,S_(q)); setc(o,c0*(1-.62*m_*w)[:,None]+(.62*m_*w)[:,None]*A_([.95,.92,.84]))
    q=wV.copy(); w=fw(wV[:,1]); c=wV.mean(0); q=q+(c-q)*(.035*g*w)[:,None]; setv(WM,S_(q)); al.default_value=.17*ss(f,30,100)*(1-.35*ss(f,120,155)); hide(ME_,True)
    for o,p,a,u in GE: turn(o,me,f,u); put(o,p+.03*np.sin(f*.08+a),(0,a+.2*math.sin(f*.05+a),0),s=float(ss(f,6+30*u,18+30*u)*(1-ss(f,110+30*u,125+30*u)))+1e-3)
