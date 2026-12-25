# the real heart as glass with its cables, the electrical wave (orange) and the ECG line below it. 80 frames = one beat at 72 a minute (slow motion).
# MODE sinus 0-159 (loop 80); svt 0-120 circle in the AV node, 120-150 silence, 150-239 sinus; af 0-239; af_slow 0-239; flutter 0-227 (loop 76); block 0-319 (loop 160 atria only); pace 0-239; vt 0-215 (loop 36); tdp 0-239; vf 0-199; shock 0-90 VF, shock at 90, silence, sinus from 150 (0-319)
MD=os.environ.get('MODE','sinus'); NOFLOW=1; src=open('/home/claude/s3d/hshots/glass.py').read().split('if globals().get(')[0]; exec(src)
RG=np.random.default_rng(4); act=D['act'].astype(float); reg=D['region']; Wo=[o for o,*_ in MOV if o.name.startswith('wall')][0]; W0=D['wall_v'].astype(float); FM=1/10.4; at_=np.where((reg==1)&(act<9000))[0]; vn_=np.where((reg==2)&(act<9000))[0]; aA=act[at_]*FM; aV=(act[vn_]-160)*FM
Wo.data.attributes.new('glow','FLOAT','POINT'); Wo.data.attributes.new('scr','FLOAT','POINT'); nt=gm.node_tree; L=nt.links.new; O=[q for q in nt.nodes if q.type=='OUTPUT_MATERIAL'][0]; sk=O.inputs[0].links[0].from_socket; at=nt.nodes.new('ShaderNodeAttribute'); at.attribute_name='glow'; em=nt.nodes.new('ShaderNodeEmission'); em.inputs[0].default_value=(1,.40,.05,1); em.inputs[1].default_value=1.35; gf=nt.nodes.new('ShaderNodeMapRange'); gf.inputs['From Max'].default_value=1.; gf.inputs['To Max'].default_value=.88; L(at.outputs['Fac'],gf.inputs['Value']); ad=nt.nodes.new('ShaderNodeMixShader'); L(gf.outputs[0],ad.inputs[0]); L(sk,ad.inputs[1]); L(em.outputs[0],ad.inputs[2])
sat=nt.nodes.new('ShaderNodeAttribute'); sat.attribute_name='scr'; sd=nt.nodes.new('ShaderNodeBsdfDiffuse'); sd.inputs[0].default_value=(.80,.70,.62,1); mxs=nt.nodes.new('ShaderNodeMixShader'); L(sat.outputs['Fac'],mxs.inputs[0]); L(ad.outputs[0],mxs.inputs[1]); L(sd.outputs[0],mxs.inputs[2]); L(mxs.outputs[0],O.inputs[0])
Pn={k:D[k]-C0 for k in ('SA','AV','HIS0','HIS1')}; RB,LB=D['RBB']-C0,D['LBB']-C0; grey=(1,.78,.25)
def lit(nm,col=(1,.78,.25)): m=cyc.flesh(nm,col,sss=0,rough=.35,bump=0,mottled=0,coat=.3); B=m.node_tree.nodes['Principled BSDF']; B.inputs['Emission Color'].default_value=(1,.62,.14,1); return m,B
def wire(nm,pts,r): P,_=spline(pts,60) if len(pts)>3 else (np.array(pts,float),0); m,B=lit('w'+nm); me=kit.tube_mesh('w'+nm,P*S,r*S,10); me.materials.clear(); me.materials.append(m); return kit.instance('w'+nm,me),B
def ballo(nm,c,r): v,f=kit.icosphere_pts(3); m,B=lit('b'+nm); return kit.mesh_obj('b'+nm,(v*r+c)*S,f,m),B
EL=[(*ballo('sa',Pn['SA'],3.4),'a',0.),(*ballo('av',Pn['AV'],2.8),'n',0.),(*wire('his',[Pn['AV'],Pn['HIS0'],(Pn['HIS0']+Pn['HIS1'])/2,Pn['HIS1']],1.1),'v',-2.6),(*wire('rb',[Pn['HIS1']]+list(RB),.8),'v',-1.4),(*wire('lb',[Pn['HIS1']]+list(LB),.8),'v',-1.4)]
hv=(D['wall_v']+C0-D['base'])@D['ax']; ven_=np.where((reg==2)&(hv>25))[0]; r_=np.random.default_rng(3)
for side,src_ in ((-1,RB[-1]),(1,LB[-1])):
    cand=ven_[((W0[ven_]-base)@D['sep_n'])*side>0]
    for j in r_.choice(cand,16,replace=False): e=W0[j]*.86+src_*.14; mid=(src_+e)/2+D['ax']*6; EL.append((*wire(f'p{side}{j}',[src_,(src_+mid)/2+r_.normal(0,2,3),mid,(mid+e)/2+r_.normal(0,2,3),e],.42),'v',0.))
sc=lambda t0,t1,T:list(np.arange(t0,t1,T))
# --- the events of each rhythm, in frames: A atrial beats, VB ventricular beats (time, kind)
A=[]; VB=[]; EN=400
if MD=='sinus': A=sc(-154,EN,80); VB=[(t+15,'n') for t in A]
if MD=='svt': VB=[(t,'n') for t in sc(-114,122,30)]; A2=sc(150,EN,80); A=list(A2); VB+=[(t+15,'n') for t in A2]; RET=[t+4 for t,_ in VB if t<122]
if MD in('af','af_slow'):
    t=-90; lo,hi=(26,62) if MD=='af' else (62,116)
    while t<EN: VB.append((t,'n')); t+=RG.uniform(lo,hi)
if MD=='flutter': VB=[(t,'n') for t in sc(-108,EN,38)]
if MD=='block': A=sc(-155,EN+90,80); VB=[(t,'e') for t in (-116,52,220,388)]
if MD=='pace': A=sc(-155,EN,80); VB=[(-140,'e'),(24,'e')]+[(t+15,'p') for t in A if t>50]
if MD=='vt': VB=[(t,'b') for t in sc(-108,EN,36)]
if MD=='shock': A=[t for t in sc(152,EN,80)]; VB=[(t+15,'n') for t in A]
if MD=='tdp': A=sc(-150,40,72); VB=[(t+15,'l') for t in A]+[(t,'t') for t in np.cumsum([54]+[24]*12)]
tva=np.array([t for t,_ in VB]) if VB else np.array([-999.])
# --- turning waves: centre, sense, period, speed
def spiral(ix,c,T,sp,sgn=1,core=0.,nrm=None):
    q=W0[ix]-c; n=nrm if nrm is not None else -c/np.linalg.norm(c); n=n/np.linalg.norm(n); e1=np.cross(n,[.1,.2,1.]); e1/=np.linalg.norm(e1); e2=np.cross(n,e1); d=np.linalg.norm(q,axis=1); return (sgn*np.arctan2(q@e2,q@e1)/(2*np.pi)*T+np.maximum(d-core,0)/sp),d
if MD=='vt':
    fr=vn_[(W0[vn_]-LVB)@lax>10]; SCP=W0[fr[np.argmin(np.linalg.norm(W0[fr][:,[0,2]]-np.array([33.,-16.]),axis=1)+.35*(W0[fr][:,1]+40))]]; aS,dS=spiral(vn_,SCP,36.,6.5,1,9.,np.array([0,-1.,0])); s_=np.zeros(len(W0)); s_[vn_]=1-sm((dS+2.5*noise(W0[vn_],.35,3)-9)/3.5); Wo.data.attributes['scr'].data.foreach_set('value',s_.astype(np.float32)); print('scar',SCP)
def storm(ix,n,Ts,sp,seed):
    q=np.random.default_rng(seed); c=W0[ix[q.integers(0,len(ix),n)]]; dd=np.stack([np.linalg.norm(W0[ix]-k,axis=1) for k in c]); a=[spiral(ix,c[i],1.,1.,q.choice((-1,1)))[0] for i in range(n)]; T=q.uniform(*Ts,n); an=np.stack([(a[i]-dd[i]) for i in range(n)]); return dict(dd=dd,an=an,T=T,sp=sp,ph=q.uniform(0,6,(n,2)),n=n)
def stormglow(s,f,w):
    m=np.argmin(s['dd']*(1+.35*np.sin(f*np.array([.043,.057,.031,.049,.063,.037,.053,.041][:s['n']])+s['ph'][:,0]))[:,None],axis=0); k=np.arange(len(m)); T=s['T'][m]; a=s['an'][m,k]*T+s['dd'][m,k]/s['sp']; q=(f-a)%T; return 1.15*np.exp(-q/w)*sm(q/1.2)
if MD in('vf','shock'): ST=storm(vn_,8,(19,27),2.3,5)
if MD in('af','af_slow'): SA_=storm(at_,7,(15,21),2.0,8)
if MD=='flutter': n_=AX if 0 else D['ax']; q=W0[at_]-tv; e1=np.cross(n_,[0,1.,0]); e1/=np.linalg.norm(e1); e2=np.cross(n_,e1); aF=-np.arctan2(q@e2,q@e1)/(2*np.pi)*19.; lft=sm(((W0[at_]-ra)@(la-ra)/np.linalg.norm(la-ra)**2-.45)/.25); aF=aF*(1-lft)+lft*(np.linalg.norm(W0[at_]-(ra+la)/2,axis=1)/6.)
if MD=='svt': dr=np.linalg.norm(W0[at_]-Pn['AV'],axis=1)/7.
# circle inside the AV node, and the pacing wire
if MD=='svt':
    a=np.linspace(0,2*np.pi,60); RGm,RGb=lit('ring',(1,.55,.12)); RGb.inputs['Emission Strength'].default_value=.9; ax1=np.array([1.,0,.1]); ax2=np.array([0.,.25,1.]); ax2/=np.linalg.norm(ax2); CN=Pn['AV']; me=kit.tube_mesh('ring',(CN+7.5*(np.cos(a)[:,None]*ax1+np.sin(a)[:,None]*ax2))*S,.95*S,10); me.materials.clear(); me.materials.append(RGm); RGo=kit.instance('ring',me); BLo,BLb=ballo('run',np.zeros(3),2.5)
if MD=='pace':
    LP,_=spline([(-33,8,92),(-34,6,58),(-34,3,30),(-29,1,6),(-12,-9,-14),(8,-20,-27),(23,-28,-35)],90); lm_=cyc.flesh('lead',(.08,.16,.40),sss=0,rough=.3,bump=0,mottled=0,coat=.6); me=kit.tube_mesh('lead',LP*S,1.15*S,12); me.materials.clear(); me.materials.append(lm_); kit.instance('lead',me); mt_=cyc.flesh('elec',(.82,.82,.85),sss=0,rough=.15,bump=0,mottled=0,coat=.9)
    for i0,i1 in ((85,89),(79,82)): me=kit.tube_mesh('el',LP[i0:i1+1]*S,1.5*S,12); me.materials.clear(); me.materials.append(mt_); kit.instance('el',me)
    SPo,SPb=ballo('spark',LP[-1],3.0); aP=np.linalg.norm(W0[vn_]-LP[-1],axis=1)/5.2
if MD=='tdp': pass
# --- ECG as a function of time
gs=lambda t,c,w:np.exp(-((t-c)/w)**2)
def ecg(t):
    y=.012*np.sin(t*.21); 
    for a_ in A: y=y+.15*gs(t,a_+6,3.0)
    for i,(b,k) in enumerate(VB):
        nx=min([q for q in tva if q>b],default=b+80)-b; tw=min(27.,nx*.55)
        if k in 'nl': tw2=tw if k=='n' else 38.; y=y-.10*gs(t,b-.4,.7)+1.0*gs(t,b+1.6,1.05)-.22*gs(t,b+3.7,.9)+(.27 if nx>24 else .15)*gs(t,b+tw2,5.6 if k=='n' else 8.)
        if k in 'ebp': y=y+(.80 if k!='p' else -.75)*gs(t,b+4.5,4.6)-(.62 if k!='p' else -.45)*gs(t,b+(16 if k!='b' else 19),7.5)
        if k=='p': y=y+1.15*gs(t,b-1.6,.28)
    if MD in('af','af_slow'): y=y+.040*np.sin(t*.40+1.2*np.sin(t*.047))+.028*np.sin(t*.63+2*np.sin(t*.031))+.02*np.sin(t*.91)
    if MD=='flutter': p=(t%19.)/19.; y=y+.24*(np.where(p<.72,p/.72,(1-p)/.28)-.5)
    if MD in('vf','shock'):
        w=(1-sm((t-88)/3)) if MD=='shock' else 1.; env=.55+.30*np.sin(t*.037+1)+.12*np.sin(t*.083); y=y*(1-w)+w*env*(.75*np.sin(t*.285+1.6*np.sin(t*.041))+.42*np.sin(t*.43+2.1*np.sin(t*.029)))
        if MD=='shock': y=y+1.9*gs(t,91.5,1.0)-1.5*gs(t,95,1.6)
    if MD=='tdp': on=sm((t-50)/6); y=y*(1-on)+on*1.05*np.sin((t-52)*np.pi/80.*1.0)*np.sin((t-54)*2*np.pi/24.)*(.55+.45*np.abs(np.sin((t-52)*np.pi/80.)))+on*.18*np.sin((t-54)*2*np.pi/24.)
    return y
lights((.15,-1,.1),k=.72); c_p,c_t=np.array([2.2,-21.3,.3]),np.array([.55,0,-1.35]); kit.look(cam,tuple(c_p),tuple(c_t),(0,0,1)); fw=c_t-c_p; fw/=np.linalg.norm(fw); rt=np.cross(fw,[0,0,1]); rt/=np.linalg.norm(rt); up_=np.cross(rt,fw); dst=16.; ctr=c_p+fw*dst; wid=dst*36/50/2*.90; ey=-dst*36/50*(16/9)*.225
em_=bpy.data.materials.new('trace'); em_.use_nodes=True; ntt=em_.node_tree; ntt.nodes.clear(); a1=ntt.nodes.new('ShaderNodeEmission'); a1.inputs[0].default_value=(.36,1.,.55,1); a1.inputs[1].default_value=1.5; a2=ntt.nodes.new('ShaderNodeOutputMaterial'); ntt.links.new(a1.outputs[0],a2.inputs[0]); NT=900; TRm=kit.tube_mesh('trace',np.column_stack([np.linspace(0,1,NT),np.zeros(NT),np.zeros(NT)]),.03,6); TRm.materials.clear(); TRm.materials.append(em_); TR=kit.instance('trace',TRm); nr=len(TRm.vertices)//NT; HDm=bpy.data.materials.new('head'); HDm.use_nodes=True; HDm.node_tree.nodes['Principled BSDF'].inputs['Emission Color'].default_value=(.7,1,.8,1); HDm.node_tree.nodes['Principled BSDF'].inputs['Emission Strength'].default_value=4.; v,ff=kit.icosphere_pts(3); HD=kit.mesh_obj('head',np.array(v)*.085,ff,HDm)
def trace(f):
    t=np.linspace(f-190,f,NT); y=ecg(t); X=np.linspace(-wid,wid*.93,NT); P=ctr+X[:,None]*rt+(ey+y*.95)[:,None]*up_; T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,fw); N/=np.linalg.norm(N,axis=1)[:,None]+1e-9; a=np.arange(nr)/nr*2*np.pi; R_=.026*np.clip(np.linspace(0,1,NT)*9,.02,1); V=(P[:,None]+R_[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+np.sin(a)[None,:,None]*fw)).reshape(-1,3); TRm.vertices.foreach_set('co',V.astype(np.float32).ravel()); TRm.update(); HD.location=tuple(P[-1])
def pulse(f,ts,a0,a1,b0,b1,mx=9): return max([float(sm((f-t-a0)/(a1-a0))*(1-sm((f-t-b0)/(b1-b0)))) for t in ts if -1<f-t<90] or [0.])
g_=lambda d,w:np.where(d>0,1.35*np.exp(-np.clip(d/w,0,20))*sm(d/1.0),0.)
def frame(f):
    f=float(f); gl=np.zeros(len(W0)); tv_=[t for t,k in VB]; at_t=list(A); quiv=0.; aq=0.; amp=1.
    # atria
    if MD in('af','af_slow'): gl[at_]=stormglow(SA_,f,3.4); aq=.13+.06*math.sin(f*.9)+.05*math.sin(f*1.43)
    elif MD=='flutter': q=(f-aF)%19.; gl[at_]=1.25*np.exp(-q/3.6)*sm(q/1.); at_t=sc(-19,EN,19); 
    else:
        for t in A:
            if -1<f-t<60: gl[at_]=np.maximum(gl[at_],g_(f-t-aA,4.2))
        if MD=='svt':
            for t in RET:
                if -1<f-t<60: gl[at_]=np.maximum(gl[at_],g_(f-t-dr,4.2))
            at_t=at_t+RET
    # ventricles
    for t,k in VB:
        if not -1<f-t<70: continue
        if k in 'nle': gl[vn_]=np.maximum(gl[vn_],g_(f-t-aV*(1 if k!='e' else 2.2),4.6 if k!='l' else 9.))
        if k=='p': gl[vn_]=np.maximum(gl[vn_],g_(f-t-aP,5.))
        if k=='t':
            i=(t-54)/24.; an=i*np.pi/3.33; d=np.array([math.cos(an),-.35,math.sin(an)]); q=W0[vn_]@d; q=(q-q.min())/5.6; gl[vn_]=np.maximum(gl[vn_],g_(f-t-q,9.))
    if MD=='vt': q=(f-aS)%36.; gl[vn_]=1.35*np.exp(-(q/12.)**2)*sm(q/1.2)*(1-s_[vn_])
    if MD in('vf','shock') and f<90: gl[vn_]=stormglow(ST,f,7.0); quiv=.12+.05*math.sin(f*.8)+.05*math.sin(f*1.27+1)
    if MD=='shock' and f>=90: e=float(sm((f-90)/2)*(1-sm((f-96)/20))); gl[vn_]=np.maximum(gl[vn_],1.9*e); gl[at_]=np.maximum(gl[at_],1.9*e)
    Wo.data.attributes['glow'].data.foreach_set('value',gl.astype(np.float32)); Wo.data.update()
    # movement: each beat squeezes a little after it is lit; short pauses fill the heart less
    v=0.; cl=0.; sl=0.
    for i,(t,k) in enumerate(VB):
        d=f-t
        if -1<d<60: pr=[q for q in tva if q<t]; fil=float(np.clip(((t-max(pr)) if pr else 80)/70.,.35,1.)); s=1. if k in 'nlep' else .55; v=max(v,s*fil**.6*float(sm((d-3)/11)*(1-sm((d-19)/15)))); cl=max(cl,float(sm((d-1)/4)*(1-sm((d-23)/7)))); sl=max(sl,s*fil*float(sm((d-7)/5)*(1-sm((d-19)/5))))
    a=pulse(f,at_t,2,9,10,20) if MD not in('flutter',) else .25+.12*math.sin(2*np.pi*f/19.)
    if MD in('vf','shock') and f<92: v=quiv; cl=.35; sl=0.
    if MD=='shock' and 90<=f<150: v=max(v,.75*float(sm((f-91)/6)*(1-sm((f-104)/20))))
    if aq: a=aq
    av=1-cl
    for o,P,V,A_1,c_ in VAL: o.data.vertices.foreach_set('co',((P+(1-av)*c_+v*V+a*A_1)*S).astype(np.float32).ravel()); o.data.update()
    for fn in CALL: fn(0.,v,a,av,sl)
    for o,P,V,A_1 in MOV: o.data.vertices.foreach_set('co',((P+v*V+a*A_1)*S).astype(np.float32).ravel()); o.data.update()
    for o,B,k,t0 in EL:
        ts=A if k=='a' else ([t+9 for t in A] if k=='n' else [t for t,q in VB if q in 'nl']); 
        if k=='n' and MD in('af','af_slow','flutter'): ts=[t-5 for t in tv_]
        B.inputs['Emission Strength'].default_value=.10+5.5*max([math.exp(-((f-t-t0-.8)/2.6)**2) for t in ts] or [0.])
    if MD=='svt': on=f<126; th=2*np.pi*((f-6)/30.); p=Pn['AV']+7.5*(math.cos(th)*ax1+math.sin(th)*ax2); BLo.location=tuple(p*S); BLb.inputs['Emission Strength'].default_value=7.; BLo.hide_render=RGo.hide_render=not on
    if MD=='pace': SPb.inputs['Emission Strength'].default_value=.05+9*max([math.exp(-((f-t)/2.)**2) for t,k in VB if k=='p'] or [0.])
    trace(f)
