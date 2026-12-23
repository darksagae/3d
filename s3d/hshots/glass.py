import importlib
def see(m,a0,a1,pw=1.5):
    nt=m.node_tree; L=nt.links.new; P=nt.nodes['Principled BSDF']; O=[q for q in nt.nodes if q.type=='OUTPUT_MATERIAL'][0]; src=O.inputs[0].links[0].from_socket; lw=nt.nodes.new('ShaderNodeLayerWeight'); lw.inputs[0].default_value=.5; p=nt.nodes.new('ShaderNodeMath'); p.operation='POWER'; p.inputs[1].default_value=pw; L(lw.outputs['Facing'],p.inputs[0]); r=nt.nodes.new('ShaderNodeMapRange'); r.inputs['To Min'].default_value=a0; r.inputs['To Max'].default_value=a1; L(p.outputs[0],r.inputs['Value']); T=nt.nodes.new('ShaderNodeBsdfTransparent'); M=nt.nodes.new('ShaderNodeMixShader'); L(r.outputs[0],M.inputs[0]); L(T.outputs[0],M.inputs[1]); L(src,M.inputs[2]); L(M.outputs[0],O.inputs[0])
gm=mat('gm',(.62,.16,.13)); see(gm,.07,.62); wall(mm=gm)
for m in (art,pa,ven,pve): see(m,.12,.75)
mitral(); tricuspid(); semilunar(aoV,(-.2,-.2,1),11.5,'aov'); semilunar(pv,(.1,.35,.9),12,'puv'); aorta(); pulm_art(); pulm_vein(); cava(); parts(COR,cor)
if not globals().get('NOFLOW'):
    dk,bt=dark(),brt(); flow('ri',RIN,[8,9,11,12,9,9,7],dk,fillp,56,1.35); flow('ro',ROUT,[7,8,9,9,9,8,7],dk,ejp,56,1.35,seed=2); flow('li',LIN,[5,7,10,9,9,7],bt,fillp,56,1.35,seed=3); flow('lo',LOUT,[7,8,8,9,10,10,9,8],bt,ejp,56,1.35,seed=4)
lights((.15,-1,.1)); kit.look(cam,(2.5,-27,3.2),(.5,0,1.6),(0,0,1))

if globals().get('COND'):
    act=D['act'].astype(float); W=[o for o,*_ in MOV if o.name.startswith('wall')][0]; W.data.attributes.new('glow','FLOAT','POINT')
    nt=gm.node_tree; L=nt.links.new; O=[q for q in nt.nodes if q.type=='OUTPUT_MATERIAL'][0]; src=O.inputs[0].links[0].from_socket; at=nt.nodes.new('ShaderNodeAttribute'); at.attribute_name='glow'; em=nt.nodes.new('ShaderNodeEmission'); em.inputs[0].default_value=(1,.62,.12,1); L(at.outputs['Fac'],em.inputs[1]); ad=nt.nodes.new('ShaderNodeAddShader'); L(src,ad.inputs[0]); L(em.outputs[0],ad.inputs[1]); L(ad.outputs[0],O.inputs[0])
    Pn={k:D[k]-C0 for k in ('SA','AV','HIS0','HIS1')}; RB,LB=D['RBB']-C0,D['LBB']-C0
    def wire(nm,pts,r):
        P,_=spline(pts,60) if len(pts)>3 else (np.array(pts,float),0); m=cyc.flesh('w'+nm,(1,.78,.25),sss=0,rough=.35,bump=0,mottled=0,coat=.3); B=m.node_tree.nodes['Principled BSDF']; B.inputs['Emission Color'].default_value=(1,.7,.18,1); me=kit.tube_mesh('w'+nm,P*S,r*S,10); me.materials.clear(); me.materials.append(m); o=kit.instance('w'+nm,me); return B
    def ball(nm,c,r): v,f=kit.icosphere_pts(3); m=cyc.flesh('b'+nm,(1,.78,.25),sss=0,rough=.35,bump=0,mottled=0); B=m.node_tree.nodes['Principled BSDF']; B.inputs['Emission Color'].default_value=(1,.7,.18,1); kit.mesh_obj('b'+nm,(v*r+c)*S,f,m); return B
    r_=np.random.default_rng(3); el=[(ball('sa',Pn['SA'],3.4),0),(ball('av',Pn['AV'],2.8),95),(wire('his',[Pn['AV'],Pn['HIS0'],(Pn['HIS0']+Pn['HIS1'])/2,Pn['HIS1']],1.1),135),(wire('rb',[Pn['HIS1']]+list(RB),.8),148),(wire('lb',[Pn['HIS1']]+list(LB),.8),148)]
    hv=(D['wall_v']+C0-D['base'])@D['ax']; ven_=np.where((D['region']==2)&(hv>25))[0]; W0=D['wall_v'].astype(float)
    for side,src_ in ((-1,RB[-1]),(1,LB[-1])):
        cand=ven_[((W0[ven_]-base)@D['sep_n'])*side>0]
        for j in r_.choice(cand,16,replace=False):
            e=W0[j]*.86+src_*.14; mid=(src_+e)/2+D['ax']*6; el.append((wire(f'p{side}{j}',[src_,(src_+mid)/2+r_.normal(0,2,3),mid,(mid+e)/2+r_.normal(0,2,3),e],.42),160))
    KT=[0,5,9,14,22,30,36,48,60,71]; KM=[-40,0,40,95,135,158,185,235,420,820]
    def frame(f):
        ms=float(np.interp(f,KT,KM)); beat(float(np.clip((ms+0)/833+.0,0,.999))) if ms>0 else beat(0); g=np.where(act<9000,1.5*np.exp(-np.clip((ms-act)/38,0,9))*(ms>act)+0*act,0); W.data.attributes['glow'].data.foreach_set('value',g.astype(np.float32)); W.data.update()
        for B,t0 in el: B.inputs['Emission Strength'].default_value=.10+5*math.exp(-((ms-t0-6)/22)**2)
