# signals reach the brain and turn up the thermostat (hypothalamus glows). 0..120
O=organ('brain'); C0=A_([0,-90,1572.]); K=1/19.; gm=F_('gm',(.80,.52,.46),bump=.12,nscale=3,coat=.35); wmt=F_('wmt',(.90,.80,.72),bump=.12); 
right=lambda V:V[:,0].mean()<0
for k,(V,F) in O.items():
    if k in('pons','med'): pass
    elif k in('cbl','mid','wm','BP51'): V,F=clipmesh(V,F,0,-.6,-1)
    elif V[:,0].mean()>0: continue
    obj((V-C0)*K,F,wmt if k in('wm','pons','med','mid') else gm)
ho=A_([-1.0,-112,1551.]); hy=glow('hyp',(1.,.42,.08),0.); H=inst(ball(hy,4,(.30,.36,.24),b=.06),(ho-C0)*K); r=R3(2); q=ball(glow('il',(1.,.70,.2),1.4),2); M=[(inst(q),r.uniform(),r.normal(0,1,3)) for _ in range(44)]; vs=F_('vs',(.72,.07,.06),coat=.4); s=np.linspace(0,1,60); PV=np.column_stack([.6+0*s,-1.2+.5*np.sin(s*3)-.1*s,-6.3+5.4*s]); tube(PV,.16,vs,12)
c=kit.camera(42); world(); area3(); cyc.area('s',(14,-6,5),(0,0,0),6,1800,(1,.93,.88)); kit.look(c,(14.5,-6.0,1.6),(0,-.1,-.3),(0,0,1)); c.data.dof.use_dof=False
def frame(f):
    P=hy.node_tree.nodes['Principled BSDF']; P.inputs['Emission Strength'].default_value=3.2*ss(f,45,100)*(1+.12*math.sin(f*.35)); H.scale=(1+.15*ss(f,45,100),)*3
    for o,u,v in M: k=(f/70+u)%1; i=min(int(k*59),58); put(o,PV[i]+v*A_([.05,.16,.08])+A_([.22,0,0]),s=.055*min(1,8*(1-k)))
