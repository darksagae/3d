# see-through person. MODE flow 0-159 loop: the fluid is made in the ventricles, runs down the cord, up around the brain, and leaves near the top
# MODE ill 0-159 loop: the membranes round brain and cord are inflamed (slow soft glow)
exec(open(HERE+'/lib.py').read()); exec(open(HERE+'/person.py').read()); MD=os.environ.get('MODE','flow'); IL=MD=='ill'; P=Person(C0=(0,-1.0,13.05),alpha=.30,lungs=False); W=P.T; q=R3(4)
bm=P.BR[0][0].data.materials[0]; bm.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=1. if IL else .22
B_=lambda p:A_(p,float)/100.*.94+A_([0,-.05,.93]); vm=glow('vent',(.10,.42,1.),1.3) if not IL else F_('ventq',(.40,.55,.75))
def pch(K,n=120): K=A_(K); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))]; return _PI(d/d[-1],K)(np.linspace(0,1,n))
LVN={g:pch(B_([[g*13,-128,1588],[g*13,-100,1601],[g*18,-68,1597],[g*27,-54,1582],[g*31,-68,1566],[g*32,-94,1556]])) for g in (1,-1)}; MIDV=pch(np.vstack([B_([[0,-104,1588],[0,-92,1576],[0,-78,1556],[0,-66,1536],[0,-62,1518]])]))
if not IL:
    for g in (1,-1): inst(tubedr(W(LVN[g]),np.interp(np.linspace(0,1,120),[0,.12,.5,.68,.8,1],[.03,.075,.085,.095,.06,.02]),vm,12)); inst(tubed(W(pch([LVN[g][22],MIDV[8]],20)),.022,vm,8))
    inst(tubedr(W(MIDV),np.interp(np.linspace(0,1,120),[0,.2,.38,.55,.78,1],[.03,.08,.03,.022,.075,.03]),vm,12))
CQ=P.cord; low=pch(np.vstack([CQ[4:],[[0,-.40,9.2],[0,-.42,8.7]]]),160); sac=see('sac',(.45,.68,.95) if not IL else (.90,.30,.22),.22,rough=.2,coat=.6); inst(tubedr(W(low),.125*np.sqrt(np.clip((1-np.linspace(0,1,160))*14,.02,1)),sac,18)); nm=F_('root',(.95,.84,.58),coat=.4)
for i in range(7): x=.018*(i-3); inst(tubed(W(pch([CQ[78]+A_([x*.4,0,0]),[x*1.6,-.42,9.4],[x*2.2,-.41,8.8]],30)),.010,nm,6))
CB=B_([0,-91,1588]); SX=A_([.68,.86,.52])
def around(az,u): t=np.pi*(1-u); return CB+SX*A_([math.sin(t)*math.cos(az),math.sin(t)*math.sin(az),math.cos(t)])   # from under the brain (u=0) to the top (u=1)
pm=ball(glow('csfg',(.30,.66,1.),1.1),2); PA=[]
for i in range(300 if not IL else 0):
    g=1 if i%2 else -1; az=q.uniform(0,6.283); pth=[LVN[g][20:75][::-1] if i%3 else LVN[g][60:][::-1],MIDV]
    if i%5<2: pth+=[low[6:] + A_([q.uniform(-.08,.08),.07,0]),(low[6:]+A_([q.uniform(-.08,.08),-.08,0]))[::-1]]
    pth+=[A_([around(az,u) for u in np.linspace(.06,.99,50)])]; K=np.vstack(pth); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(K,axis=0),axis=1))]+np.arange(len(K))*1e-7; PA.append((inst(pm),d,W(K),q.uniform(),d[-1]))
world(col=(.24,.18,.18),k=.9,bg=(.026,.014,.018)); cyc.area('k',(9,-13,8),(0,0,0),5,2100,(1,.95,.88)); cyc.area('r',(-6,8,6),(0,0,0),5,1700,(.75,.84,1)); cyc.area('f',(-9,-11,-3),(0,0,0),8,800,(.9,.93,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
cg=glow('cordr',(1.,.16,.05),0.) ; cgo=inst(tubedr(W(low)+A_([0,-.0,0]),.095*np.sqrt(np.clip((1-np.linspace(0,1,160))*14,.02,1)),cg,14)) if IL else None; NZB=[nz(V,3.2,5) for _,V,_,_ in P.BR]
def frame(f):
    w=2*np.pi*f/160.; a=1.12+.14*math.sin(w); D=11.6; kit.look(c_,(D*math.sin(a),-D*math.cos(a),1.1),(0,.05,-.10),(0,0,1))
    if IL:
        k=.62+.38*math.sin(2*w); cg.node_tree.nodes['Principled BSDF'].inputs['Emission Strength'].default_value=.9*k
        for (o,V,k_,c),n in zip(P.BR,NZB): m=np.clip(.55+.6*n,0,1); setc(o,paint(c,m*.6,(.78,.12,.08))); o.data.color_attributes['g'].data.foreach_set('color',np.column_stack([(m*.42*k)[:,None]*A_([1.,.16,.05]),np.ones(len(V))]).astype(np.float32).ravel()); o.data.update()
    for o,d,K,u,L in PA:
        t=((u+f/160.*(1 if L>8 else 2))%1)*L; p=A_([np.interp(t,d,K[:,j]) for j in range(3)]); e=min(1,t/.15,(L-t)/.35); put(o,p,s=.024*max(e,.02))
