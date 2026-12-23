# liver cells; one parasite inside grows into thousands and the cell bursts. 0..180
exec(open(HERE+'/lib.py').read()); hm_=F_('hep',(.62,.26,.16),bump=.35); hc=F_('hepc',(.78,.42,.28),rough=.6,bump=.5,nscale=7,mottled=.35); r=R3(2); gm_=F_('gly',(.92,.72,.52),mottled=.1); mi=F_('mit',(.56,.20,.18))
C=[]
for i,(x,z) in enumerate(((0,0),(-3.7,.4),(3.7,-.3),(-1.9,3.5),(1.9,3.4),(-1.8,-3.5),(2.0,-3.6),(-5.5,3.8),(5.6,3.2),(-5.5,-3.2),(5.7,-3.8),(0,6.9),(0,-7),(3.8,6.8),(-3.8,6.8),(3.8,-7),(-3.8,-7))):
    c=Cell(2.02,30+i,mem=hm_,cyt=hc,nuc=((-.48,.45,.24,.24,0),) if i==0 else ((.05,.05,.27,.27,0),),gran=((mi,46,.03,.055),(gm_,24,.025,.05)),rough=.035,squash=(1,.8,1),l=4); c.at((x,0,z)); C.append(c)
sz=F_('szw',(.52,.50,.78),coat=.3,bump=.3); body=inst(ball(sz,5,(1,.42,1),b=.05),(0.15,-.55,-.15)); mm=ball(PM(),2,(.8,.8,1.1)); N=[]
for i in range(620): a=i*2.39996; q=((i+.5)/620)**.5; N.append((inst(mm),A_([math.cos(a)*q,-.40*math.sqrt(max(0,1-q*q))-.04,math.sin(a)*q]),r.uniform(0,6,3),r.normal(0,1,3)))
sp_=inst(data_sp(1.2,.09,0)); view=std((.4,-13,.9),(0,0,0))
def frame(f):
    u=ss(f,0,30); put(sp_,A_([4.5,-1.6,3.6])*(1-u)+A_([.15,-.78,-.15]),(0,.8*(1-u),0),s=1-.4*ss(f,30,42),hide=f>42); g=ss(f,34,140); R=.22+1.35*g; b=ss(f,150,180); put(body,s=R*(1-.0*b)+1e-3,hide=f<34 or f>153)
    for k,(o,p,rt,v) in enumerate(N): w=ss(f,70+k%40,110+k%40); put(o,A_([.15,-.55,-.15])+p*R*1.03+(p*A_([1,2.2,1])*3.2+v*.7)*b,rt+b*2,s=(.050+.018*g)*w+1e-4,hide=w<=0)
    for o,_ in C[0].M: o.hide_render=f>158 and o not in ()
    for x in C[0].G: x[0].hide_render=f>158
