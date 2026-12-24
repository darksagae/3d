# the kinds of vaccine, one after another: weakened living germ, killed germ, harmless toxin, single protein, mRNA in a fat droplet, sugar joined to a protein. 0..220
exec(open(HERE+'/lib.py').read()); r=R3(5); POS=[(-1.55,3.35),(1.55,3.35),(-1.55,.75),(1.55,.75),(-1.55,-1.85),(1.55,-1.85)]; E=[]; orient=lambda o,n:setattr(o,'rotation_euler',Vector(n).to_track_quat('Z','Y').to_euler())
def sph(n): return [A_([math.sqrt(1-z*z)*math.cos(i*2.39996),math.sqrt(1-z*z)*math.sin(i*2.39996),z]) for i in range(n) for z in (1-2*(i+.5)/n,)]
def new(): e=empty(); E.append(e); return e
# 1 living, weakened virus: envelope with few spikes, it still moves
e=new(); inst(ball(F_('lv',(.90,.60,.22),bump=.5,nscale=6,coat=.4),4,(.66,)*3,b=.06,fr=5),par=e); sp=beads([[0,0,0],[0,0,.10],[0,0,.20],[.05,.0,.28],[-.05,.0,.28]],[.04,.04,.045,.065,.065],F_('spk',(.90,.30,.20),bump=.2,coat=.4),l=2)
for n in sph(44): o=inst(sp,n*.64,par=e); orient(o,n)
# 2 killed virus: a grey, dented shell, no movement
e=new(); m=F_('kv',(.50,.50,.52),bump=.5,nscale=8,coat=.15); pr=ball(m,2); inst(ball(F_('kv0',(.36,.36,.38)),4,(.62,)*3),par=e); [inst(pr,n*(.66-.10*(n[0]>.4)*(n[2]>.1)),s=.105,par=e) for n in sph(150)]
# 3 toxin made harmless: its grip is covered by grey caps
e=new(); inst(beads([[0,0,-.42],[-.25,0,-.12],[.25,0,-.12],[0,.12,.10],[-.30,0,.30],[.30,0,.30],[0,0,.42]],[.30,.27,.27,.28,.24,.24,.24],F_('tox',(.66,.36,.66),bump=.4,nscale=6,coat=.35)),par=e); cp=ball(F_('cap_',(.72,.74,.76),coat=.2),3); [inst(cp,p,s=.17,par=e) for p in ((-.36,-.22,.44),(.36,-.22,.44),(0,-.26,.60),(-.14,-.30,.16),(.18,-.28,-.10))]
# 4 one single protein, many copies as small round particles
e=new(); kn=beads([[n[0]*.20,n[1]*.20,n[2]*.20] for n in sph(26)],.066,F_('hbs',(.30,.66,.62),bump=.2,coat=.4),l=2); [inst(kn,p,s=1.05,par=e) for p in ((0,0,0),(.44,.05,.22),(-.42,.0,.26),(.14,.1,.50),(-.20,.05,-.46),(.36,0,-.36),(-.52,.1,-.18))]
# 5 mRNA folded inside a fat droplet, cut open
e=new(); hd=ball(F_('lip',(.88,.72,.34),coat=.3),2); [inst(hd,n*.76,s=.060,par=e) for n in sph(420) if n[1]>-.25]; inst(ball(see('lpd',(.98,.90,.66),.16,rough=.2,coat=.5),4,(.72,)*3),par=e); q=R3(8); K=np.cumsum(q.normal(0,1,(26,3)),0); K=K-K.mean(0); K=K/np.abs(K).max(0)*A_([.48,.22,.48]); from scipy.interpolate import CubicSpline as CS_
RN=CS_(np.arange(26),K)(np.linspace(0,25,420)); tube(RN,.026,F_('rna',(.86,.24,.30),coat=.4),7,e); bs=ball(F_('rnb',(.96,.72,.60),coat=.3),1); [inst(bs,p+[0,-.03,0],s=.030,par=e) for p in RN[::6]]
# 6 conjugate: sugar chains joined to a carrier protein
e=new(); inst(beads([[0,0,0],[-.22,0,.10],[.22,0,.08],[0,.1,.26],[-.12,0,-.24],[.16,0,-.22]],[.26,.22,.22,.22,.22,.21],F_('car',(.30,.52,.80),bump=.4,nscale=6,coat=.35)),par=e); sb=F_('vis',(.98,.78,.34),coat=.4); su=data(*(lambda V:(V[0]*A_([1,1,.55]),V[1]))(ico(1)),sb); CH=[]
for i,a in enumerate(np.arange(7)*2*np.pi/7+.3):
    d=A_([math.cos(a),-.25,math.sin(a)]); nn=A_([-math.sin(a),0,math.cos(a)]); [CH.append(inst(su,d*(.36+.115*j)+nn*.07*math.sin(j*1.1+i),(a*2+j,j*.7,0),.075,par=e)) for j in range(7)]
halo=[inst(ball(see('hal',(.99,.93,.86),.10,rough=.3,coat=.6),4),s=.01) for _ in range(6)]
FD=[(inst(ball(F_('spk2',(.70,.44,.40)),2)),A_([r.uniform(-4,4),r.uniform(2.,5),r.uniform(-6,6)]),r.uniform(0,6,3),r.uniform(.03,.08)) for _ in range(60)]; T0=[8,40,72,102,134,168]; view=std((.4,-13.0,.9),(0,0,.25))
def frame(f):
    a=2*np.pi*f/120
    for i,(e,(x,z)) in enumerate(zip(E,POS)):
        on=ss(f,T0[i],T0[i]+16)*(1-ss(f,(T0+[400])[i+1]+2,(T0+[400])[i+1]+20)); live=i!=1; put(e,(x+.05*live*math.sin(a+i),-.9*on,z+.06*live*math.cos(a*(2 if i==0 else 1)+i)),(0,.0 if not live else .16*math.sin(a+i),.35*math.sin(f*.03+i) if i<4 else .12*math.sin(f*.03+i)),s=1.02*(.92+.36*on)); put(halo[i],e.location,s=1.28*on+1e-3,hide=on<.02)
    for o,p,rt,s in FD: put(o,p+.2*A_([math.sin(f*.03+rt[0]),0,math.cos(f*.025+rt[1])]),s=s)
