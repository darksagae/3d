# from one stem cell to all lines (0-200): it gives a lymphoid (left, blue) and a myeloid (right, rose) cell, each of these gives the next ones, until the finished cells stand in the bottom row
exec(open(HERE+'/lib.py').read()); cl_=lambda t:min(1.,max(0.,t)); r=R3(4); Z=[4.05,2.45,.75,-1.15]
LC=dict(st=lambda:stemc(1),ly=lambda:lymphocyte(1,3,col=(.42,.56,.80),l=4),my=lambda:blast(1,2),em=lambda:eryth(0),gm=lambda:myelo(),T=lambda:lymphocyte(1,5,col=(.34,.62,.66),l=4),B=lambda:lymphocyte(1,6,col=(.44,.46,.80),l=4),er=lambda:eryth(2),mk=lambda:megak(1),ne=lambda:neutrophil(1,2,l=4),mo=lambda:Cell(1,8,mem=F_('mom',(.56,.54,.66),bump=.3),cyt=F_('moc',(.72,.70,.82),rough=.55),nuc=((-.05,.12,.52,.40,.5),),l=4))
#      name parent  x      row  size start
ND=[('st',None,.0,0,.62,0),('ly','st',-1.55,1,.52,14),('my','st',1.05,1,.54,20),('T','ly',-2.55,2,.44,58),('B','ly',-1.45,2,.44,66),('em','my',.15,2,.52,60),('gm','my',2.05,2,.54,70),('mk','em',-.72,3,.74,104),('er','em',.72,3,.38,112),('ne','gm',1.72,3,.46,108),('mo','gm',2.72,3,.46,118)]
D={}; dot=ball(F_('dot',(.80,.66,.58),bump=.1),2,(.030,)*3)
for n,p,x,k,s,t in ND:
    e=clone(proto(LC[n]()),(0,0,0)); pos=A_([x*.86,0,Z[k]]); D[n]=(e,pos,s,t,p,r.uniform(0,6)); 
DT=[]
for n,(e,pos,s,t,p,ph) in D.items():
    if p: a=D[p][1]+A_([0,.5,0]); b=pos+A_([0,.5,0]); [DT.append((inst(dot),a*(1-u)+b*u+A_([.25*math.sin(np.pi*u)*np.sign(pos[0]-D[p][1][0]),0,0]),t+6+30*u)) for u in np.linspace(.1,.95,16)]
# what leaves at the bottom: red cells and platelets
RD=rbcd(.24); PL=ball(F_('plt',(.86,.76,.70),bump=.35,nscale=8),3,(.11,.05,.10),b=.1); OUT=[(inst(RD),A_([.62+r.uniform(-.45,.45),r.uniform(-.2,.3),-2.0-.42*i]),146+4*i,D['er'][1],r.uniform(0,6,3)) for i in range(8)]+[(inst(PL),A_([-.62+r.uniform(-.55,.55),r.uniform(-.2,.3),-2.25-.20*i]),140+2.6*i,D['mk'][1]+A_([0,0,-.5]),r.uniform(0,6,3)) for i in range(15)]
view=std((.4,-12.0,1.4),(.08,0,.55),fs=1.6)
def frame(f):
    for n,(e,pos,s,t,p,ph) in D.items():
        w=.03*A_([math.sin(f*.05+ph),0,math.cos(f*.045+ph)])
        if p is None: put(e,pos+w,(0,.2*math.sin(f*.03),0),s*(1+.06*math.sin(np.pi*cl_(f/40.)))); continue
        k=ss(f,t,t+34); a=D[p][1]; q=a*(1-k)+pos*k+A_([.25*math.sin(np.pi*k)*np.sign(pos[0]-a[0]),.62*(1-k)**.5,0]); put(e,q+w,(0,(1-k)*1.2+.15*math.sin(f*.03+ph),0),s*(.62+.38*k)*ss(f,t-1,t+5)+1e-3)
    for o,p,t in DT: k=ss(f,t,t+8); put(o,p,s=k+1e-3,hide=k<.02)
    for o,p,t,a,ph in OUT: k=ss(f,t,t+26); q=a*(1-k)+p*k+A_([0,.35*(1-k),0]); put(o,q+.04*A_([math.sin(f*.05+ph[0]),0,math.cos(f*.05+ph[1])]),ph+f*.012,s=ss(f,t,t+8)+1e-3,hide=f<t+1)
