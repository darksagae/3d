R=lambda n,k=2:range(0,n,k); TITLE='Living bone'; SUB='how bone is broken and rebuilt'; CREDIT=['Femur: BodyParts3D © The Database Center for Life Science, CC BY 4.0 (modified)','Cells and molecules drawn larger than life. For teaching.']
CLIPS={'femur':('femur',{},R(120)),'trab':('trab',{},R(161)),'remodel':('remodel',{},R(241)),'rankl':('rankl',{},R(161)),'remodel_drug':('remodel',{'DRUG':'1'},R(141)),'rankl_deno':('rankl',{'MODE':'deno'},R(121)),'pulse':('pulse',{},R(161))}
SRC={k:[('origin/agent-7',k)] for k in CLIPS}
Z=lambda a,b:(a,b); HOLD=((1.0,.5,.5),(1.06,.5,.5)); LOW=((1.25,.5,.75),(1.55,.45,.72))
SEG=[(0,2,'femur','loop',9),(2,4,'remodel','map',[(0,0),(.12,6),(1,110)],HOLD),(4,5,'remodel','map',[(0,110),(.35,160),(1,240)],HOLD),(5,6,'remodel','map',[(0,0),(1,12)],LOW),(6,8,'rankl','map',[(0,0),(.5,78),(1,160)],HOLD),(8,9,'femur','loop',9),(9,10,'rankl','map',[(0,14),(1,80)],HOLD),(10,11,'remodel','map',[(0,150),(1,240)],HOLD),(11,12,'remodel','map',[(0,30),(1,84)],HOLD),(12,14,'trab','map',[(0,0),(.08,6),(.52,146),(1,160)],HOLD),(14,15,'femur','loop',9),(15,16,'trab','map',[(0,120),(1,160)],HOLD),(16,17,'remodel','map',[(0,160),(1,210)],HOLD),(17,18,'remodel','map',[(0,0),(1,240)],HOLD),(18,20,'remodel_drug','map',[(0,0),(.5,112),(1,140)],HOLD),(20,21,'rankl_deno','map',[(0,0),(1,120)],HOLD),(21,22,'rankl','map',[(0,90),(1,160)],HOLD),(22,24,'pulse','map',[(0,0),(1,160)],HOLD),(24,25,'femur','loop',9)]
_fe="(lambda p:rot(e.rotation_euler)@A_([(p[0]-C0[0])*K,(YC-C0[1])*K-.03,(p[1]-C0[2])*K]))"
_sh=_fe+"((X[np.where(H[:,np.argmin(abs(Z-745))])[0][0]]+1.0,745))"; _sp=_fe+"((X[H[:,np.argmin(abs(Z-822))]].mean(),822))"
_oc="A_(oc.e.location)"; _tv="(lambda v:v[np.argmin(np.hypot(v[:,0]-%s,v[:,2]-%s)+.35*v[:,1])])(A_([q.co[:] for q in O_[0].data.vertices]))"
_top="float(top(A_([%s]),A_([-1.3]),f)[0])"
# line, from, to (part of the line), clip, text, where, side, height on the screen
LABELS=[(1,.12,.42,'femur','Compact bone',_sh,'l',.72),(1,.34,.95,'femur','Spongy bone',_sp,'r',.26),
(2,.06,.55,'remodel','Osteoclast',_oc+"+A_([-.6,-.5,.98])",'l',.24),(2,.36,.72,'remodel','Many nuclei',"A_(oc.e.location)+A_([.70,-.75,.32])",'r',.24),(2,.76,1.,'remodel','Ruffled border',"A_(RF[4][0].location)+A_([0,-.05,-.15])",'l',.62),
(3,.10,.45,'remodel','Acid',"A_([.35,-1.62,-pit(f)+.16])",'r',.66),(3,.70,1.,'remodel','Pit in the bone',"A_([-1.55,-1.35,"+_top%"-1.55"+"])",'l',.66),
(4,.26,.58,'remodel','Osteoblasts',"A_(OB[0].e.location)+A_([0,-.5,-.12])",'l',.26),(4,.52,.98,'remodel','Osteoid',"A_([-.5,-1.36,"+_top%"-.5"+"-.12])",'l',.62),
(5,.10,.50,'remodel','Osteocyte',"A_([.3,-1.42,-2.5])",'l',.22),(5,.42,.80,'remodel','Long arms in tiny tunnels',"A_([1.15,-1.33,-2.80])",'c',.70),
(6,.02,.30,'rankl','Osteoblast',"A_([-1.6,-1.35,2.75])",'l',.20),(6,.34,.70,'rankl','RANK ligand (the key)',"A_(LG[1].location)+A_([0,-.22,-.66])",'l',.33),(6,.56,1.,'rankl','RANK (the lock)',"A_(RK[2].location)+A_([.2,-.12,.72])",'r',.68),
(7,.34,.80,'rankl','Osteoprotegerin (the decoy)',"A_(DC[1][0].location)+A_([0,-.12,.12])",'l',.44),
(8,.55,.98,'femur','Calcium store',_sp,'r',.26),(9,.35,.62,'rankl','More RANK ligand',"A_(LG[2].location)+A_([0,-.22,-.66])",'r',.33),
(11,.42,.85,'remodel','Osteoclast',_oc+"+A_([-.6,-.5,.98])",'l',.26),
(12,.05,.40,'trab','Healthy bone beams',_tv%("-.9","1.6"),'l',.22),(12,.72,1.,'trab','Thin, broken beams',_tv%("1.0","-.6"),'r',.30),
(14,.02,.36,'femur','Neck of the femur',_fe+"((X[H[:,np.argmin(abs(Z-822))]].mean()-19,799))",'r',.22),
(16,.30,.70,'remodel','Soft, unhardened osteoid',"A_([-.5,-1.36,"+_top%"-.5"+"-.12])",'l',.62),
(18,.36,.64,'remodel_drug','Bisphosphonate',"A_(BS[[k for k in range(len(BS)) if 1.75<abs(BS[k][1])<2.3][0]][0].location)+A_([0,-.1,0])",'l',.66),(18,.70,1.,'remodel_drug','Osteoclast swallows it',"A_(BS[[k for k in range(len(BS)) if .5<BS[k][1]<1.3][0]][0].location)+A_([0,-.1,0])",'r',.26),
(20,.06,.50,'rankl_deno','Denosumab (antibody)',"A_(DC[1][0].location)+A_([0,-.12,-.1])",'l',.56),(20,.42,.75,'rankl_deno','RANK ligand is caught',"A_(LG[2].location)+A_([.1,-.22,-.66])",'r',.28),
(22,.42,.70,'pulse','Osteoblasts wake up',"A_(OB[2].e.location)+A_([0,-.4,.1])",'l',.30),(22,.70,1.,'pulse','New bone',"A_([1.0,-1.36,-1.5+G(f)-.22])",'r',.66)]
