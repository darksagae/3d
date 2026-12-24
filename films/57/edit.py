R=lambda n,k=2,a=0:range(a,n,k)
def W(i,a,b=None,pad=.0,n=62):   # label from the words a (to the words b) of line i
    t=L[i][2]; p=t.index(a)/len(t); q=(t.index(b)+len(b))/len(t) if b else p+n/len(t); return max(0,p-.01),min(1,max(q,p+45/len(t))+pad)
def lab(i,a,clip,name,k,side,y,b=None): p,q=W(i,a,b); return (i,p,q,clip,name,k if isinstance(k,list) else [(0,*k)],side,y)

TITLE='Stroke'; SUB='time is brain'; CREDIT=['Brain and arteries: BodyParts3D © The Database Center for Life Science, CC BY 4.0 (modified)','Vessels, clot and cells modelled for this film, larger than life. For teaching.']
CLIPS={'map':('brain',{},R(81)),'slice':('slice',{},R(161)),'arrive':('clot',{},R(111)),'core':('brain',{},R(161)),'neuron':('neuron',{},R(161)),'pull':('clot',{},R(151)),'lyse':('clot',{},R(121)),'below':('brain',{},R(120)),'neck':('brain',{},R(120)),'sah':('brain',{},R(141)),'turn':('brain',{},R(120)),'plaque':('art_clot',{},R(140))}
OTHER=('art_clot','art_clot2'); SRC={k:[('origin/agent-8',k+'2' if k in('arrive','pull') else k)] for k in CLIPS}; SRC['plaque']=[('origin/agent-2','art_clot'),('origin/agent-2','art_clot2')]
Z=lambda a,b:(a,b)
SEG=[(0,2,'turn','loop',7),(2,3,'neck','loop',8),(3,4,'below','loop',8),(4,5,'map','lmap',[(4,0),(4.45,80),(4.95,80)]),(5,6,'map','lmap',[(5,80),(5.95,80)],((1.05,.5,.45),(1.3,.5,.38))),(6,7,'map','lmap',[(6,80),(6.95,80)],((1.3,.5,.45),(1.12,.5,.46))),
(7,8,'plaque','lmap',[(7,0),(7.3,8),(7.6,44),(7.95,100)]),(8,9,'arrive','lmap',[(8,0),(8.55,14),(8.95,108)]),(9,10,'slice','lmap',[(9,0),(9.95,14)],((1.0,.5,.5),(1.7,.70,.50))),(10,12,'core','lmap',[(10,0),(10.55,60),(10.95,104),(11.95,150)]),(12,13,'neuron','lmap',[(12,0),(12.95,160)]),
(13,15,'slice','lmap',[(13,14),(13.35,24),(13.95,110),(14.95,160)]),(15,16,'sah','lmap',[(15,0),(15.28,44),(15.95,140)]),(16,17,'below','loop',8),(17,18,'lyse','lmap',[(17,0),(17.95,120)]),(18,19,'turn','loop',7),(19,19.68,'slice','lmap',[(19,120),(19.66,150)],((1.0,.5,.5),(1.2,.6,.5))),(19.68,20,'core','lmap',[(19.68,100),(19.95,150)]),
(20,21,'lyse','lmap',[(20,0),(20.2,24),(20.95,120)]),(21,22,'pull','lmap',[(21,0),(21.35,30),(21.7,84),(21.95,150)]),(22,23,'turn','loop',7),(23,24,'core','lmap',[(23,40),(23.95,84)]),(24,25,'slice','lmap',[(24,130),(24.95,160)]),(25,26,'neck','loop',8),(26,27,'turn','loop',7)]
CL=[(0,-.2,.50),(30,.10,.50),(40,.38,.50),(46,.57,.50),(62,.78,.50),(110,.78,.50)]
import math as _m
sw=lambda x,a,y:[(f,x-a*_m.sin(f/120*2*_m.pi),y) for f in range(0,120,2)]
LABELS=[lab(2,'internal carotids','neck','Internal carotid artery',[(0,.375,.76),(15,.367,.76),(30,.365,.76),(45,.367,.76),(60,.375,.76),(75,.40,.76),(90,.415,.76),(105,.40,.76),(119,.376,.76)],'l',.14),lab(2,'vertebral arteries','neck','Vertebral artery',[(0,.585,.76),(15,.592,.74),(30,.600,.74),(45,.592,.74),(60,.585,.76),(75,.58,.76),(90,.578,.76),(105,.58,.76),(119,.585,.76)],'r',.14),
lab(3,'the circle of Willis','below','Circle of Willis',sw(.50,.015,.545),'l',.14),lab(16,'the basilar','below','Basilar artery',sw(.50,.025,.64),'r',.14),lab(16,'vertebral arteries','below','Vertebral artery',sw(.455,.035,.77),'l',.14),
lab(4,'The anterior cerebral','map','Anterior cerebral',(.33,.315),'l',.14),lab(4,'The middle cerebral','map','Middle cerebral',(.45,.42),'l',.74),lab(4,'The posterior cerebral','map','Posterior cerebral',(.93,.45),'r',.16,'we see'),
lab(5,'The leg is','map','Leg: top and inner side',(.55,.285),'l',.14),lab(5,'The face and arm','map','Face and arm: outer side',(.47,.41),'r',.72),lab(6,'Broca','map',"Broca's area: makes words",(.30,.48),'l',.16),lab(6,'Wernicke','map',"Wernicke's area: understands",(.66,.50),'r',.72),
lab(8,'a piece breaks','arrive','Clot',CL,'l',.18,'to the brain'),lab(9,'the tiny arteries','slice','Tiny deep arteries',(.755,.53),'r',.76),
lab(10,'the cells fall','core','Silent, but alive',(.42,.40),'l',.14),lab(11,'A dead core','core','Dead core',(.49,.45),'r',.14),lab(11,'the penumbra','core','Penumbra',(.325,.37),'l',.14),lab(23,'The penumbra','core','Living on the pressure',(.40,.42),'l',.16),
lab(12,'the pumps stop','neuron','The pumps stop, the cell swells',(.36,.31),'l',.12,'it swells'),lab(12,'glutamate','neuron','Glutamate',[(80,.62,.65),(160,.62,.67)],'l',.76),lab(12,'calcium','neuron','Calcium floods in',(.70,.72),'r',.78),
lab(13,'one gives way','slice','The vessel bursts',(.69,.50),'r',.16),lab(14,'The blood takes','slice','Blood in the brain',(.74,.52),'r',.16),lab(14,'the brain is pushed','slice','Pushed to the other side',(.43,.435),'l',.16),lab(24,'the pressure','slice','High pressure',(.75,.53),'r',.16),lab(19,'Fresh blood','slice','White on the CT',(.72,.53),'r',.16),
lab(15,'a small berry','sah','Berry aneurysm',(.488,.41),'l',.14),lab(15,'around the brain','sah','Blood around the brain',(.47,.44),'r',.14),
lab(20,'dissolve the clot','lyse','The clot dissolves',(.80,.50),'r',.18),lab(21,'a thin tube','pull','Thin tube',(.13,.50),'l',.18),lab(21,'the clot is caught','pull','The clot is caught',[(60,.72,.49),(76,.75,.49),(84,.70,.49),(100,.42,.49),(106,.25,.49),(112,-.1,.49)],'r',.18)]
