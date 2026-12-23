_e=lambda i:en(i)+.3
LAB=[(st(24)+.6,st(24)+4.6,'cor','Left anterior descending',.672,.52,'r',1.08),(40.2,42.6,'orbit','Pulmonary veins',.27,.62,'l',.95),(34.6,36.6,'orbit','Pulmonary artery',.45,.32,'r',-.02),# t0,t1,shot,name,x,y,side,label y
(st(2)+1,B(3),'ext','Apex',.71,.85,'r',1.02),
(31.2,33.8,'orbit','Aorta',.44,.12,'l',-.02),(st(3)+5.5,st(3)+8.5,'orbit','Pulmonary artery',.50,.30,'r',.06) if 0 else (0,0,'x','',0,0,'l',0),
(st(7)+1.0,_e(7),'four','Right atrium',.27,.40,'l',.12),(st(7)+1.4,_e(7),'four','Left atrium',.46,.26,'r',.02),(st(7)+4,_e(7),'four','Right ventricle',.33,.66,'l',.98),(st(7)+4.4,_e(7),'four','Left ventricle',.63,.63,'r',.98),
(st(8)+1.2,_e(8),'four','Thick left wall',.80,.60,'r',.98),(st(8)+3.6,_e(8),'four','Thin right wall',.245,.70,'l',.98),
(st(9)+.6,_e(9),'four','Septum',.545,.57,'l',1.0),
(st(10)+3.5,_e(10),'right','Right atrium',.20,.24,'l',-.06),(st(11)+.4,_e(11),'right','Tricuspid valve',.355,.50,'l',1.06),(st(11)+2.2,_e(11),'right','Right ventricle',.50,.70,'r',1.06),
(st(12)+2,_e(13),'right','Chordae tendineae',.445,.60,'l',1.06),(st(12)+5.5,_e(13),'right','Papillary muscle',.56,.80,'r',1.06),
(st(14)+5.0,_e(14),'glass','Pulmonary valve',.53,.46,'r',1.02),(st(15)+.4,_e(15),'glass','Aorta',.45,.14,'l',-.02),
(st(16)+2.6,_e(16),'left','Left atrium',.27,.16,'l',-.10),(st(16)+3.8,_e(17),'left','Mitral valve',.39,.37,'l',1.06),(st(16)+5.6,_e(16),'left','Left ventricle',.50,.70,'r',1.06),(st(18)+.8,_e(18),'left','Papillary muscle',.67,.66,'r',1.06),
(st(19)+3.2,_e(20),'aov','Three cusps',.33,.52,'l',1.02),(st(21)+.6,st(21)+7,'aov','Coronary artery opening',.735,.45,'r',1.02),
(st(23)+2,_e(23),'left','Left ventricle wall',.72,.42,'r',1.06),
(st(25)+3.4,_e(26),'cond','Sinoatrial node',.285,.338,'l',-.02),(st(27)+1.2,_e(27),'cond','Atrioventricular node',.375,.63,'l',1.02),(st(28)+1.2,_e(28),'cond','Bundle of His',.47,.645,'l',1.02),(st(28)+4.6,_e(28),'cond','Purkinje fibres',.70,.79,'r',1.02),
]
PHASES=[(st(26)+3,_e(26),'P wave: atria'),(st(27)+3,_e(27),'The pause'),(st(28)+7.2,_e(28),'QRS: ventricles'),(st(29)+8.2,_e(29),'T wave: reset'),
(st(31)+.3,st(31)+3.6,'Atria squeeze'),(st(31)+6.4,_e(31),'Inlet valves close: lub'),(st(32)+.2,st(32)+3.3,'All four valves closed'),(st(32)+3.7,_e(32),'Exits open: blood shoots out'),(st(33)+1.6,st(33)+4.8,'Exit valves close: dub'),(st(33)+5.2,_e(33),'Filling again'),(st(34)+6,_e(34),'Ejection fraction: 55–70%')]
