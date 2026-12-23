nn=np.array([-.45,.12,.88]); nn=-AX*.8+np.array([0,0,1.])*.6; nn/=np.linalg.norm(nn); pb=base+nn*5.3
wall(nn,pb); mitral(); tricuspid(); parts(COR,cor,lambda V:(V-pb)@nn<6); parts(CV,corv,lambda V:(V-pb)@nn<6); semilunar(aoV,(-.2,-.2,1),11.5,'aov'); semilunar(pv,(.1,.35,.9),12,'puv'); vessel(['FMA3736'],art,[(aoV+nn*12,nn)]); pulm_art([(pv+nn*8,nn)])
lights(nn,up=(0,-1,.2)); kit.look(cam,tuple(nn*20+base*S),tuple(base*S+np.array([0,-.3,.8])),(0,-1,.3))
