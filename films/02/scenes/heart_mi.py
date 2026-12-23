# whole beating heart; the LAD is blocked half-way down. frames 0..200: the muscle beyond the clot loses colour and stops moving.  run: SHOT heart_mi through heartfilm.py
mi_=mat('musmi',(.50,.075,.06)); fatmix(mi_); W_=wall(mm=mi_); parts(['FMA7246'],val); parts(COR,cor); parts(CV,corv); aorta(); pulm_art(); pulm_vein(); cava(); L_=lad()
OCC=-3.; WV=D['wall_v'].astype(float); T3=np.array([(35.1,-4),(35.5,-15),(37.5,-30),(39.5,-40),(42,-47),(42,-17),(47,-26),(50,-36),(31,-26),(33,-38)],float); pth=np.vstack([np.linspace(T3[i],T3[j],12) for i,j in ((0,1),(1,2),(2,3),(3,4),(1,5),(5,6),(6,7),(1,8),(8,9))])
dd,_=cKDTree(pth).query(WV[:,[0,2]]); ny=noise(WV,.22,11); terr=(1-sm((dd-6.5-2.4*ny)/9))*(1-sm((WV[:,1]-14)/16))*(1-sm((WV[:,2]-OCC+3-2.4*ny)/11))
def mixattr(m,name,col): 
    a=W_ if 0 else None; fatmix(m,name,col)
WO=[o for o in scn.objects if o.name.startswith('wall')][0]; attr(WO,'mi',terr*0); attr(WO,'pal',terr*0); fatmix(mi_,'mi',(.085,.030,.060)); fatmix(mi_,'pal',(.36,.24,.20))
lm2=L_[0].data.materials[0] if hasattr(L_[0],'data') else L_[0][0].data.materials[0]; fatmix(lm2,'dst',(.10,.012,.03))
LO=[(o,np.array([v.co[:] for v in o.data.vertices])) for o in scn.objects if o.name.startswith('lad')]; LS=[]
for o,_v in LO:
    i=[q for q in range(len(MOV)) if MOV[q][0]==o][0]; P=MOV[i][1]; d=(o.name[:4] in('lad0','lad2'))*sm((OCC-P[:,2])/2.0); attr(o,'dst',d*0); LS.append((o,d))
def setattr_(o,n,v): o.data.attributes[n].data.foreach_set('value',np.asarray(v,np.float32))
iw=[q for q in range(len(MOV)) if MOV[q][0]==WO][0]; o_,P_,V_,A_=MOV[iw]
lights((.32,-1,.12)); kit.look(cam,(8.4,-18.2,2.),(1.25,0,.4),(0,0,1))
def frame(f):
    k=float(sm((f-10)/20)); m=float(sm((f-20)/110)); setattr_(WO,'mi',terr*np.clip(m*1.5-.5*(1-terr),0,1)*.92); setattr_(WO,'pal',terr**2*.0)
    for o,d in LS: setattr_(o,'dst',d*k)
    MOV[iw]=(o_,P_,V_*(1-.75*terr*m)[:,None],A_); beat((f%40)/40)
