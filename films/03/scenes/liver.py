# pressure backs up into the body: right heart, great veins, neck veins and liver in their true places. 0-20 normal, 20-150 swelling, 160-199 loop
O=organ('gut'); HD=np.load('/home/claude/heart/heart_data.npz'); HC=HD['C0'].astype(float); C0=A_([-8,-110,1235.]); K=1/30.; r=R3(3); W3=lambda p:(A_(p,float)-C0)*K
lm=vmat('liv',rough=.32,bump=.28,ns=2.2,coat=.55,mott=.16); lm.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value=.50; LV,LF=O['liv']; LC=LV.mean(0)
vn=F_('vn',(.20,.17,.46),bump=.12,coat=.45); ht=F_('ht',(.50,.075,.06),bump=.3,nscale=2.2,mottled=.3,coat=.4); ar=F_('aor',(.72,.07,.05),bump=.12,coat=.4); pa_=F_('pul',(.18,.24,.55),bump=.12,coat=.4); pv_=F_('pvn',(.62,.13,.12),bump=.12,coat=.4); H=[]
for k,m in (('wall',ht),('p_FMA3736',ar),('p_FMA3768',ar),('p_FMA66326',pa_),('p_FMA66643',pv_),('p_FMA4720',vn),('p_FMA10951',vn),('p_FMA3802',ar),('p_FMA3818',ar),('p_FMA3895',ar),('p_FMA71567',pa_)):
    V=HD[k+'_v'].astype(float)+HC; F=HD[k+'_f']; F=F[(np.abs(V[:,0]-HC[0])<44)[F].all(1)] if '66' in k else F; H.append((obj((V-C0)*K,F,m),V,k))
def ends(k,top): V=HD[k+'_v'].astype(float)+HC; z=V[:,2]; q=V[z>z.max()-3] if top else V[z<z.min()+3]; return q.mean(0),np.ptp(q[:,:2],axis=0).mean()/2
SV,SR_=ends('p_FMA4720',1); IV,IR=ends('p_FMA10951',0)
def curve(P,n=60):
    from scipy.interpolate import splprep,splev
    P=A_(P,float); t,_=splprep(P.T,s=0,k=min(3,len(P)-1)); return A_(splev(np.linspace(0,1,n),t)).T
x,y,z=SV; X,Y,Z_=IV
VS=[  # path, start radius, end radius, how much it swells
 (curve([(x,y,z-3),(x-1,y-1,z+14),(x-7,y-4,z+32),(x-14,y-5,z+54),(x-18,y-4,z+82),(x-23,y-1,z+116)]),SR_,6.2,.55),
 (curve([(x-6,y-4,z+30),(x+12,y-11,z+37),(x+36,y-14,z+44),(x+54,y-9,z+54),(x+61,y-5,z+76),(x+66,y-1,z+116)],80),7.2,5.8,.55),
 (curve([(X,Y,Z_+3),(X-1,Y+2,Z_-20),(X+2,Y+6,Z_-60),(X+5,Y+9,Z_-110),(X+6,Y+11,Z_-170)]),IR,10.5,.42)]
hv=[((X-1,Y+1,Z_-12),(X-26,Y-8,Z_-24),(X-52,Y-14,Z_-46),(X-74,Y-10,Z_-74)),((X,Y,Z_-12),(X-10,Y-22,Z_-26),(X-18,Y-42,Z_-48),(X-24,Y-54,Z_-74)),((X+2,Y,Z_-12),(X+20,Y-20,Z_-20),(X+42,Y-38,Z_-28),(X+66,Y-48,Z_-36))]
for q in hv:
    c=curve(q); VS.append((c,7.0,2.2,.85))
    for i,s in ((22,1),(34,-1),(44,1)): p=c[i]; d=c[i+4]-c[i]; d/=np.linalg.norm(d); n=np.cross(d,[0,1,0]); n/=np.linalg.norm(n); VS.append((curve([p,p+d*9+n*s*8,p+d*19+n*s*20,p+d*26+n*s*33]),3.0,1.1,.85))
TT=cKDTree(LV)
def ring(c,r0,r1,k,n=18):
    T=np.gradient(c,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; N=np.cross(T,[.13,.97,.21]); N/=np.linalg.norm(N,axis=1)[:,None]; B=np.cross(T,N); a=np.arange(n+1)/n*2*np.pi; R=np.linspace(r0,r1,len(c))*k; return (c[:,None]+R[:,None,None]*(np.cos(a)[None,:,None]*N[:,None]+np.sin(a)[None,:,None]*B[:,None])).reshape(-1,3)
VO=[(obj(np.zeros((len(c)*19,3)),grid(len(c),19),vn),c,a,b,s) for c,a,b,s in VS]
cb=np.tile(A_([.50,.17,.12]),(len(LV),1))*(1+.05*nz(LV,.08,3))[:,None]; NUT=np.clip(.5+.9*nz(LV,.42,5),0,1); LO_=cmesh('liver',(LV-C0)*K,LF,cb,lm); HV=np.vstack([c for c,*_ in VS[3:]]); near=np.exp(-(cKDTree(HV).query(LV)[0]/16)**2)
view=std((-1.2,-23.0,1.2),(-.15,0,-1.15),fs=30)
def frame(f):
    w=ss(f,20,150); b=(f%20)/20.; sq=float(sm(b/.35)*(1-sm((b-.45)/.4)))*(1-.45*w); a=.5-.5*math.cos(2*np.pi*(b-.75))
    for o,c,r0,r1,s in VO: setv(o,(ring(c,r0,r1,(.92+s*w)*(1+(.015+.045*w)*a))-C0)*K)
    for o,V,k in H:
        if k in('p_FMA4720','p_FMA10951'): m=V.mean(0); W=m+(V-m)*A_([1+(.46 if '4720' in k else .30)*w]*2+[1.]); 
        else: m=HD['base']; g=1+.05*w; W=V+(V-m)*(g-1)*A_([1.6*float(1),1,1])-(V-HC)*A_([1,1,1])*.035*sq
        setv(o,(W-C0)*K)
    g=1+.13*w; top=LV[:,2].max(); W=(LV-A_([LC[0],LC[1],top]))*A_([1+.06*w,1+.10*w,g])+A_([LC[0],LC[1],top]); setv(LO_,(W-C0)*K); setc(LO_,paint(paint(cb,.55*w*np.ones(len(LV)),(.30,.055,.075)),w*(.55*NUT*(.4+.6*near)),(.20,.03,.06)))
