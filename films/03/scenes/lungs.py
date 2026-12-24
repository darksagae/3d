# real lungs and heart in their true places. 0-20 dry, 20-160 fluid climbs from the bases and the vessels of the lung fill, 180-239 the same breath repeated (loop 180-239)
O=organ('lungs'); C0=A_([0,-105,1250.]); K=1/33.; tr=F_('trm',(.90,.78,.70),bump=.3,nscale=3); D=[]; r=R3(3); HD=np.load('/home/claude/heart/heart_data.npz'); HC=HD['C0'].astype(float)
lm=vmat('lungv',rough=.36,bump=.35,ns=3.2,coat=.5,mott=.14); LP=lm.node_tree.nodes['Principled BSDF']; LP.inputs['Alpha'].default_value=.42
WET=(.42,.085,.11); 
def base(V): return np.tile(A_([.88,.54,.50]),(len(V),1))*(1+.06*nz(V,.10,3)-.10*np.clip(nz(V,.22,4),0,9))[:,None]
for k,(V,F) in O.items():
    if k in('tra','bro'): D.append((obj((V-C0)*K,F,tr),V,k,None,None)); continue
    c=base(V); zb=1118.; hil=np.exp(-(((np.abs(V[:,0])-22)/38)**2+((V[:,2]-1240)/42)**2)); lev=(V[:,2]-zb)/255.+.05*nz(V,.09,6)+.035*nz(V,.3,8)-.12*hil; D.append((cmesh(k,(V-C0)*K,F,c,lm),V,k,c,lev))
ht=F_('ht',(.50,.075,.06),bump=.3,nscale=2.2,mottled=.3,coat=.4); ar=F_('aor',(.72,.07,.05),bump=.12,coat=.4); pa_=F_('pul',(.18,.24,.55),bump=.12,coat=.4); pv_=F_('pvn',(.62,.13,.12),bump=.12,coat=.4); fa=F_('hfat',(.78,.55,.26),bump=.3,coat=.3); HH_=[]
for k,m in (('wall',ht),('p_FMA3736',ar),('p_FMA3768',ar),('p_FMA66326',pa_),('p_FMA66643',pv_),('p_FMA4720',pa_),('p_FMA3802',ar),('p_FMA3818',ar),('p_FMA3895',ar),('p_FMA71567',pa_)):
    V=HD[k+'_v'].astype(float)+HC; F=HD[k+'_f']; F=F[(np.abs(V[:,0]-HC[0])<40)[F].all(1)] if '66' in k else F; HH_.append((obj((V-C0)*K,F,m),V))
ap=HD['apex']; bs=HD['base']
view=std((0,-19.2,1.1),(0,0,-.62),fs=30); cyc.area('b',(0,9,6),(0,0,0),7,1500,(1,.7,.6))
bv=O['bro'][0]; mk=ball(glow('mist',(.62,.84,1.),.55),2); TP=[]
for p in bv[r.integers(0,len(bv),170)]: s_=1 if p[0]>0 else -1; mid=A_([s_*24,-92,1290.]); TP.append((inst(mk),[A_([0,-100,1425.]),A_([0,-98,1318.]),mid,(mid+p)/2,p],r.uniform(),r.normal(0,1,3)))
def frame(f):
    br=.5-.5*math.cos(2*np.pi*f/60.); w=ss(f,20,165); amp=1-.45*w; b=(f%20)/20.; sq=float(sm(b/.35)*(1-sm((b-.45)/.4)))*(1-.55*w)
    for o,V,k,c,lev in D:
        W=V.copy()
        if k not in('tra','bro'):
            W[:,2]=1290+(V[:,2]-1290)*(1+.060*br*amp); W[:,:2]=(V[:,:2]-C0[:2])*(1+.030*br*amp)+C0[:2]; q=sm((.62*w-lev)/.13)*(w>0); setc(o,paint(paint(c,.30*w,(.66,.20,.20)),q*.90,WET)); 
        elif k=='bro': W[:,2]=1310+(V[:,2]-1310)*(1+.05*br*amp)
        setv(o,(W-C0)*K)
    for o,V in HH_: g=(1+.10*w)*(1-.045*sq); u=np.clip((V-bs)@(ap-bs)/((ap-bs)@(ap-bs)),0,1)[:,None]; W=V+(V-bs)*(g-1)*np.minimum(1,.35+u); setv(o,(W-C0)*K)
    for o,Q,u,v in TP: q=float(np.clip(br*(1.25)-.25*u,0,1))*3.999; i=int(q); g=q-i; p=Q[i]*(1-g)+Q[i+1]*g+v*(1.5+1.2*(i>2)); put(o,(p-C0)*K,s=.036,hide=q<=.05 or (Q[4][2]-1118)/255.<.62*w+.02)
