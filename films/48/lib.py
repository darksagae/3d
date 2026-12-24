# film 48 shared parts. real units (mm) from BodyParts3D: x<0 is the patient's right, y smaller is the front
def thyroid(h=1.35):   # modelled gland around the real trachea: smooth union of two lobes, isthmus. cached
    p='/tmp/thy_mesh.npz'
    if not os.path.exists(p):
        from skimage.measure import marching_cubes as mc
        X,Y,Z=[np.arange(a,b,h) for a,b in ((-40,40),(-135,-65),(1355,1450))]; G=np.stack(np.meshgrid(X,Y,Z,indexing='ij'),-1); D=[]
        for s in (-1,1):
            for c,r in (((19.5*s,-97,1386),(10,11,16)),((20.5*s,-94,1402),(8.5,9.5,17)),((21.5*s,-91,1417),(5.5,6.5,15))): D.append((np.linalg.norm((G-A_(c))/A_(r),axis=-1)-1)*min(r))
        for x in (-10,-5,0,5,10): D.append((np.linalg.norm((G-A_([x,-116.5+abs(x)**2*.055,1388]))/A_([7,3.0,7.5]),axis=-1)-1)*3.6)
        k=.55; F=-np.log(sum(np.exp(-k*d) for d in D))/k; v,f,_,_=mc(F,0.); v=v*h+A_([X[0],Y[0],Z[0]]); fl=h*A_(np.gradient(F)).reshape(3,-1).T; fl/=np.linalg.norm(fl,axis=1)[:,None]+1e-9; n=fl[cKDTree(G.reshape(-1,3)).query(v)[1]]; j=cKDTree(v).query(v,90)[1]
        for _ in range(3): n=n[j].mean(1); n/=np.linalg.norm(n,axis=1)[:,None]+1e-9
        np.savez(p,v=v,f=f,n=n)
    Q=np.load(p); return Q['v'],Q['f'][:,::-1],Q['n']
def larynx():   # thyroid cartilage (shield, open behind) and cricoid ring
    a=np.radians(np.linspace(-118,118,90)); u=np.linspace(0,1,40); A,U=np.meshgrid(a,u,indexing='ij'); r=17+1.5*U; pk=np.exp(-(A/.30)**2); X=r*np.sin(A)*1.05; Y=-98-r*np.cos(A)*1.05-5.5*pk*(.35+.65*U); Zt=1452-9*np.exp(-(A/.22)**2)+3*np.abs(A)/2; Zb=1428+2*np.abs(np.sin(A)); Z=Zb+(Zt-Zb)*U; n=np.stack([np.sin(A),-np.cos(A),0*A],-1); P=np.stack([X,Y,Z],-1); V1=(P+n*1.1).reshape(-1,3); V2=(P-n*1.1).reshape(-1,3); g=grid(90,40); m=3600; ed=[]
    for r_ in (list(range(0,40)),list(range(89*40,90*40)),[i*40 for i in range(90)],[i*40+39 for i in range(90)]): q=A_(r_); ed.append(np.column_stack([q[:-1],q[1:],q[1:]+m])); ed.append(np.column_stack([q[:-1],q[1:]+m,q[:-1]+m]))
    t=np.linspace(0,2*np.pi,90); ring=np.column_stack([15.5*np.sin(t),-98-16*np.cos(t),1421.5+3.*(1-np.cos(t))]); return (np.vstack([V1,V2]),[g[:,::-1],g+m,np.vstack(ed)]),ring
