wall(); parts(COR,cor); parts(CV,corv); aorta(); pulm_art(); pulm_vein(); cava(); lights((.1,-1,.1),.85); cam.data.dof.use_dof=True
def frame(f):
    beat((f%40)/40); a=(f/120); p=(3.2-.9*a,-15.5,1.0-1.4*a); t=(2.4-.9*a,0,.6-1.4*a); kit.look(cam,p,t,(0,0,1)); cam.data.dof.focus_distance=11.4; cam.data.dof.aperture_fstop=.55
