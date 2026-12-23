wall(); parts(['FMA7246'],val); parts(COR,cor); parts(CV,corv); aorta(); pulm_art(); pulm_vein(); cava()
lights((.15,-1,.1)); kit.look(cam,(2.5,-27,3.2),(.5,0,1.6),(0,0,1))
def frame(f): beat((f%40)/40)
