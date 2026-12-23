wall(); parts(COR,cor); parts(CV,corv); aorta(); pulm_art(); pulm_vein(); cava(); lights((.15,-1,.1))
L0=[(o,o.location.copy(),o.rotation_euler.copy()) for o in bpy.data.objects if o.type=='LIGHT']
from mathutils import Matrix
def frame(f):
    beat((f%20)/20); a=2*math.pi*(f/240); R=Matrix.Rotation(a,4,'Z')
    for o,l,r in L0: o.location=R@l; o.rotation_euler=(R.to_3x3()@r.to_matrix()).to_euler()
    kit.look(cam,tuple(R@__import__('mathutils').Vector((2.5,-27,3.2))),(.0,0.3,1.6),(0,0,1))
