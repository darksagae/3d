"""Cycles CPU render helper (skin-like SSS, procedural micro-texture, DoF, denoise)."""
import bpy, os
def setup(res=(540, 960), spp=16, bounces=6):
    s = bpy.context.scene; s.render.engine = 'CYCLES'; c = s.cycles; c.device = 'CPU'; c.samples = spp; c.use_adaptive_sampling = True; c.adaptive_threshold = .05
    c.use_denoising = True
    try: c.denoiser = 'OPENIMAGEDENOISE'
    except Exception as e: print('noOIDN', e)
    c.max_bounces = bounces; c.diffuse_bounces = 2; c.glossy_bounces = 2; c.transmission_bounces = 5; c.volume_bounces = 0; c.caustics_reflective = c.caustics_refractive = False
    s.render.use_persistent_data = True; s.render.resolution_x, s.render.resolution_y = res; s.render.resolution_percentage = 100
    s.view_settings.view_transform = 'AgX'; s.view_settings.look = 'AgX - Medium High Contrast'; s.render.image_settings.file_format = 'JPEG'; s.render.image_settings.quality = 93
def world(top=(.10, .03, .035), bot=(.02, .004, .006), k=1.0):
    w = bpy.data.worlds.new('w'); bpy.context.scene.world = w; w.use_nodes = True; w.node_tree.nodes['Background'].inputs[0].default_value = (*top, 1); w.node_tree.nodes['Background'].inputs[1].default_value = k
def flesh(name, col, sub=(1, .25, .15), sss=.35, scale=.25, rough=.42, bump=.25, nscale=9, mottled=.25, coat=.15, dark=None, nscale2=2.0):
    m = bpy.data.materials.new(name); m.use_nodes = True; nt = m.node_tree; P = nt.nodes['Principled BSDF']; L = nt.links.new
    tc = nt.nodes.new('ShaderNodeTexCoord')
    n1 = nt.nodes.new('ShaderNodeTexNoise'); n1.inputs['Scale'].default_value = nscale; n1.inputs['Detail'].default_value = 6; n1.inputs['Roughness'].default_value = .62
    n2 = nt.nodes.new('ShaderNodeTexNoise'); n2.inputs['Scale'].default_value = nscale2; n2.inputs['Detail'].default_value = 3
    L(tc.outputs['Object'], n1.inputs['Vector']); L(tc.outputs['Object'], n2.inputs['Vector'])
    r = nt.nodes.new('ShaderNodeValToRGB'); d = dark or tuple(x * (1 - mottled) for x in col)
    r.color_ramp.elements[0].position = .34; r.color_ramp.elements[0].color = (*d, 1); r.color_ramp.elements[1].position = .66; r.color_ramp.elements[1].color = (*col, 1)
    L(n2.outputs[0], r.inputs[0]); L(r.outputs[0], P.inputs['Base Color'])
    b = nt.nodes.new('ShaderNodeBump'); b.inputs['Strength'].default_value = bump; b.inputs['Distance'].default_value = .06; L(n1.outputs[0], b.inputs['Height']); L(b.outputs[0], P.inputs['Normal'])
    P.inputs['Roughness'].default_value = rough; P.inputs['Subsurface Weight'].default_value = sss; P.inputs['Subsurface Radius'].default_value = sub; P.inputs['Subsurface Scale'].default_value = scale
    P.inputs['Coat Weight'].default_value = coat; P.inputs['Coat Roughness'].default_value = .25
    return m
def area(name, loc, tgt, size, power, col=(1, 1, 1)):
    from mathutils import Vector
    l = bpy.data.lights.new(name, 'AREA'); l.size = size; l.energy = power; l.color = col; o = bpy.data.objects.new(name, l); bpy.context.scene.collection.objects.link(o)
    o.location = loc; o.rotation_euler = (Vector(tgt) - Vector(loc)).to_track_quat('-Z', 'Y').to_euler(); return o
def render(path): bpy.context.scene.render.filepath = path; bpy.ops.render.render(write_still=True)
