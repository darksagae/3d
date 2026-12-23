RENDERED (agent 2, 412 frames)

- foam: rendered, 81 frames, OK
- art_clot: rendered, 70 frames, none black, broken or missing. **For the main agent to decide:** sudden jump between frames 54 and 56. All free red cells downstream of x = -1.9 vanish at once and the empty pink wall appears. Cause: `if f>=56:` in `scenes/art_clot.py` sets `hide_render` for them all in one step. Agent 2 did not change the scene.
- troponin: rendered, 100 frames, OK
- statin: rendered, 81 frames, OK
- lipo: rendered, 60 frames, OK
- art_plaque: rendered, 20 frames, OK
- art_clot2 (corrected, frames 46 to 138): rendered, 47 frames, OK. The jump is gone and it joins the old frame 44 smoothly.
- art_lysis2 (corrected): rendered, 70 frames, OK, no sudden jump
