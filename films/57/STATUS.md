RENDERED

Agent 8: 728 of 728 pictures, 11 scenes, packed in `frames_packed/`. None black, broken or missing. No scene was changed.

For the main agent to decide (scene design, not a render fault), both in `scenes/clot.py`:
- `arrive`: all blood cells vanish at once between frames 20 and 22 (the `f>20` switch in `stop`).
- `pull`: the cells left of the clot vanish at once between frames 90 and 92 (the `f<92` switch in `stop`).

Voice, labels and final edit: main agent.
