**Old. The current order is `agents/NOW.md`.**

**Replaced by `agents/LIGHT.md`. Only the table of films below is still valid.**

# Work order, 25 December: render two films and build two more

You do both at the same time. Rendering needs the computer; writing needs you.

| Agent | Render now (approved) | Build C | Build D |
|---|---|---|---|
| 1 | 3, then 4 | 5 Valves, heart muscle and the sac | 6 When rhythm breaks |
| 2 | 9, then 16 | 11 The journey of iron | 13 Sickle cell and the cells that burst |
| 3 | 23, then 24 | 21 Life and death of a cell | 27 Enzymes, broken genes and repair |
| 4 | 29, then 30 | 32 A new kidney | 31 Skin and hair under attack |
| 5 | 34, then 38 | 37 The failing kidney | 40 The long war with TB |
| 6 | 46, then 43 | 45 The liver, bile and blood proteins | 41 The swallow |
| 7 | 50, then 48 | 51 The cycle, the egg and the sperm | 62 Syphilis: the great pretender |
| 8 | 53, then 56 | 59 Infection reaches the brain | 55 Pain and how to stop it |
| 9 | 64, then 67 | 70 Worms from water | 68 Fevers from animals and mosquitoes |

The story of each film is in your `agents/agent-N.md`.

## 1. Start the render first

1. `git checkout agent-N && git pull origin main`
2. If your agent file lists a **repair** for the first film, do it now: correct the scene, make a new `review/CLIP.jpg`, look at it, commit, push. A repair for the second film can wait until the first film is rendering.
3. `tools/render_bg.sh films/NN/jobs.txt`. It runs in the background. **Check that pictures really appear** in `films/NN/render` before you go on.

## 2. While it renders, build film C

Follow `agents/BUILD.md`, with these changes:

- First do the work that needs no computer power: script, fact check, POINTERS plan. Do it for C, then for D.
- Then the scenes. Run one small test at a time, because the render uses the same processor.
- 6 to 10 minutes per film, 24 to 36 blocks. If the subject is too big, choose the part a doctor needs most and write what you left out in STATUS.md.
- Do not repeat what an earlier film explains. Look at the scripts in `films/` first.
- When C and D are finished, write **READY FOR REVIEW** in their STATUS.md. Do not render them.

## 3. Every time you finish a step, look after the render

- `tail -3` of the render log and a count of pictures is enough.
- For each finished clip: `python3 tools/pack.py films/NN/render/CLIP films/NN/frames_packed`, commit, push.
- If the render stopped, start step 1.3 again. Finished pictures are skipped.
- When the first film is complete, look at one contact sheet per clip for black, broken, missing or jumping pictures, write **RENDERED** in its STATUS.md, push, and start the second film.

## 4. If the building is done and the render is not

Repeat `tools/wait.sh films/NN/jobs.txt films/NN/render` and write nothing between checks, so that no usage is wasted.

## Safety

Commit and push after every step. If the chat stops, the user types "continue": run `git log -3`, `git status`, check the render, and go on. No helper agents. No files outside your own film folders. No lecture PDFs or their text in git.
