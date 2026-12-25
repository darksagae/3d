# Rules for every agent

**Films are built by the agents (`agents/BUILD.md`) and rendered after review (`agents/RENDER.md` is the current work order). Your agent file says which step you are at. Where those pages differ from this one, they win.**

## Staying out of each other's way

1. Work only on your own branch, `agent-N`. Never push to `main` and never edit another agent's branch.
2. Change only `films/NN/` for your own films. Do not edit `s3d/`, `heart/`, `real/`, `tts/`, `series/`, `agents/`, `README.md` or `RULES.md`. If a shared tool needs a change, copy it into your film folder and change the copy, then say so in `films/NN/STATUS.md`.
3. Before starting work: `git pull origin main` into your branch, so you have the newest tools.
4. When a film is ready, open a pull request to `main`. The main agent checks and merges it.
5. Commit after each finished scene, so nothing is lost if the chat stops.
6. This repository is public. Never add lecture PDFs, their text, or a lecturer's slides. Ask the user for the PDFs in your chat; keep them in `notes/`, which git ignores.
7. Never put a password, token or key in this repository or in a chat.

## The look

- Realistic, doctor level. No diagrams, no slides, no reading of notes.
- Copy the approved style: `s3d/hshots/` (heart), `s3d/capil.py` (blood vessel), `s3d/pilot/` (molecules and cells).
- Real anatomy or real protein structures wherever they exist. Note the source and licence in `films/NN/CREDITS.md`. Do not use a model without a clear licence.
- One continuous journey: person, organ, cell, molecule. No sudden jumps.
- Only short name labels on screen. Subtitles go in a separate .srt file.

## Who does which part

**The main agent** reads the PDFs, writes the script, builds every scene, tests it on small pictures, gets the user's approval, and pushes `films/NN/` with a `jobs.txt`. Later it adds the voice, labels, checks and final edit.

**Agents 1 to 9 only execute.** They do not write scripts, design scenes or change the look.

A film is ready for you only when `films/NN/STATUS.md` says **READY TO RENDER**. If none of your films is ready, say so in one line and stop.

## Steps for agents 1 to 9

1. `git pull origin main` into your branch. Find your first film marked READY TO RENDER.
2. `tools/render_bg.sh films/NN/jobs.txt`
3. `tools/wait.sh films/NN/jobs.txt films/NN/render` and repeat until it says OK.
4. Look at one contact sheet per scene. Check only for black, broken or missing frames. If something is wrong, write it in `STATUS.md` and stop. Do not redesign it.
5. `python3 tools/pack.py films/NN/render/SCENE films/NN/frames_packed` for each scene.
6. Set `STATUS.md` to **RENDERED**, commit, push your branch, and open a pull request to `main`.
7. Reply to the user in one short sentence.

## Files and size

- Raw frames (`render/`) and videos never go into git. Only the packed parts do, each under 45 MB.
- Every job can be continued: frames that exist are skipped, and each frame is written under a temporary name first.

## Saving tokens

Rendering costs almost no tokens. Talking, looking at pictures and checking do. All chats on one account share one limit.

1. Render only through `tools/render_bg.sh jobs.txt`. It runs in the background and restarts a crashed job by itself.
2. While waiting, run only `tools/wait.sh jobs.txt FRAMES_DIR`. It sleeps almost ten minutes and prints one line. Write nothing between checks.
3. Never print long logs, frame lists or whole files. Use `tail -3` or a count.
4. Look at one contact sheet of 6 to 8 small pictures, not single full-size frames.
5. Look again only when a scene is finished or something failed, not after every frame.
6. Test at small size (360 to 480 pixels, 6 samples) before the full render.
7. Use the ready scenes and tools before writing new ones.
8. Use one chat for one film. A long chat costs more for every message, so start a new chat for the next film.
9. Do not start helper agents inside your chat.

## Keeping a render alive

A chat's computer can stop some minutes after its last reply. So while a render is running, stay in the same turn with `tools/wait.sh`. If the computer stopped, `tools/wait.sh` starts the render again, and finished frames are skipped.

## Air and blood must never look alike
- Blood: red discs (biconcave red cells) in plasma, never plain round balls.
- Air: small pale see-through molecules that move freely and spread out (oxygen = two joined balls), with a soft drifting mist for breath in and breath out. Never the same shape, size or colour as blood cells.
