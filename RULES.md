# Rules for every agent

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

## Steps for one film

1. Read every PDF listed for the film, line by line. Write each fact in `films/NN/checklist.md`.
2. Write the script in `films/NN/say.py` (plain English, one patient or one traveller).
3. Build the scenes. Render test pictures at small size.
4. **STOP. Show the test pictures and wait for approval.** No long render before that.
5. Render. Loops (such as a heartbeat) are rendered once and reused.
6. Make the voice and edit. Copy `real/hf/tts.py` and `real/hf/comp.py` as the starting point.
7. Check, then write the results in `films/NN/STATUS.md`:
   - every checklist fact is in the film
   - every pointer lands on its part in every frame (`real/anch.py` shows how)
   - every medical word has the right sounds (piper `phonemize`)
   - no label touches the edge, and no text is cut off
   - picture and sound have the same length

## Files and size

- Rendered frames and videos never go into git. GitHub refuses files over 100 MB.
- Finished videos are uploaded to a GitHub release named `film-NN` if your chat can do that. Otherwise send them to the user in your chat.
- Render in resumable steps: skip frames that already exist, and write to a temporary name first.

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
