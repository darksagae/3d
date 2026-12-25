# Build your own film (from 24 December)

You now write and build your next two films yourself. The main agent reviews them before any full render, then adds the voice, labels and final edit. This replaces "agents only execute" in RULES.md. Every other rule there still holds.

| Agent | Film A | Film B |
|---|---|---|
| 1 | 3 The failing heart | 4 High blood pressure |
| 2 | 9 Where blood is born | 16 How bleeding stops |
| 3 | 23 How a wound heals | 24 One cell becomes cancer |
| 4 | 29 The immune army | 30 When defence attacks |
| 5 | 34 One nephron, one drop of urine | 38 Asthma and failing breath |
| 6 | 46 Hepatitis to cirrhosis to cancer | 43 How food becomes you |
| 7 | 50 Sugar, insulin and body fat | 48 The thyroid |
| 8 | 53 How nerves talk | 56 The electrical storm |
| 9 | 64 Leprosy | 67 Rabies and polio: riding the nerves |

The story of each film is in your `agents/agent-N.md`.

## Steps, for film A and then film B

1. `git checkout agent-N && git pull origin main`. If `python3 -c "import bpy"` fails, run `setup.sh`.
2. Learn the method from finished work: `films/42` (script.py, scenes, lib.py, jobs.txt, edit.py), one more finished film near your topic (02, 22, 33, 39, 49, 57, 69), and all of `tools/bio.py`, the shared kit.
3. **Script**, `films/NN/script.py`, same format as film 42. Length: the planned minutes in `agents/NOW.md` or your agent file, 4 to 30; the story decides. Two voices, F and M. Commit.
4. **Fact check.** Go through every sentence. Check numbers, drug choices and doses against current guidelines or a standard textbook, by web search where possible. Write `films/NN/FACTS.md`: each claim that could be wrong, its source, and anything you are unsure of. Never invent a source. If the user attached lecture PDFs, cover their main points, but never copy their text or put them in git. Commit.
5. **Scenes**, `films/NN/scenes/*.py`, as many clips as the story needs (about one per minute), 120 to 240 frames each. Test with `tools/test.sh NN "scene 0,40,80,120"`, look at `/tmp/m.jpg`, correct, test again. Commit and push after each scene.
6. **Review sheet.** For each clip save one contact sheet of 6 to 8 small pictures as `films/NN/review/CLIP.jpg`, under 400 KB each.
7. `films/NN/jobs.txt` in the format of film 42 (step 2, `film` settings), `CREDITS.md`, and `films/NN/POINTERS.md`: for each clip, which part each label should name and where that part is in the picture.
8. Write **READY FOR REVIEW** in `films/NN/STATUS.md`, commit, push. **Do not start the full render.** Go straight on to film B without waiting.
9. After film B, stop and tell the user in one sentence.

## The script

- Sounds like a doctor telling a true story. Begins with a person or a question, never "in this video".
- Short spoken sentences. Doctor level: mechanism, signs, tests, treatment, danger signs.
- Words exactly as they must be spoken: "C five a", "vitamin B twelve", "thirty minutes".
- Every sentence needs a picture that shows it. If no scene can show it, add a scene or cut the sentence.
- Uganda matters: where local disease patterns or treatment differ, say so, with a source.

## The pictures: faults we already had, do not repeat them

- The picture must never contradict the voice (a splinter still there when "the splinter is out").
- Correct anatomy: left and right, front and back, order of layers, which vessel goes where. Use the real models in `organs/` and `heart/` whenever the organ is there.
- Blood is red biconcave discs, never balls. Air is small clear joined molecules. They never look alike.
- Nothing appears, vanishes or jumps between two frames. Blood that stops must slow down and pile up.
- Loops must close: the last frame leads into the first.
- Keep the important part between 12 % and 75 % of the picture height. The captions sit below that.
- No text, arrows or labels inside a scene.
- Only your own shapes, `organs/`, `heart/`, or models with a clear free licence, named in CREDITS.md.

## Work safely when the usage limit comes

Commit and push after every script, fact check and scene. If the chat stops at a limit, nothing is lost; when the user types "continue", run `git log -3` and `git status`, and go on from there. Do not start helper agents. Do not edit files outside your own film folders.
