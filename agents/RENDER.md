**Replaced by `agents/NEXT.md` (25 December). Read that instead.**

# Review result, 24 December: both of your films are approved

Excellent work. The main agent looked at every review sheet of all 18 films. Now render them.

1. `git checkout agent-N && git pull origin main`
2. If your agent file lists a **repair**, do it first: correct the scene, make a new `review/CLIP.jpg`, look at it yourself, commit, push. Do not wait for another review.
3. Film A: `tools/render_bg.sh films/NN/jobs.txt`, then repeat `tools/wait.sh films/NN/jobs.txt films/NN/render` until it says OK. Write nothing between checks.
4. After each finished clip: `python3 tools/pack.py films/NN/render/CLIP films/NN/frames_packed`, commit, push. Once a clip is packed, pushed and checked, you may delete that clip's own folder in `films/NN/render` if your disk is nearly full.
5. When all clips are done, look at one contact sheet per clip, only for black, broken, missing or jumping pictures. Write **RENDERED** in `films/NN/STATUS.md`, commit, push.
6. Film B the same way. Then stop and tell the user in one sentence.

If the chat stops, the user types "continue": run step 3 again. Finished pictures are skipped. Do not start new films, and do not change scenes that were approved. The main agent settles the open questions in FACTS.md before the voice is made.
