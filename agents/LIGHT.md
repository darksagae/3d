**Old. The current order is `agents/NOW.md`.**

**Finished. The current order is `agents/RENDER.md`.**

# Light work order, 25 December: least usage, same quality

This replaces `agents/NEXT.md`. Quality stays: the picture must match the voice, the anatomy must be right, the facts must have sources. What goes away is everything that costs usage without making the film better.

## What to do now

1. `git checkout agent-N && git pull origin main`, then `git status` and `git log -3 --oneline`. Commit and push anything unfinished that you find.
2. **Do not start or restart any full render, and do not wait for one.** If a render is still running, leave it alone. Pack and push the clips that are already complete, once.
3. Do the **repair** in your agent file, if there is one and it is not done yet.
4. Finish films C and D, only the parts still missing. The table is in `agents/NEXT.md`. Do not rewrite scripts, facts or scenes that are already pushed.
5. Write **READY FOR REVIEW** in STATUS.md, push, and stop with one sentence. No other films. The main agent arranges the rendering.

## How to work with little usage

- One scene: write it, test once with 4 pictures on one small sheet, correct everything you see in one go, test once more. A third test only if something is truly wrong.
- Look at one small sheet per test, never at single full-size pictures.
- Put several commands into one call: edit, test, commit, push.
- Never print whole files, long logs or lists of pictures. Use `tail -3` and `grep`.
- Do not read a file again that you have already read, and read only the finished film scripts you really need.
- Web search only for facts that are not in FACTS.md yet and that could harm someone if wrong: drugs, doses, danger signs.
- No helper agents. No progress messages. No long summaries at the end.
- Never sit and wait. If nothing is left except waiting, stop.
