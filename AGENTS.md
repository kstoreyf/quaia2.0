# Agent instructions — quaia2.0

## Committing

**Do not `git commit` unless the user explicitly asks you to.** Make edits and
leave them uncommitted; the user commits when they're ready.

## Worktrees: isolate non-trivial work

This repo is often edited by multiple concurrent agent sessions. To avoid
agents stepping on each other's files, isolate any non-trivial task in its own
git worktree before editing.

Use the `wt` helper (it loads the required git module itself):

```bash
wt new <short-task-name>      # creates ~/quaia2.0-<short-task-name> on branch <short-task-name>
```

There is also `ocwt <short-task-name>`, which does `wt new` and then launches
an `opencode` session already inside the new worktree — the user can start a
fresh isolated session with it (name optional; defaults to `task-<timestamp>`).

Rules:

- **For a large task, pause and remind the user first.** Before creating a
  worktree yourself, tell the user this looks like a big task and suggest they
  start a fresh, fully isolated session from scratch with
  `ocwt <short-task-name>` (then exit this session). Give them the exact
  command. Do not silently proceed.
- **Create a worktree first** for any task that touches more than a one-line
  or single-file fix. Tiny typo/one-line fixes may be done directly in the
  main checkout.
- **Do all file edits under the worktree path** (`~/quaia2.0-<short-task-name>/...`),
  using absolute paths. Do not edit files under the main `~/quaia2.0` checkout
  once you have created a worktree.
- **The `data/` symlink is shared** (`data -> /scratch/...`): reading is fine,
  but do not write outputs into shared `data/` paths that another agent may
  also write. Use worktree-local or uniquely-named output paths.
- **Leave the branch in place** when done; do not merge into `main` yourself.
  Report the worktree path and branch name, and **explicitly remind the user
  to merge**, giving the command: `cd ~/quaia2.0 && git merge <short-task-name>`
  (then `wt rm <short-task-name>` to clean up).

If a worktree already exists for your task, reuse it rather than creating a
second one (`wt list` to see existing worktrees).
