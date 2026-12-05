#!/usr/bin/env python3
"""Keep only docs-referenced plots in git.

Source of truth = the .html files in docs/. Any plots/<name>.png referenced by
one of them is "in use". Orphan .png files (on disk but not referenced) are moved
into docs/plots/plots_unused/ (gitignored) so they stay on disk and out of the
gallery, but never enter git. .txt metric files are always kept.

Subcommands:
  list  (default) report orphans, referenced-but-missing, and what would be staged
  move  move orphan .png into docs/plots/plots_unused/
  add   git-add only referenced .png + all .txt (never orphans)
"""
import argparse
import os
import re
import shutil
import subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
PLOTS = os.path.join(DOCS, "plots")
UNUSED = os.path.join(PLOTS, "plots_unused")


def referenced():
    pat = re.compile(r'plots/([\w.\-]+\.(?:png|txt))')
    refs = set()
    for fn in os.listdir(DOCS):
        if fn.endswith(".html"):
            with open(os.path.join(DOCS, fn)) as f:
                html = re.sub(r'<!--.*?-->', '', f.read(), flags=re.DOTALL)
            refs.update(pat.findall(html))
    return refs


def on_disk():
    return {n for n in os.listdir(PLOTS)
            if n.lower().endswith((".png", ".txt"))}


def git(*args):
    subprocess.check_call(["git", *args], cwd=ROOT)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cmd", nargs="?", default="list",
                    choices=["list", "move", "add"])
    args = ap.parse_args()

    refs = referenced()
    disk = on_disk()
    orphans = sorted(n for n in disk if n not in refs and n.endswith(".png"))
    txt = sorted(n for n in disk if n.endswith(".txt"))
    missing = sorted(r for r in refs if r not in disk)

    if args.cmd == "list":
        print(f"referenced: {len(refs)}  on disk: {len(disk)}")
        print(f"\norphan .png (to move into plots_unused/): {len(orphans)}")
        for n in orphans:
            print(f"  {n}")
        print(f"\n.txt (always tracked): {len(txt)}")
        for n in txt:
            print(f"  {n}")
        print(f"\nreferenced but MISSING: {len(missing)}")
        for n in missing:
            print(f"  {n}")
        return

    if args.cmd == "move":
        if not orphans:
            print("no orphan .png to move")
            return
        os.makedirs(UNUSED, exist_ok=True)
        for n in orphans:
            shutil.move(os.path.join(PLOTS, n), os.path.join(UNUSED, n))
        print(f"moved {len(orphans)} orphan .png into plots_unused/")
        return

    if args.cmd == "add":
        files = [os.path.join("docs/plots", n) for n in (refs | set(txt))
                 if n in disk]
        if not files:
            print("nothing to add")
            return
        git("add", "--", *files)
        print(f"staged {len(files)} files (referenced .png + all .txt)")
        return


if __name__ == "__main__":
    main()
