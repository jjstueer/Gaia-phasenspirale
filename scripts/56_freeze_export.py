"""Public snapshot of the frozen registration commit (docs/freeze_checklist.md, registration header "Öffentlicher
Zeitstempel").

The internal repository holds private notes and every commit carries the private author email, so the public
repository gets a clean snapshot instead of the history:
  1. `git archive <ref>` minus the paths in config/public_export.json "exclude";
  2. in text files the local user name, the git user.name and the git user.email are replaced by "<user>"
     (log files and outputs contain absolute paths like C:/Users/<name>/...). Public strings (the --email noreply
     address and the GitHub handle in it) are protected first: a private string can be a substring of the public
     handle (local user "abc" inside handle "abcdef"), and blind replacing would turn the handle into "<user>def";
  3. EXPORT_MANIFEST.txt: internal commit hash and tree hash, SHA-256 of every exported file (after scrubbing), the
     number of excluded and scrubbed files (no excluded names: they would reveal what is private);
  4. a final byte scan of every exported file (text and binary) for the private strings and for excluded paths;
     any hit stops the run before git init;
  5. git init, one commit with the given author (a GitHub noreply address), annotated tag. Nothing is pushed.

Run:  py scripts/56_freeze_export.py --check [--email <noreply>]
          dry run on HEAD: counts, excluded files, scrub hits, binary hits; writes nothing
      py scripts/56_freeze_export.py --out ../Gaia-Phasenspirale-public --name "<public name>" --email <noreply>
          [--ref HEAD]   (the out folder must not exist; it must lie outside this repository)
The private strings are read at run time (USERNAME, git config), never stored in a file.
"""
import argparse
import fnmatch
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile

from _common import ROOT

CFG = json.load(open(os.path.join(ROOT, "config", "public_export.json"), encoding="utf-8"))


def git(*args, cwd=ROOT, env=None):
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, env=env).stdout


def private_strings():
    """Longest first, so 'jjsmith' is replaced before a prefix 'jjs' would leave a stub."""
    s = {os.environ.get("USERNAME", ""), git("config", "user.name").decode().strip(),
         git("config", "user.email").decode().strip()}
    s = sorted((x for x in s if len(x) >= 3), key=len, reverse=True)
    if not s:
        raise SystemExit("no private strings found (USERNAME, git user.name/email): refusing to export blind")
    return s


def public_strings(email):
    """The noreply address and its GitHub handle ('123+handle@users.noreply.github.com' -> 'handle'), longest first.
    A public string must not itself be a private string, or protecting it would export the private one."""
    if not email:
        return []
    s = {email}
    local = email.split("@", 1)[0]
    s.add(local.split("+", 1)[1] if "+" in local else local)
    s = sorted((x for x in s if len(x) >= 3), key=len, reverse=True)
    priv = {x.lower() for x in private_strings()}
    bad = [x for x in s if x.lower() in priv]
    if bad:
        raise SystemExit(f"public string equals a private string: {bad}; refusing")
    return s


def _ci_sub(text, s, repl):
    """Case-insensitive replace of `s` in `text`; repl(matched) gives the replacement."""
    low, sl = text.lower(), s.lower()
    out, i, k = [], 0, low.find(sl)
    while k >= 0:
        out.append(text[i:k] + repl(text[k:k + len(s)]))
        i = k + len(s)
        k = low.find(sl, i)
    return "".join(out) + text[i:]


def excluded(path):
    return any(fnmatch.fnmatch(path, p) for p in CFG["exclude"])


def scrub(data, strings, keep=()):
    """(new bytes, changed?) for UTF-8 text; binary returned unchanged (checked later by the byte scan).
    Occurrences of `keep` (public strings) are set aside as NUL-delimited tokens, the private strings are replaced
    case-insensitively (Windows paths: C:/Users/ABC vs abc), then the public strings are put back as they were."""
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        return data, False
    if "\x00" in text:
        return data, False                  # not plain text; the byte scan decides
    kept = []

    def park(m):
        kept.append(m)
        return f"\x00{len(kept) - 1}\x00"
    new = text
    for s in keep:
        new = _ci_sub(new, s, park)
    for s in strings:
        new = _ci_sub(new, s, lambda m: "<user>")
    for j, m in enumerate(kept):
        new = new.replace(f"\x00{j}\x00", m, 1)
    return new.encode("utf-8"), new != text


def private_hit(data, strings, keep=()):
    """True if a private string is in `data` outside the public strings (bytes, case-insensitive)."""
    d = data.lower()
    for s in keep:
        d = d.replace(s.lower().encode("utf-8"), b"\x00")
    return any(s.lower().encode("utf-8") in d for s in strings)


def build(ref, keep=()):
    strings = private_strings()
    tar = tarfile.open(fileobj=io.BytesIO(git("archive", "--format=tar", ref)))
    files, n_ex, n_scrub = {}, 0, 0
    for m in tar.getmembers():
        if not m.isfile():
            continue
        if excluded(m.name):
            n_ex += 1
            continue
        data, changed = scrub(tar.extractfile(m).read(), strings, keep)
        n_scrub += changed
        files[m.name] = data
    hits = [p for p, d in files.items() if private_hit(d, strings, keep)]
    leaked = [p for p in files if excluded(p)]
    # excluded file names must not appear in any exported text either (a link to a private note names it)
    names = [os.path.basename(m.name) for m in tar.getmembers() if m.isfile() and excluded(m.name)]
    named = sorted({p for p, d in files.items() for nm in names
                    if len(nm) > 8 and nm.encode("utf-8").lower() in d.lower()})
    return files, n_ex, n_scrub, hits, leaked, named


def manifest(ref, files, n_ex, n_scrub):
    commit = git("rev-parse", ref).decode().strip()
    tree = git("rev-parse", f"{ref}^{{tree}}").decode().strip()
    lines = ["Public snapshot of the internal project repository (scripts/56_freeze_export.py).",
             f"internal commit: {commit}", f"internal tree:   {tree}",
             f"files: {len(files)} exported, {n_ex} private files left out, {n_scrub} text files with the local "
             "user name replaced by <user>", "", "sha256  path"]
    lines += [f"{hashlib.sha256(d).hexdigest()}  {p}" for p, d in sorted(files.items())]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--ref", default="HEAD")
    ap.add_argument("--out")
    ap.add_argument("--name")
    ap.add_argument("--email")
    a = ap.parse_args()
    if git("status", "--porcelain", "--untracked-files=no").strip() and a.ref == "HEAD":
        print("note: uncommitted changes in tracked files are NOT exported (git archive uses the commit)")
    if a.email and "noreply" not in a.email:
        raise SystemExit(f"--email {a.email!r} is not a noreply address; the public commit would show it")
    files, n_ex, n_scrub, hits, leaked, named = build(a.ref, public_strings(a.email))
    print(f"{a.ref}: {len(files)} files to export, {n_ex} excluded, {n_scrub} scrubbed")
    for title, lst in (("private string still present (binary?)", hits), ("excluded path exported", leaked),
                       ("names an excluded file (dangling reference)", named)):
        for p in lst:
            print(f"  {title}: {p}")
    if hits or leaked:
        raise SystemExit("stopped: fix the hits above (exclude the file or regenerate it without the path)")
    if a.check:
        return
    if not (a.out and a.name and a.email):
        raise SystemExit("--out, --name and --email are required (or --check)")
    if "noreply" not in a.email:
        raise SystemExit(f"--email {a.email!r} is not a noreply address; the public commit would show it")
    out = os.path.abspath(a.out)
    if os.path.exists(out):
        raise SystemExit(f"{out} exists; give a new folder")
    if os.path.commonpath([out, os.path.abspath(ROOT)]) == os.path.abspath(ROOT):
        raise SystemExit(f"{out} lies inside this repository")
    files["EXPORT_MANIFEST.txt"] = manifest(a.ref, files, n_ex, n_scrub).encode("utf-8")
    for p, d in files.items():
        f = os.path.join(out, *p.split("/"))
        os.makedirs(os.path.dirname(f), exist_ok=True)
        with open(f, "wb") as fh:
            fh.write(d)
    env = {**os.environ, "GIT_AUTHOR_NAME": a.name, "GIT_AUTHOR_EMAIL": a.email,
           "GIT_COMMITTER_NAME": a.name, "GIT_COMMITTER_EMAIL": a.email}
    git("init", "-q", "-b", "main", cwd=out)
    git("config", "user.name", a.name, cwd=out)          # local to the new repo: later commits there stay public-safe
    git("config", "user.email", a.email, cwd=out)
    git("config", "core.autocrlf", "false", cwd=out)      # bytes as archived; the manifest hashes must stay valid
    git("add", "-A", cwd=out)
    msg = (f"Eingefrorene Vorab-Registrierung DR4-Phasenspirale ({CFG['tag']})\n\n"
           f"Schnappschuss des internen Commits {git('rev-parse', a.ref).decode().strip()} ohne private Notizen; "
           "Hashes in EXPORT_MANIFEST.txt.")
    git("commit", "-q", "-m", msg, cwd=out, env=env)
    git("tag", "-a", CFG["tag"], "-m", f"Vorab-Registrierung eingefroren vor DR4 (02.12.2026)", cwd=out, env=env)
    head = git("rev-parse", "HEAD", cwd=out).decode().strip()
    print(f"wrote {out}: commit {head}, tag {CFG['tag']}. Not pushed. Next: docs/freeze_checklist.md step 'Push'.")


if __name__ == "__main__":
    sys.exit(main())
