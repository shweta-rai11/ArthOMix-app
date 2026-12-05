#!/usr/bin/env python3
"""Re-check that every bundled file in data/preloaded/ is byte-identical to its recorded source.

Usage (from the ArthOMix/ app folder):
    python3 reproduce/provenance/verify_provenance.py --repos DIR [--dropbox DIR]

--repos   folder holding clones of the analysis repositories (METHYLOMICS, MULTIOMICS,
          TRANSCRIPTOMICS, Research_Q2_TRANSCRIPTOMICS_sexstratified), each a git clone.
          Large files may be Git LFS pointers; they are compared by their LFS sha256.
--dropbox the Dropbox root that holds THESIS_SWETA_28_MAY/ (for the Dropbox-sourced rows).

Reads provenance.csv next to this script. Exit code 1 if any recorded match fails.
"""
import argparse, csv, hashlib, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
APP = os.path.abspath(os.path.join(HERE, "..", ".."))

def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()

def sha256_git(repo, commit, path):
    raw = subprocess.run(["git", "-C", repo, "show", f"{commit}:{path}"], capture_output=True).stdout
    m = re.match(rb"version https://git-lfs\S*\noid sha256:([0-9a-f]{64})", raw)
    return m.group(1).decode() if m else hashlib.sha256(raw).hexdigest()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repos", required=True)
    ap.add_argument("--dropbox")
    a = ap.parse_args()
    ok = bad = skipped = 0
    for r in csv.DictReader(open(os.path.join(HERE, "provenance.csv"))):
        if not r["source"] or r["status"] != "byte-identical":
            skipped += 1   # derived rows are documented transformations; unverified rows have no checked source
            continue
        mine = sha256_file(os.path.join(APP, r["app_file"]))
        if mine != r["sha256"]:
            print("CHANGED SINCE RECORDING", r["app_file"]); bad += 1; continue
        if r["source"] == "Dropbox":
            if not a.dropbox: skipped += 1; continue
            theirs = sha256_file(os.path.join(a.dropbox, r["source_path"]))
        else:
            theirs = sha256_git(os.path.join(a.repos, r["source"]), r["commit"], r["source_path"])
        if theirs == mine: ok += 1
        else: print("MISMATCH", r["app_file"], "<-", r["source"], r["commit"], r["source_path"]); bad += 1
    print(f"identical: {ok}  mismatched: {bad}  not checked (derived, unverified, or Dropbox without --dropbox): {skipped}")
    sys.exit(1 if bad else 0)

if __name__ == "__main__":
    main()
