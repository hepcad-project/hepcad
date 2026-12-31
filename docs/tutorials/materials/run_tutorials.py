#!/usr/bin/env python3

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Runs the commands of the material tutorials and checks the output each page shows.

A ```bash block is run, in a work folder of its page, with HEPCAD set to this clone and its converter on PATH. A
```bash block marked "runtime" needs ROOT and the HEPCad library, and "exit=N" or "exit=fail" says how it must end.
A ```text block is the output of the command block just before it. Each of its lines must be a whole line of that
output, with white space collapsed and blank lines left out; a line that ends in "..." need only start the output
line. Lines that follow each other must follow each other in the output, unless a line "..." stands between them.
Pages hold no other fenced blocks.

Usage: run_tutorials.py --work <new folder> [--convert-env FILE] [--runtime-env FILE] [--only convert] [--jobs N]
       [page ...]
The env files are sourced before the blocks of their kind; without them the blocks run in this environment. Without
pages, every numbered page of this folder and mistakes.md run, N pages at a time. Exits 0 when every block passes.
"""

import argparse
import concurrent.futures
import os
import re
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
FENCE = re.compile(r"^```(\S*)(.*)$")
TIMEOUT = 1800  # s, for one block


class PageError(Exception):
    pass


class Block:
    def __init__(self, page, line, words, text):
        self.page, self.line, self.text = page, line, text
        self.runtime, self.exit = False, "0"
        for word in words:
            if word == "runtime":
                self.runtime = True
            elif re.fullmatch(r"exit=(\d+|fail)", word):
                self.exit = word[5:]
            else:
                raise PageError(f"{os.path.basename(page)}:{line}: unknown word {word!r} after ```bash")
        self.expected = None  # the text block that follows


def pages():
    names = sorted(n for n in os.listdir(HERE) if re.match(r"\d+-.*\.md$", n))
    return [os.path.join(HERE, n) for n in names + ["mistakes.md"]]


def blocks(page):
    """The command blocks of a page, each with the text block that comes just after it."""
    out, language, words, start, lines, previous = [], None, None, 0, [], None
    where = os.path.basename(page)
    with open(page, encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            match = FENCE.match(line.rstrip("\n"))
            if language is None and match:
                language, words, start, lines = match.group(1), match.group(2).split(), number, []
                if language not in ("bash", "text"):
                    raise PageError(f"{where}:{start}: a ```{language} block; pages hold only bash and text blocks")
            elif language is not None and line.rstrip("\n") == "```":
                if language == "bash":
                    out.append(Block(page, start, words, "".join(lines)))
                elif previous != "bash":
                    raise PageError(f"{where}:{start}: a text block with no command block just before it")
                elif not "".join(lines).strip():
                    raise PageError(f"{where}:{start}: an empty text block")
                else:
                    out[-1].expected = "".join(lines)
                language, previous = None, language
            elif language is not None:
                lines.append(line)
    if language is not None:
        raise PageError(f"{where}:{start}: a block that is never closed")
    return out


def squash(text):
    return " ".join(text.split())


def missing(expected, output):
    """The first expected line that is not where the page shows it in the output, or None."""
    lines = [squash(line) for line in output.splitlines() if line.strip()]
    at, free = 0, True  # free: the next line may come anywhere after the last one matched

    def matches(want, line):
        return line.startswith(want[:-3].rstrip()) if want.endswith("...") else line == want

    for want in (squash(line) for line in expected.splitlines()):
        if not want:
            continue
        if want == "...":
            free = True
            continue
        if free:
            while at < len(lines) and not matches(want, lines[at]):
                at += 1
        if at == len(lines) or not matches(want, lines[at]):
            return want
        at, free = at + 1, False
    return None


def run(block, work, env_file):
    script = ""
    if env_file:
        script += (f"source {shlex.quote(env_file)} >/dev/null || "
                   f"{{ echo 'run_tutorials: sourcing {env_file} failed'; exit 99; }}\n")
    # after the env file, so that it cannot point HEPCAD at another clone
    script += f"export HEPCAD={shlex.quote(REPO)} PYTHONUNBUFFERED=1 PATH={shlex.quote(os.path.join(REPO, 'converter'))}:$PATH\n"
    script += f"set -eo pipefail\ncd {shlex.quote(work)}\n" + block.text
    try:
        result = subprocess.run(["bash", "--noprofile", "--norc", "-c", script], stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired as expired:
        output = expired.stdout.decode(errors="replace") if isinstance(expired.stdout, bytes) else expired.stdout or ""
        return [f"did not end within {TIMEOUT} s"], output
    problems = []
    if block.exit == "fail" and result.returncode == 0:
        problems.append("ends with exit 0, where the page expects a failure")
    elif block.exit != "fail" and result.returncode != int(block.exit):
        problems.append(f"ends with exit {result.returncode}, where the page expects {block.exit}")
    if block.expected is not None:
        lost = missing(block.expected, result.stdout)
        if lost is not None:
            problems.append(f"the output lacks, where the page shows it: {lost}")
    return problems, result.stdout


def run_page(page, args):
    """Runs one page; gives its report lines and how many blocks failed."""
    work = os.path.join(os.path.abspath(args.work), os.path.splitext(os.path.basename(page))[0])
    os.makedirs(work)
    report, failures = [], 0
    for block in blocks(page):
        where = f"{os.path.basename(page)}:{block.line}"
        if block.runtime and args.only == "convert":
            report.append(f"skip {where} (runtime)")
            continue
        problems, output = run(block, work, args.runtime_env if block.runtime else args.convert_env)
        with open(os.path.join(work, f"block-{block.line}.log"), "w", encoding="utf-8") as handle:
            handle.write(output)
        report.append(f"{'FAIL' if problems else 'ok  '} {where}" + "".join(f"\n     {p}" for p in problems))
        failures += bool(problems)
    return report, failures


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("pages", nargs="*")
    ap.add_argument("--work", required=True, help="a new folder; each page gets a folder in it")
    ap.add_argument("--convert-env", help="a file to source before each block that runs the converter")
    ap.add_argument("--runtime-env", help="a file to source before each block marked runtime")
    ap.add_argument("--only", choices=["convert"], help="convert: skip the blocks marked runtime")
    ap.add_argument("--jobs", type=int, default=1, help="pages run at a time (default 1)")
    args = ap.parse_args(argv)
    if os.path.exists(args.work):
        ap.error(f"{args.work} exists; give a new folder")
    chosen = args.pages or pages()
    try:
        for page in chosen:
            blocks(page)
    except PageError as error:
        print(f"run_tutorials: {error}")
        return 2
    failures = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        for report, failed in pool.map(lambda page: run_page(page, args), chosen):
            print("\n".join(report), flush=True)
            failures += failed
    print(f"{failures} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
