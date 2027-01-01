#!/usr/bin/env python3
"""Sync the issue tables of docs/MODERNIZATION.md with GitHub.

usage: make_issues.py issues  [--dry-run]   create missing issues, link IDs in the log
       make_issues.py migrate [--dry-run]   one time: milestones and Priority for the open issues
       make_issues.py relations [--dry-run] [--all]   set parent/sub-issue and blocked-by links

Needs the GitHub CLI (`gh`), logged in with the `repo` scope, and
~/.claude/bin/rh-issue-fields (Priority and milestones).

GitHub is the source of truth for what an issue is: its milestone (where the
work belongs: "3.1: ray mode and library", "Upstream bugs and input validation",
"Physics and numerics", "RH 1.5D", "Memory for 3-D", "Speed", "Docs and
licence", "Wishlist") and its Priority (the organization's issue field: Urgent,
High, Medium, Low). make_log_page.py --sync-md makes the severity cells of the
log follow Priority. There are no step, severity or project-board items any
more.

issues: every row of a table in section 3 whose first cell is an ID such as
B-1 or N-10 becomes one issue titled "[ID] <text>", with labels for area and
whether the problem also exists upstream. Issues that already exist (matched
by the "[ID]" title prefix) are left alone, so the command can be re-run after
new rows are added. A new issue gets its milestone from the MILESTONE table
below (an ID in none: a warning, and the issue is created without one) and its
Priority from the severity cell of the row (high, medium or low; any other
value leaves Priority unset). The ID cells in the log are then turned into
links to their issues. MILESTONE is used only when an issue is created: after
that the milestone lives on GitHub. Add the ID of a new row to it first.

migrate: the one-time switch (2026-12-18). Creates the missing milestones; for
every open issue of the log sets the milestone from MILESTONE if it has none
(a different one is left and reported), sets Priority from the severity cell
if Priority is unset (a different value is left and reported), and removes the
labels sev:*, step-*, library and wishlist. One line per action, then a
summary. --dry-run prints the actions without making them.

relations: GitHub's issue relationships (parent / sub-issue, blocked by),
taken from phrases in the log rows. Only explicit ID-to-ID dependencies count;
"see X", "as in X", "split from X" and plain mentions do not. The rules
(ROW = the row of the ID in question, X, Y other IDs with an issue):
  blocked-by  "Needs X", "Needs X and Y", "Needs X, Y and Z"   ROW blocked by X, Y, Z
              "After X" at a sentence start, also "After the ... (X)"  ROW blocked by X
              "after X and before Y"                           ROW blocked by X, Y blocked by ROW
  parent      a row text starting "X step N"                   X is the parent of ROW
              "Part of X" at a sentence start or after "; "    X is the parent of ROW
  uncertain   ", before X" (ROW would block X), "Builds on X", "After X to Y"
              (a range) and "Errors that return, part N" (parent Q-51): listed,
              never applied; judge by hand.
A pair is dropped when either side has no issue, or when both issues are closed
(unless --all). GitHub allows one parent per issue: the first rule wins. The
existing relationships are read with `gh issue view --json parent,blockedBy`,
so a rerun does nothing for links that exist. --dry-run prints the gh commands.
"""
import json
import os
import re
import subprocess
import sys
import time

REPO = "NCAR/RH"
FIELDS = os.path.expanduser("~/.claude/bin/rh-issue-fields")
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "MODERNIZATION.md")
LOG_URL = f"https://github.com/{REPO}/blob/modernize/docs/MODERNIZATION.md"

AREA = {"B": "bug", "N": "numerics", "P": "speed", "M": "memory",
        "T": "threading", "Q": "quality", "F": "feature", "S": "solver"}
AREA_COLOR = {"bug": "b60205", "numerics": "5319e7", "speed": "0e8a16",
              "memory": "1d76db", "threading": "fbca04", "quality": "c5def5",
              "feature": "a2eeef", "solver": "8a2be2"}
PRIORITY = ("high", "medium", "low")   # severity cells that set the Priority field
OLD_LABELS = re.compile(r"sev:.*|step-.*|library|wishlist")

# Milestone of every open issue, from the review of 2026-12-18. Used only when
# an issue is created (and by `migrate`); the milestone then lives on GitHub.
# Add the ID of a new row here before running `issues`.
MILESTONE_DESC = {
    "3.1: ray mode and library": "Release 3.1: the ray mode (solveray) and the library track (chrysalis).",
    "Upstream bugs and input validation": "Bugs also present upstream, and input that must be checked or refused.",
    "Physics and numerics": "Physics and numerics problems of the solvers, opacities, atoms and interpolation.",
    "RH 1.5D": "What the RH 1.5D column mode (a cube of atmospheres, one solver per thread) needs.",
    "Memory for 3-D": "Memory use of 3-D runs and of the data kept per wavelength.",
    "Speed": "Performance work: threading, scheduling, vectorization.",
    "Docs and licence": "Documentation, licence and housekeeping of the repository.",
    "Wishlist": "Not planned: ideas and features that wait for a user or a reason.",
}
MILESTONE = {
    '3.1: ray mode and library': (
        'B-102 B-112 B-159 B-160 B-161 B-162 B-163 B-164 Q-160 Q-166 Q-167 F-24 Q-161 Q-162 Q-163 Q-164 Q-165 Q-168 Q-169 Q-170 B-151 B-152 B-154 B-156 Q-145 Q-140 Q-141 Q-142 Q-143 Q-144 Q-146 Q-147 Q-148 Q-149 Q-153 Q-154 Q-155 Q-156 Q-157 B-113 B-120 B-121 B-122 N-78 Q-151 Q-152 Q-133 Q-134 Q-6 Q-9'
    ).split(),
    'Docs and licence': (
        'Q-135 Q-136 Q-137 Q-138 Q-139 Q-150 Q-158 Q-159 Q-19 Q-30'
    ).split(),
    'Memory for 3-D': (
        'B-10 M-1 M-10 M-2 M-3 M-4 M-5 M-6 M-7 M-8 M-9 S-15'
    ).split(),
    'Physics and numerics': (
        'B-128 B-140 B-157 B-158 N-91 N-92 N-93 N-94 N-95 B-98 N-88 N-89 N-90 S-16 N-69 N-70 N-71 N-72 N-73 N-74 N-75 N-76 N-77 N-85 N-86 N-87'
    ).split(),
    'RH 1.5D': (
        'N-79 N-80 N-81 N-82 N-83 N-84 Q-104 Q-105 Q-106 Q-108 Q-171 Q-172 Q-173'
    ).split(),
    'Speed': (
        'P-1 P-10 P-15 P-2 P-20 P-3 P-4 P-5 P-6'
    ).split(),
    'Upstream bugs and input validation': (
        'B-155 B-101 B-115 B-116 B-118 B-123 B-132 B-133 B-134 B-135 B-137 B-138 B-139 B-82 B-83 '
        'B-87 B-89 B-91 B-96 B-153'
    ).split(),
    'Wishlist': (
        'B-58 F-1 F-10 F-11 F-12 F-13 F-14 F-15 F-16 F-17 F-18 F-19 F-2 F-20 F-21 F-22 F-23 '
        'F-25 F-26 F-27 F-28 F-29 F-30 F-31 F-32 F-33 F-34 F-35 F-3 F-4 F-6 F-7 F-8 F-9 N-12 N-14 N-15 N-26 N-30 N-46 N-52 '
        'N-57 N-58 N-59 N-60 N-63 N-64 N-67 N-68 N-9 P-11 Q-96 S-6 S-7 S-8 S-9'
    ).split(),
}
MILESTONE_OF = {i: m for m, ids in MILESTONE.items() for i in ids}


# Problems introduced by the uncommitted threading work, not present upstream,
# or not reachable there (B-39: upstream aborts on the second Background call, B-1;
# N-33: triggered by B-40, which upstream does not have; Q-21: the test
# harness exists only here; N-36: ne in the state, S-2b, exists only here;
# B-46: the G solvers exist only here; B-47: run_stress.sh exists only here;
# Q-23: CI exists only here; Q-28: the e2e tests exist only here; P-19: the
# exponential fallback came with B-55; N-42: prdhBracket came with P-12/P-17;
# Q-31: the e2e tests exist only here; Q-32: the test drivers exist only here;
# B-68: the negative-opacity detector, N-40, exists only here; N-56: the
# float PRD weights came with P-8/P-14; Q-35: upstream still uses spline.c;
# N-65: ERROR_LIMIT (N-3) and bgscatter.c (N-51) exist only here; N-66: as N-65;
# Q-36, Q-37: CI exists only here; Q-38, Q-39, Q-41, Q-43: decisions of the
# library track; Q-70 to Q-79: the phase 5 steps; B-124: the Jgas row buffer is
# this fork's; B-126: the error record and its assert; Q-83: the model's
# immutability is a rule of the library design; Q-85 to Q-94: the phase 6 steps;
# B-141: the CMake build is this fork's; B-142: a test of the column mode)
NOT_UPSTREAM = {"Q-171", "Q-172", "Q-173", "M-10", "B-160", "B-163", "B-164", "B-161", "B-162", "Q-166", "Q-167", "Q-161", "Q-162", "Q-163", "Q-164", "Q-165", "Q-168", "Q-169", "Q-170", "N-91", "N-92", "N-93", "N-94", "N-95", "Q-159", "Q-160", "B-159", "Q-158", "N-87", "Q-153", "Q-154", "Q-155", "Q-156", "Q-157", "B-154", "B-156", "M-3", "M-9", "P-5", "Q-2", "Q-12", "B-39", "N-33", "Q-21", "Q-22",
                "N-36", "B-46", "B-47", "Q-23", "Q-28", "P-19", "N-42", "Q-31", "Q-32",
                "Q-33", "N-49", "Q-34", "B-68",
                "N-56", "Q-35", "N-63", "N-65", "N-66", "Q-36", "Q-37",
                "Q-38", "Q-39", "Q-41", "Q-81", "Q-82", "Q-43", "Q-70", "Q-71", "Q-72", "Q-73", "Q-74",
                "Q-75", "Q-76", "Q-77", "Q-78", "Q-79", "B-124", "B-126", "Q-83",
                "Q-85", "Q-86", "Q-87", "Q-88", "Q-89", "Q-90", "Q-91", "Q-92", "Q-93", "Q-94", "Q-95", "B-127", "Q-96", "Q-97", "Q-98", "Q-99", "Q-100", "Q-101", "Q-102", "Q-103", "Q-104", "Q-105", "Q-106", "Q-107", "Q-108", "Q-109", "Q-110", "N-79", "N-81", "N-82", "N-83", "N-84", "B-141", "B-142", "B-144", "Q-111", "Q-112", "Q-113", "Q-114", "Q-115", "Q-116", "Q-117", "Q-118", "Q-119", "Q-120", "Q-121", "Q-122", "Q-123", "Q-124", "Q-125", "Q-126", "F-24", "F-25", "B-146", "B-147", "Q-127", "B-148", "B-149", "B-150", "Q-128", "Q-129", "Q-130", "Q-131", "Q-132", "Q-133", "Q-134", "F-26", "F-27", "F-28", "Q-135", "Q-136", "B-151", "Q-137", "Q-138", "Q-139", "Q-140", "Q-141", "Q-142", "Q-143", "Q-144", "Q-145", "Q-146", "Q-147", "Q-148", "Q-149", "Q-150", "Q-151", "Q-152", "B-152"}


def gh(*args, json_out=False, check=True):
    r = subprocess.run(["gh", *args], capture_output=True, text=True)
    if check and r.returncode != 0:
        sys.exit(f"gh {' '.join(args)}\n{r.stderr}")
    return json.loads(r.stdout) if json_out else r.stdout.strip()


def plain(md):
    """Markdown cell -> plain text for titles."""
    md = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", md)
    return md.replace("**", "").replace("`", "").strip()


def parse_rows():
    """Yield dicts {ID, Sev, ..., _section, _line} for every issue row."""
    lines = open(LOG).read().split("\n")
    section, header = None, None
    for n, line in enumerate(lines):
        if line.startswith("### "):
            section, header = line[4:].strip(), None
        if not line.startswith("|"):
            header = None if not line.strip() else header
            continue
        # Split at the pipes that are not escaped (\| inside a cell)
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]
        if cells[0] == "ID":
            header = cells
            continue
        # Only issue tables (they have a Status column); cross-reference
        # tables such as the list of upstream bugs repeat IDs
        if header is None or "Status" not in header or set(cells[0]) <= set("-: "):
            continue
        m = re.match(r"\[?([BNPMTQFS]-\d+)\]?", cells[0])
        if not m:
            continue
        row = dict(zip(header, cells))
        row.update(ID=m.group(1), _section=section, _line=n)
        yield row


def title_of(row):
    text = plain(row.get("Issue") or row.get("Item") or "")
    first = re.split(r"(?<=[a-z0-9)]):\s|;\s", text)[0]    # first clause
    if len(first) >= 30 and first.count("(") == first.count(")"):
        text = first
    if re.search(r"\d", row.get("3-D size", "")):
        text += f": {plain(row['3-D size'])} in a 256²×200 3-D run"
    if len(text) > 90:
        text = text[:87].rsplit(" ", 1)[0] + "…"
    return f"[{row['ID']}] {text}"


def labels_of(row):
    out = [AREA[row["ID"][0]]]
    if row["ID"] not in NOT_UPSTREAM and not row["ID"].startswith(("F-", "S-")):
        out.append("upstream")
    return out


def body_of(row):
    skip = {"ID", "Status", "_section", "_line"}
    fields = "\n".join(f"**{k}:** {v}" for k, v in row.items()
                       if k not in skip and v and v != "—")
    return (f"From the modernization log, section *{row['_section']}*.\n\n"
            f"{fields}\n\n"
            f"Full context, baseline results and reproducer cases: {LOG_URL}\n")


def existing_issues():
    found = {}
    for it in gh("issue", "list", "-R", REPO, "--state", "all", "--limit", "1000",
                 "--json", "number,title", json_out=True):
        m = re.match(r"\[([BNPMTQFS]-\d+)\]", it["title"])
        if m:
            found[m.group(1)] = it["number"]
    return found


def ensure_labels(dry):
    have = {l["name"] for l in gh("label", "list", "-R", REPO, "--limit", "200",
                                  "--json", "name", json_out=True)}
    want = {**{a: AREA_COLOR[a] for a in AREA.values()},
            "upstream": "cccccc"}
    for name, color in want.items():
        if name not in have:
            print(f"label {name}")
            if not dry:
                gh("label", "create", name, "-R", REPO, "--color", color)


def link_ids(numbers):
    """Turn the ID cell of each row into a link to its issue."""
    text = open(LOG).read()
    def sub(m):
        i = m.group(1)
        if i not in numbers:
            return m.group(0)
        return f"| [{i}](https://github.com/{REPO}/issues/{numbers[i]}) |"
    new = re.sub(r"^\| ([BNPMTQFS]-\d+) \|", sub, text, flags=re.M)
    if new != text:
        open(LOG, "w").write(new)
        print("linked IDs in", LOG)


def cmd_issues(dry):
    rows = list(parse_rows())
    have = existing_issues()
    ensure_labels(dry)
    for row in rows:
        if row["ID"] in have:
            continue
        t, labels = title_of(row), labels_of(row)
        ms = MILESTONE_OF.get(row["ID"])
        sev = row.get("Sev", "").lower()
        print(f"create {t}  [{', '.join(labels)}]  milestone: {ms or '-'}  priority: "
              f"{sev if sev in PRIORITY else '-'}")
        if ms is None:
            print(f"warning: {row['ID']} is in no milestone of MILESTONE: created without one",
                  file=sys.stderr)
        if dry:
            continue
        args = ["issue", "create", "-R", REPO, "--title", t,
                "--body", body_of(row), "--label", ",".join(labels)]
        if ms:
            args += ["--milestone", ms]
        url = gh(*args)
        have[row["ID"]] = int(url.rstrip("/").rsplit("/", 1)[1])
        if sev in PRIORITY:
            subprocess.run([FIELDS, "set", str(have[row["ID"]]), sev], check=True)
        time.sleep(1.5)            # stay under GitHub's content-creation limits
    if not dry:
        link_ids(have)
    print(f"{len(rows)} IDs in the log, {len(have)} with issues")


def issue_states():
    """ID -> (number, open?) for every "[ID]" issue."""
    out = {}
    for it in gh("issue", "list", "-R", REPO, "--state", "all", "--limit", "1000",
                 "--json", "number,title,state", json_out=True):
        m = re.match(r"\[([BNPMTQFS]-\d+)\]", it["title"])
        if m:
            out[m.group(1)] = (it["number"], it["state"] == "OPEN")
    return out


_ID = r"[BNPMTQFS]-\d+"
_LIST = rf"{_ID}(?:(?:,| and|, and) {_ID})*"


def relation_candidates():
    """Yield (kind, subject, object, phrase) with kind 'blocked', 'parent' or
    'uncertain-blocks' / 'uncertain-parent'. blocked: subject is blocked by
    object. parent: object is the parent of subject. See the module docstring."""
    for row in parse_rows():
        i = row["ID"]
        text = plain(row.get("Issue") or row.get("Item") or "") + " | " + plain(
            " | ".join(v for k, v in row.items() if k not in ("ID", "Issue", "Item", "Status", "_section", "_line")))
        issue = plain(row.get("Issue") or row.get("Item") or "")

        def ids(s):
            return [x for x in re.findall(_ID, s) if x != i]
        for m in re.finditer(rf"\bNeeds ({_LIST})", text):
            for x in ids(m.group(1)):
                yield "blocked", i, x, m.group(0)
        for m in re.finditer(rf"(?:^|[.;|*] ?)After (?:the [^()|.]*\()?({_ID})( to {_ID})?", text):
            kind = "uncertain-blocked-by" if m.group(2) else "blocked"   # a range: judge by hand
            for x in ids(m.group(1)):
                yield kind, i, x, m.group(0).lstrip(".;|* ")
        for m in re.finditer(rf"\bBuilds on ({_ID})", text):
            for x in ids(m.group(1)):
                yield "uncertain-blocked-by", i, x, m.group(0)
        for m in re.finditer(rf"\bafter ({_ID}) and before ({_ID})", text):
            for x in ids(m.group(1)):
                yield "blocked", i, x, m.group(0)
            for x in ids(m.group(2)):
                yield "blocked", x, i, m.group(0)
        for m in re.finditer(rf", before ({_ID})(?=[ :.;,)`]|$)", text):
            for x in ids(m.group(1)):
                yield "uncertain-blocks", i, x, m.group(0).lstrip(", ")
        m = re.match(rf"({_ID}) step \d+", issue)
        if m and m.group(1) != i:
            yield "parent", i, m.group(1), m.group(0)
        for m in re.finditer(rf"(?:^|[.;|] )[Pp]art of ({_ID})", text):
            for x in ids(m.group(1)):
                yield "parent", i, x, m.group(0).lstrip(".;| ")
        if re.match(r"Errors that return, part \d+", issue) and i != "Q-51":
            yield "uncertain-parent", i, "Q-51", re.match(r"Errors that return, part \d+", issue).group(0)


def cmd_relations(dry, include_closed):
    st = issue_states()
    seen, plan, parent_of = set(), [], {}
    for kind, a, b, phrase in relation_candidates():
        if (kind, a, b) in seen:
            continue
        seen.add((kind, a, b))
        if a not in st or b not in st:
            print(f"skip (no issue) {kind} {a} <- {b}: {phrase}")
            continue
        if not include_closed and not (st[a][1] or st[b][1]):
            print(f"skip (both closed) {kind} {a} <- {b}: {phrase}")
            continue
        if kind.startswith("uncertain"):
            print(f"uncertain, not applied: {kind[10:]} {a} / {b}: {phrase}")
            continue
        if kind == "parent":
            if a in parent_of:
                print(f"skip (second parent) {a} <- {b}: {phrase}")
                continue
            parent_of[a] = b
        plan.append((kind, a, b, phrase))
    done = 0
    for kind, a, b, phrase in plan:
        na, nb = st[a][0], st[b][0]
        flag, label = (("--parent", f"#{na} [{a}] parent #{nb} [{b}]") if kind == "parent"
                       else ("--add-blocked-by", f"#{na} [{a}] blocked by #{nb} [{b}]"))
        args = ["issue", "edit", str(na), "-R", REPO, flag, str(nb)]
        print(f"{label}   ({phrase})")
        if dry:
            print("  gh " + " ".join(args))
            continue
        view = gh("issue", "view", str(na), "-R", REPO, "--json", "parent,blockedBy", json_out=True)
        if kind == "parent":
            have = (view.get("parent") or {}).get("number")
            exists = have == nb
            if have not in (None, nb):
                print(f"  has another parent #{have}: left alone")
                continue
        else:
            exists = any(n["number"] == nb for n in view["blockedBy"]["nodes"])
        if exists:
            print("  exists")
            continue
        gh(*args)
        done += 1
        time.sleep(1)
    print(f"{len(plan)} relationships proposed" + ("" if dry else f", {done} set"))


def open_fields():
    """{number: (priority or None, milestone or None)} of the open issues, from
    `rh-issue-fields get --open`."""
    r = subprocess.run([FIELDS, "get", "--open"], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"rh-issue-fields get --open failed:\n{r.stderr}")
    out = {}
    for line in r.stdout.splitlines():
        f = line.split("\t")
        if len(f) >= 3 and f[0].isdigit():
            out[int(f[0])] = (None if f[1] == "-" else f[1], None if f[2] == "-" else f[2])
    return out


def run_step(n, args):
    """Run one command (a list); stop naming the issue if it fails."""
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"migrate: failed at #{n}: {' '.join(args)}\n{r.stderr or r.stdout}")


def cmd_migrate(dry):
    """The one-time switch to milestones and the Priority field."""
    rows = {r["ID"]: r for r in parse_rows()}
    states = issue_states()
    fields = open_fields()
    labels = {it["number"]: [l["name"] for l in it["labels"]]
              for it in gh("issue", "list", "-R", REPO, "--state", "open", "--limit", "500",
                           "--json", "number,labels", json_out=True)}
    have = subprocess.run([FIELDS, "milestones"], capture_output=True, text=True, check=True).stdout
    have = {line.split("\t")[-1].strip() for line in have.splitlines()}
    count = dict(milestone_created=0, milestone_set=0, priority_set=0, labels_removed=0)
    conflicts, unplanned = [], []
    for title, desc in MILESTONE_DESC.items():
        if title in have:
            continue
        print(f"milestone create {title!r}")
        if not dry:
            run_step("-", [FIELDS, "milestone-create", title, desc])
        count["milestone_created"] += 1
    for i, (n, is_open) in sorted(states.items(), key=lambda kv: kv[1][0]):
        if not is_open:
            continue
        if n not in fields:
            print(f"#{n} [{i}]: not in the open issues read from GitHub, skipped")
            continue
        prio, ms = fields[n]
        want_ms = MILESTONE_OF.get(i)
        if want_ms is None:
            unplanned.append(f"#{n} [{i}]")
        elif ms is None:
            print(f"#{n} [{i}]: milestone {want_ms!r}")
            if not dry:
                run_step(n, ["gh", "issue", "edit", str(n), "-R", REPO, "--milestone", want_ms])
            count["milestone_set"] += 1
        elif ms != want_ms:
            conflicts.append(f"#{n} [{i}]: milestone {ms!r} on GitHub, {want_ms!r} in MILESTONE: left")
        sev = rows.get(i, {}).get("Sev", "").lower()
        if sev in PRIORITY:
            if prio is None:
                print(f"#{n} [{i}]: priority {sev}")
                if not dry:
                    run_step(n, [FIELDS, "set", str(n), sev])
                count["priority_set"] += 1
            elif prio.lower() != sev:
                conflicts.append(f"#{n} [{i}]: priority {prio} on GitHub, {sev} in the log: left")
        for lab in labels.get(n, []):
            if OLD_LABELS.fullmatch(lab):
                print(f"#{n} [{i}]: remove label {lab}")
                if not dry:
                    run_step(n, ["gh", "issue", "edit", str(n), "-R", REPO, "--remove-label", lab])
                count["labels_removed"] += 1
    print(("dry run: " if dry else "") + ", ".join(f"{v} {k.replace('_', ' ')}" for k, v in count.items()))
    if unplanned:
        print(f"{len(unplanned)} open issue(s) in no milestone of MILESTONE: " + ", ".join(unplanned))
    print(f"{len(conflicts)} conflict(s)" + (":" if conflicts else ""))
    for c in conflicts:
        print("  " + c)


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("issues", "migrate", "relations"):
        sys.exit(__doc__)
    if sys.argv[1] == "relations":
        cmd_relations("--dry-run" in sys.argv, "--all" in sys.argv)
    else:
        {"issues": cmd_issues, "migrate": cmd_migrate}[sys.argv[1]]("--dry-run" in sys.argv)
