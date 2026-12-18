#!/usr/bin/env python3
"""Sync the issue tables of docs/MODERNIZATION.md with GitHub.

usage: make_issues.py issues  [--dry-run]   create missing issues, link IDs in the log
       make_issues.py project [--dry-run]   create/fill the "RH modernization" Project
       make_issues.py relations [--dry-run] [--all]   set parent/sub-issue and blocked-by links

Needs the GitHub CLI (`gh`), logged in with the `repo` and `project` scopes.

issues: every row of a table in section 3 whose first cell is an ID such as
B-1 or N-10 becomes one issue titled "[ID] <text>", with labels for area,
severity, plan step and whether the problem also exists upstream. Issues
that already exist (matched by the "[ID]" title prefix) are left alone, so the
command can be re-run after new rows are added. The ID cells in the log are
then turned into links to their issues.

project: creates the user-owned Project (if missing), its custom fields
(Area, Severity, Plan step) and adds every "[ID]" issue to it with those
fields set; items already on the board without a plan step get one. Plan
step has the options 1 to 8 and Wishlist (F-* items, label "wishlist"
instead of step-N; step 7, the library track, has the label "library"). gh cannot add options to an existing field: add a
missing one in the web UI, and the command says when one is missing. Views (board, grouping) cannot be created from the CLI; set them
up once in the web UI.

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
OWNER = "dwijn"  # the Project board is the user's; the repository moved to NCAR (2026-12-11)
PROJECT = "RH modernization"
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "MODERNIZATION.md")
LOG_URL = f"https://github.com/{REPO}/blob/modernize/docs/MODERNIZATION.md"

AREA = {"B": "bug", "N": "numerics", "P": "speed", "M": "memory",
        "T": "threading", "Q": "quality", "F": "feature", "S": "solver"}
AREA_COLOR = {"bug": "b60205", "numerics": "5319e7", "speed": "0e8a16",
              "memory": "1d76db", "threading": "fbca04", "quality": "c5def5",
              "feature": "a2eeef", "solver": "8a2be2"}
SEV_COLOR = {"high": "d93f0b", "medium": "f9d0c4", "low": "ededed"}

# Plan step (section 4 of the log) for every ID
STEP = {}
for ids, step in [
    ("B-1 B-2 B-3 B-4 B-8 B-9 B-13 B-15 B-16 B-17 B-18 B-19 N-1 N-5 N-11 B-29 B-34 B-36 B-37 B-49 B-50 B-51", 1),
    ("Q-1 Q-2 Q-3 Q-10 Q-12 Q-13 Q-15 Q-17 B-33 B-48", 2),
    ("B-20 B-21 B-22 B-23 N-17 N-18 B-24 B-25 B-26 B-27 B-28 N-20 N-21 N-22 N-23 N-24 Q-11 Q-14 Q-18 Q-20 B-30 B-31 B-32 B-35 N-25 T-4", 3),
    ("B-5 B-6 B-7 N-2 N-3 N-4 N-6 N-7 N-8 N-10 N-13 N-16 N-19 N-27 N-28 N-29 B-38 B-39 B-40 B-42 B-43 B-44 B-45 B-46 N-31 N-32 N-33 N-34 N-35 N-36 N-37 N-38 N-39 N-40 B-52 B-53 B-54 Q-21 Q-22 Q-23 N-41 Q-25 B-55 B-47 Q-28 Q-29 N-42 N-43 B-57 Q-31 N-44 N-45 B-62 Q-32 B-59 B-60 B-61 B-63 B-64 Q-33 N-47 B-65 N-48 N-49 Q-34 B-66 N-50 B-67 B-68 N-51 N-53 N-54 N-55 N-56 B-69 Q-35 N-61 N-62 N-65 N-66 B-73 Q-36 Q-37 B-72", 4),
    ("S-1 S-2 S-3 S-4 S-5 S-10 S-11 S-13 S-14", 4),
    ("P-1 P-2 P-3 P-4 P-5 P-6 P-7 P-8 P-9 P-10 P-12 P-13 P-14 P-15 T-5 P-16 P-17 P-18 P-19 B-56", 5),
    ("B-10 B-11 M-1 M-2 M-3 M-4 M-5 M-6 M-7 M-8 M-9", 6),
    ("B-41 B-12 B-14 T-1 T-2 T-3 Q-4 Q-5 Q-7 Q-8 Q-16 B-71 Q-38 Q-39 Q-40 Q-41 Q-42 Q-43 Q-45 Q-46 Q-47 Q-48 Q-49 Q-50 Q-51 Q-52 Q-53 Q-54 Q-55 Q-56 Q-57 Q-58 Q-59 Q-60 Q-61 B-74 B-75 B-76 B-77 B-78 B-79 B-80 B-81 B-84 B-86 B-88 B-93 B-94 B-95 Q-62 Q-63 Q-64 Q-65 Q-66 Q-67 Q-68 B-100 Q-70 Q-71 Q-72 Q-73 Q-74 Q-75 Q-76 Q-77 Q-78 Q-79 Q-80 B-103 B-106 B-107 B-108 B-109 B-110 B-111 B-114 B-119 Q-81 Q-82 Q-84 Q-85 Q-86 Q-87 Q-88 Q-89 Q-90 Q-91 Q-92 Q-93 Q-94 Q-95 B-127 Q-97 Q-98 Q-99 Q-100 Q-101 Q-102 Q-103 Q-107 Q-109 B-130 B-131 B-136 B-141 F-17 B-124 B-126 Q-83 Q-110 B-142 B-143 B-144 Q-111 Q-112 Q-113 Q-114 Q-115 Q-116 Q-117 Q-118 Q-119 Q-120 Q-121 Q-122 Q-123 Q-124 Q-125 Q-126 Q-127 Q-128 Q-129 Q-130 Q-131 Q-132 B-150", 7),
    ("N-78 N-79 N-80 N-81 N-82 N-83 N-84 B-101 B-102 B-104 B-105 B-112 B-113 B-115 B-116 B-117 B-118 B-120 B-122 B-123 B-129 B-132 B-133 B-134 B-135 B-137 B-138 B-139 B-85 B-89 B-91 B-92 B-96 B-97 B-99 N-70 Q-69 B-121 B-128 B-140 B-82 B-83 B-87 B-90 B-98 N-69 N-71 Q-6 Q-9 Q-19 Q-30 Q-104 Q-105 Q-106 Q-108 Q-133 Q-134 N-85", 8),
    # Not planned work: the wishlist (section 3.7) has its own option
    ("F-1 F-2 F-3 F-4 F-5 S-6 S-7 S-8 S-9 S-12 N-14 N-12 N-30 F-6 F-7 N-9 F-8 N-46 N-15 N-26 F-9 F-10 B-58 N-57 N-58 N-59 N-60 B-70 N-63 N-52 N-64 F-11 F-12 N-67 N-68 Q-44 F-13 F-14 F-15 Q-96 F-18 F-19 F-20 F-21 F-16 P-11 F-22 F-23 F-24 F-25 F-26 F-27 F-28", "Wishlist"),
]:
    for i in ids.split():
        STEP[i] = step


def step_label(step):
    """Label for a plan step: step-1 ... step-6, library (step 7, the library
    track), step-8, or wishlist."""
    if step == "Wishlist":
        return "wishlist"
    return "library" if step == 7 else f"step-{step}"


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
NOT_UPSTREAM = {"M-3", "M-9", "P-5", "Q-2", "Q-12", "B-39", "N-33", "Q-21", "Q-22",
                "N-36", "B-46", "B-47", "Q-23", "Q-28", "P-19", "N-42", "Q-31", "Q-32",
                "Q-33", "N-49", "Q-34", "B-68",
                "N-56", "Q-35", "N-63", "N-65", "N-66", "Q-36", "Q-37",
                "Q-38", "Q-39", "Q-41", "Q-81", "Q-82", "Q-43", "Q-70", "Q-71", "Q-72", "Q-73", "Q-74",
                "Q-75", "Q-76", "Q-77", "Q-78", "Q-79", "B-124", "B-126", "Q-83",
                "Q-85", "Q-86", "Q-87", "Q-88", "Q-89", "Q-90", "Q-91", "Q-92", "Q-93", "Q-94", "Q-95", "B-127", "Q-96", "Q-97", "Q-98", "Q-99", "Q-100", "Q-101", "Q-102", "Q-103", "Q-104", "Q-105", "Q-106", "Q-107", "Q-108", "Q-109", "Q-110", "N-79", "N-81", "N-82", "N-83", "N-84", "B-141", "B-142", "B-144", "Q-111", "Q-112", "Q-113", "Q-114", "Q-115", "Q-116", "Q-117", "Q-118", "Q-119", "Q-120", "Q-121", "Q-122", "Q-123", "Q-124", "Q-125", "Q-126", "F-24", "F-25", "B-146", "B-147", "Q-127", "B-148", "B-149", "B-150", "Q-128", "Q-129", "Q-130", "Q-131", "Q-132", "Q-133", "Q-134", "F-26", "F-27", "F-28"}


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
    sev = row.get("Sev", "").lower()
    out = [AREA[row["ID"][0]]]
    if sev in SEV_COLOR:
        out.append(f"sev:{sev}")
    if row["ID"] in STEP:
        out.append(step_label(STEP[row['ID']]))
    if row["ID"] not in NOT_UPSTREAM and not row["ID"].startswith(("F-", "S-")):
        out.append("upstream")
    return out


def body_of(row):
    skip = {"ID", "Status", "_section", "_line"}
    fields = "\n".join(f"**{k}:** {v}" for k, v in row.items()
                       if k not in skip and v and v != "—")
    return (f"From the modernization log, section *{row['_section']}*.\n\n"
            f"{fields}\n\n"
            f"Plan step: {STEP.get(row['ID'], '—')}. "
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
            **{f"sev:{s}": c for s, c in SEV_COLOR.items()},
            **{step_label(i): "bfdadc" for i in range(1, 9)},
            "wishlist": "bfdadc",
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
        print(f"create {t}  [{', '.join(labels)}]")
        if dry:
            continue
        url = gh("issue", "create", "-R", REPO, "--title", t,
                 "--body", body_of(row), "--label", ",".join(labels))
        have[row["ID"]] = int(url.rstrip("/").rsplit("/", 1)[1])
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


def cmd_project(dry):
    """Fill the Project. With dry, read the board and print every change
    without making it; a missing project or field is assumed to be created
    with the options in want."""
    projects = gh("project", "list", "--owner", OWNER, "--format", "json",
                  json_out=True)["projects"]
    proj = next((p for p in projects if p["title"] == PROJECT), None)
    if proj is None:
        print(f"create project {PROJECT}")
        if dry:
            proj = {"number": None, "id": None}
        else:
            proj = gh("project", "create", "--owner", OWNER, "--title", PROJECT,
                      "--format", "json", json_out=True)
            gh("project", "link", str(proj["number"]), "--owner", OWNER, "--repo", REPO)
    num, pid = str(proj["number"]), proj["id"]

    want = {"Area": list(AREA.values()), "Severity": ["high", "medium", "low"],
            "Plan step": [str(i) for i in range(1, 9)] + ["Wishlist"]}

    def field_list():
        if proj["number"] is None:
            return {}
        return {f["name"]: f for f in gh("project", "field-list", num, "--owner", OWNER,
                                         "--format", "json", json_out=True)["fields"]}

    fields = field_list()
    for name, opts in want.items():
        if name not in fields:
            print(f"field {name}")
            if not dry:
                gh("project", "field-create", num, "--owner", OWNER, "--name", name,
                   "--data-type", "SINGLE_SELECT", "--single-select-options", ",".join(opts))
    if not dry:
        fields = field_list()
    # Option name -> id; in a dry run a field still to be created gets the
    # options it would be created with
    opt = {n: ({o["name"]: o["id"] for o in fields[n]["options"]} if n in fields
               else dict.fromkeys(want[n])) for n in want}

    def set_field(item_id, f, v):
        if not dry:
            gh("project", "item-edit", "--id", item_id, "--project-id", pid,
               "--field-id", fields[f]["id"], "--single-select-option-id", opt[f][v])

    items = [] if proj["number"] is None else gh(
        "project", "item-list", num, "--owner", OWNER, "--limit", "1000",
        "--format", "json", json_out=True)["items"]
    on_board = {it.get("content", {}).get("number") for it in items}
    rows = {r["ID"]: r for r in parse_rows()}
    # Items already on the board without a plan step get it once STEP has
    # their ID (the step is often decided after the issue is created)
    number_of = existing_issues()
    for it in items:
        n = it.get("content", {}).get("number")
        i = next((k for k, v in number_of.items() if v == n), None)
        if i in STEP and not it.get("plan step"):
            if str(STEP[i]) not in opt["Plan step"]:
                print(f"no option '{STEP[i]}' in field Plan step: add it in the web UI, "
                      f"then rerun to set it on #{n} [{i}]")
                continue
            print(f"plan step {STEP[i]} for #{n} [{i}]")
            set_field(it["id"], "Plan step", str(STEP[i]))
            if not dry:
                gh("issue", "edit", str(n), "-R", REPO, "--add-label", step_label(STEP[i]))
    for i, n in sorted(number_of.items(), key=lambda kv: kv[1]):
        if n in on_board:
            continue
        sev = rows.get(i, {}).get("Sev", "").lower()
        values = {"Area": AREA[i[0]], "Severity": sev if sev in opt["Severity"] else None,
                  "Plan step": str(STEP[i]) if i in STEP else None}
        print(f"add #{n} [{i}]  " + ", ".join(f"{f} {v}" for f, v in values.items() if v))
        item = None if dry else gh(
            "project", "item-add", num, "--owner", OWNER, "--url",
            f"https://github.com/{REPO}/issues/{n}", "--format", "json", json_out=True)
        for f, v in values.items():
            if v and v not in opt[f]:
                # gh cannot add options to an existing single-select field
                print(f"  no option '{v}' in field {f}: add it in the web UI, "
                      f"then set it on #{n} by hand")
            elif v:
                set_field(item and item["id"], f, v)
    if dry:
        print("dry run: nothing changed")
    else:
        print(f"project {PROJECT}: https://github.com/users/{OWNER}/projects/{num}")


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("issues", "project", "relations"):
        sys.exit(__doc__)
    if sys.argv[1] == "relations":
        cmd_relations("--dry-run" in sys.argv, "--all" in sys.argv)
    else:
        {"issues": cmd_issues, "project": cmd_project}[sys.argv[1]]("--dry-run" in sys.argv)
