"""Propose a Varigraph release against the current Bioconda recipe."""

import json
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import urlencode

from conda.models.version import VersionOrder


RECIPE = Path("recipes/varigraph/meta.yaml")
UPSTREAM = "bioconda/bioconda-recipes"
OWNER = "duzezhen"
FORK = f"https://github.com/{OWNER}/bioconda-recipes.git"
VERSION_TEXT = r"[0-9][0-9A-Za-z]*(?:[._-][0-9A-Za-z]+)*"
DERIVED_VERSION = 'version | replace("_", "-")'
URL = "https://github.com/JiaoLab2021/varigraph/releases/download/"
ARCHIVE = "{{ upstream_version }}/varigraph-v{{ upstream_version }}-src.tar.gz"
REVIEW_COMMENT = "@BiocondaBot please add label"
REVIEW_LABEL = "please review & merge"


def command(*args):
    return subprocess.check_output(args, text=True).strip()


def eligible(pr):
    branch = pr["head"]["ref"]
    return (pr["state"] == "open" and not pr["draft"] and pr["base"]["ref"] == "master"
            and pr["user"]["login"] == OWNER
            and (pr["head"]["repo"] or {}).get("full_name") == f"{OWNER}/bioconda-recipes"
            and (branch == "add-varigraph" or re.fullmatch("update-varigraph-" + VERSION_TEXT, branch))
            and not any(label["name"] == REVIEW_LABEL for label in pr["labels"]))


def request_reviews():
    """Ask BiocondaBot for review once the recipe PR's current revision passes CI."""
    if command("gh", "api", "user", "--jq", ".login") != OWNER:
        raise SystemExit(f"BIOCONDA_PR_TOKEN must belong to {OWNER}.")
    api = f"repos/{UPSTREAM}"
    pulls = json.loads(command("gh", "pr", "list", "--repo", UPSTREAM, "--base", "master",
                               "--author", OWNER, "--state", "open", "--limit", "1000",
                               "--json", "number,headRefName"))
    for pull in pulls:
        if pull["headRefName"] == "add-varigraph" or pull["headRefName"].startswith("update-varigraph-"):
            request_review(api, pull["number"])


def request_review(api, number):
    endpoint = f"{api}/pulls/{number}"
    pr = json.loads(command("gh", "api", endpoint))
    if not eligible(pr):
        return
    tip = pr["head"]["sha"]
    revision = f"{api}/commits/{tip}"
    checks = json.loads(command("gh", "api", f"{revision}/check-runs?filter=latest&per_page=100"))
    runs = checks["check_runs"]
    if len(runs) != checks["total_count"]:
        return
    if any(
        r["status"] != "completed" or r["conclusion"] not in ("success", "neutral", "skipped")
        for r in runs
    ):
        return
    statuses = json.loads(command("gh", "api", f"{revision}/status"))
    if statuses["total_count"] and statuses["state"] != "success":
        return

    # Some required jobs only appear after Linux completes. Read the base branch's rules.
    base = json.loads(command("gh", "api", f"{api}/branches/master"))
    required = base["protection"]["required_status_checks"]["checks"]
    passed = [r for r in runs if r["conclusion"] == "success"]
    if not any(r["app"]["slug"] == "circleci-checks" and r["name"] == "build and test (ARM)" for r in passed):
        return
    app_checks = {(r["name"], r["app"]["id"]) for r in passed}
    names = {r["name"] for r in passed} | {s["context"] for s in statuses["statuses"] if s["state"] == "success"}
    if not required or any(c["context"] not in names or
                           (c.get("app_id") not in (None, -1) and (c["context"], c["app_id"]) not in app_checks)
                           for c in required):
        return

    files = json.loads(command("gh", "api", f"{endpoint}/files?per_page=100"))
    prefix = f"{RECIPE.parent}/"
    if not files or len(files) != pr["changed_files"] or any(
        not f["filename"].startswith(prefix) or not f.get("previous_filename", f["filename"]).startswith(prefix)
        for f in files
    ):
        return
    pages = json.loads(command("gh", "api", "--paginate", "--slurp", f"{api}/issues/{number}/comments?per_page=100"))
    if any(c["user"]["login"] == OWNER and c["body"].strip().casefold() == REVIEW_COMMENT.casefold()
           for page in pages for c in page):
        return
    latest = json.loads(command("gh", "api", endpoint))
    if eligible(latest) and latest["head"]["sha"] == tip:
        command("gh", "pr", "comment", str(number), "--repo", UPSTREAM, "--body", REVIEW_COMMENT)
        print(f"Requested Bioconda review for {latest['html_url']}")


def field(text, section, key, value_pattern):
    block = re.search(rf"^{section}:\n((?:[ \t].*\n|\n)*)", text, re.MULTILINE)
    if block:
        matches = list(re.finditer(rf"^  {key}: ({value_pattern})(?=[ \t]*(?:#.*)?$)",
                                   block[1], re.MULTILINE))
        if len(matches) == 1:
            start, end = matches[0].span(1)
            return block.start(1) + start, block.start(1) + end
    raise ValueError(f"Expected one {section}.{key} in {RECIPE}")


def declaration(text, name, pattern):
    matches = list(re.finditer(rf"^{{%\s*set\s+{name}\s*=\s*({pattern})\s*%}}$", text, re.MULTILINE))
    if len(matches) != 1:
        raise ValueError(f"Expected one supported {name} declaration in {RECIPE}")
    return matches[0].span(1)


def updated_recipe(text, tag, digest, *, verify_proposal=False):
    raw = tag.removeprefix("v")
    version = raw.lower().replace("-", "_")
    version_span = declaration(text, "version", rf'"{VERSION_TEXT}"')
    current = text[slice(*version_span)][1:-1]
    candidate, installed = VersionOrder(version), VersionOrder(current)
    if verify_proposal and candidate != installed:
        raise ValueError(f"Existing PR proposes {current} but this release maps to {version}")
    if candidate < installed:
        if re.fullmatch(re.escape(current) + r"_r[0-9]+", version):
            raise ValueError(f"Conda sorts {version} below {current}. Use a higher base version for this revision.")
        print(f"Bioconda already carries a newer version ({current}).")
        return None

    upstream_span = declaration(text, "upstream_version", rf'{re.escape(DERIVED_VERSION)}|"{VERSION_TEXT}"')
    expression = text[slice(*upstream_span)]
    upstream = current.replace("_", "-") if expression == DERIVED_VERSION else expression[1:-1]
    url_span = field(text, "source", "url", re.escape(URL) + "v?" + re.escape(ARCHIVE))
    current_tag = ("v" if text[slice(*url_span)].startswith(URL + "v") else "") + upstream
    checksum = field(text, "source", "sha256", "[0-9a-f]{64}")
    if candidate == installed:
        if tag != current_tag or text[slice(*checksum)] != digest:
            raise ValueError(f"Release {tag} conflicts with {current_tag} at Conda version {current}")
        print(f"The recipe already carries {tag} with this checksum.")
        return None

    number = field(text, "build", "number", "[0-9]+")
    prefix = "v" if tag.startswith("v") else ""
    edits = [(version_span, f'"{version}"'), (checksum, digest), (number, "0"),
             (upstream_span, DERIVED_VERSION if version.replace("_", "-") == raw else f'"{raw}"'),
             (url_span, URL + prefix + ARCHIVE)]
    for (left, right), replacement in sorted(edits, reverse=True):
        text = text[:left] + replacement + text[right:]
    return text


def main():
    tag = os.environ["RELEASE_TAG"]
    digest = os.environ["SOURCE_SHA256"]
    raw = tag.removeprefix("v")
    if not re.fullmatch(VERSION_TEXT, raw):
        raise ValueError(f"Expected a numeric-leading release version with optional v prefix, got {tag}")
    if not re.fullmatch("[0-9a-f]{64}", digest):
        raise ValueError("Expected a verified release SHA-256")
    version = raw.lower().replace("-", "_")
    if not RECIPE.is_file():
        print("::warning::Waiting for the first Varigraph recipe to merge into Bioconda. "
              "If this is a newer release, run this workflow again after that merge.")
        return
    updated = updated_recipe(RECIPE.read_text(), tag, digest)
    if updated is None:
        return

    if not os.environ.get("GH_TOKEN"):
        raise SystemExit("Set the BIOCONDA_PR_TOKEN Actions secret in the Varigraph repository.")
    if command("gh", "api", "user", "--jq", ".login") != OWNER:
        raise SystemExit(f"BIOCONDA_PR_TOKEN must belong to {OWNER}.")

    branch = f"update-varigraph-{version}"
    head = f"{OWNER}:{branch}"
    query = urlencode({"base": "master", "head": head, "state": "all"})
    existing = command("gh", "api", f"repos/{UPSTREAM}/pulls?{query}",
                       "--jq", 'sort_by(.state) | reverse | .[:1][] | [.state, .html_url, .head.sha] | @tsv')
    if existing:
        state, url, tip = existing.split("\t")
        if state == "open":
            proposal = command("gh", "api", "-H", "Accept: application/vnd.github.raw+json",
                               f"repos/{OWNER}/bioconda-recipes/contents/{RECIPE}?ref={tip}")
            updated_recipe(proposal + "\n", tag, digest, verify_proposal=True)
        else:
            print("::warning::Check the closed PR before submitting this release again.")
        print(f"A pull request for {version} already exists: {url}")
        return

    command("gh", "auth", "setup-git", "--hostname", "github.com")
    ref = f"refs/heads/{branch}"
    if command("git", "ls-remote", "--heads", FORK, ref):
        # Verify the full PR diff before resuming an interrupted submission.
        command("git", "fetch", "--no-tags", FORK, ref)
        tip = command("git", "rev-parse", "FETCH_HEAD")
        changes = command("gh", "api", f"repos/{UPSTREAM}/compare/master...{tip}",
                          "--jq", '.files[] | .status + " " + .filename')
        previous = subprocess.check_output(["git", "show", f"FETCH_HEAD:{RECIPE}"], text=True)
        mode = command("git", "ls-tree", tip, "--", str(RECIPE)).split()[0]
        base_mode = command("git", "ls-tree", "HEAD", "--", str(RECIPE)).split()[0]
        if changes != f"modified {RECIPE}" or previous != updated or mode != base_mode:
            raise SystemExit(f"Existing fork branch {branch} has different changes. Inspect it before retrying.")
    else:
        RECIPE.write_text(updated)
        command("git", "config", "user.name", "Zezhen Du")
        command("git", "config", "user.email", "dzz0539@163.com")
        command("git", "add", "--", str(RECIPE))
        command("git", "commit", "-m", f"Update varigraph to {version}")
        command("git", "push", FORK, f"HEAD:{ref}")

    release = f"https://github.com/JiaoLab2021/varigraph/releases/tag/{tag}"
    url = command("gh", "pr", "create", "--repo", UPSTREAM, "--base", "master",
                  "--head", head, "--title", f"Update varigraph to {version}",
                  "--body", f"Update Varigraph to [{tag}]({release}).\n\nSource SHA-256: `{digest}`.")
    print(url)


if __name__ == "__main__":
    if sys.argv[1:] == ["--request-review"]:
        request_reviews()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit("Usage: update_bioconda.py [--request-review]")
