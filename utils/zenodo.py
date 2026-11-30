#!/usr/bin/env python3
"""Put a checked database on Zenodo as a new version of its record.

Not a pipeline step: publishing is outward-facing and permanent, so it is
run by hand, after `dbcheck` has passed. Every command stops at a draft that
is not public and can be deleted on the website. Only --publish makes a
change public, and that cannot be undone: a published version cannot be
deleted. The intended use is never to pass it and to press Publish yourself
after reading the draft.

    python3 zenodo.py status         --record ID
    python3 zenodo.py new            --db DATABASE_DIR --metadata META.json [--draft ID] [--publish]
    python3 zenodo.py new-version    --record ID --db DATABASE_DIR [--publish]
    python3 zenodo.py edit-description --record ID --prepend NOTE.html [--publish]

DATABASE_DIR is <build>/database/<name>-v<version>, the folder dbcheck
passed. The archive and SHA256SUMS sit beside it, as the pipeline leaves them.

new makes the first version of a new record, with title, authors, license,
keywords and links from META.json (config/zenodo/metadata.json is the
template). new-version takes title, authors, license, keywords and links from the
current record, and changes only version and publication_date (from the
manifest and today) and the description (config/zenodo/description.html,
filled from the manifest so its numbers cannot drift from the database).
It uploads <name>-v<version>.tar.zst, SHA256SUMS and manifest.tsv, and checks
each file's md5 against what Zenodo received.

The token is read from a file, never from the command line: ~/.zenodo_api,
or ~/.zenodo_sandbox_api with --sandbox (sandbox.zenodo.org needs its own
account and token). Make it with the scopes deposit:write and
deposit:actions, and chmod 600 the file.

Uses Zenodo's deposit API (developers.zenodo.org) and the standard library
only, so any python3 >= 3.8 runs it.
"""
import argparse
import datetime
import hashlib
import json
import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

HOSTS = {False: "https://zenodo.org", True: "https://sandbox.zenodo.org"}
TOKEN_FILES = {False: "~/.zenodo_api", True: "~/.zenodo_sandbox_api"}
TEMPLATE = Path(__file__).resolve().parent.parent / "config" / "zenodo" / "description.html"
AGENT = "probiotics-zipstrain-db-zenodo/1"
CHUNK = 1 << 20


class Fail(Exception):
    pass


# ------------------------------------------------------------------- HTTP

class Api:
    def __init__(self, host: str, token: str):
        self.host = host.rstrip("/")
        self.token = token

    def call(self, method: str, url: str, body=None, raw=None, size=None, ok=(200,)):
        """One request; url is a path under the host or a full link Zenodo gave."""
        if not url.startswith("http"):
            url = self.host + url
        headers = {"Authorization": f"Bearer {self.token}", "User-Agent": AGENT,
                   "Accept": "application/json"}
        data = None
        if body is not None:
            data = json.dumps(body).encode()
            headers["Content-Type"] = "application/json"
        elif raw is not None:
            data = raw              # an open file; http.client sends it in blocks
            headers["Content-Type"] = "application/octet-stream"
            headers["Content-Length"] = str(size)
        req = urllib.request.Request(url, data=data, method=method, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=3600) as resp:
                status, text = resp.status, resp.read().decode()
        except urllib.error.HTTPError as exc:
            status, text = exc.code, exc.read().decode(errors="replace")
        except urllib.error.URLError as exc:
            raise Fail(f"{method} {url}: {exc.reason}") from None
        if status not in ok:
            raise Fail(f"{method} {url}: HTTP {status}\n{text[:2000]}")
        return json.loads(text) if text.strip() else None

    def deposition(self, rec_id) -> dict:
        return self.call("GET", f"/api/deposit/depositions/{rec_id}")


def read_token(path: Path) -> str:
    path = path.expanduser()
    if not path.is_file():
        raise Fail(f"no token file {path}: put the token in it and chmod 600 it")
    # As ssh does for keys: a token others can read is a token others can use.
    if path.stat().st_mode & 0o077:
        raise Fail(f"{path} is readable by others: chmod 600 {path}")
    token = path.read_text().strip()
    if not token or any(c.isspace() for c in token):
        raise Fail(f"{path} must hold the token alone, on one line")
    return token


# --------------------------------------------------------------- the database

def read_manifest(path: Path) -> dict:
    rows = path.read_text().splitlines()
    if not rows or rows[0] != "key\tvalue":
        raise Fail(f"{path}: the header is not key<TAB>value")
    out = {}
    for row in rows[1:]:
        key, value = row.split("\t")
        if key in out:
            raise Fail(f"{path}: {key} appears twice")
        out[key] = value
    return out


def digest(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def preflight(db: Path) -> dict:
    """What dbcheck proved, still true of the files about to be sent."""
    db = db.resolve()
    manifest = read_manifest(db / "manifest.tsv")
    name = f"{manifest['database_name']}-v{manifest['version']}"
    if db.name != name:
        raise Fail(f"{db.name} is not {name}, as its manifest names it")
    report = db.parent.parent / "dbcheck.txt"
    if not report.is_file():
        raise Fail(f"no {report}: dbcheck has not passed for this build")
    last = report.read_text().strip().splitlines()[-1]
    m = re.fullmatch(r"(\d+) of (\d+) checks passed: .*/(.+)", last)
    if not m or m[1] != m[2] or m[3] != name:
        raise Fail(f"{report} does not say every check passed on {name}: {last!r}")
    # The report is copied only on success; older than the database means it
    # speaks for an earlier assembly.
    if report.stat().st_mtime < (db / "CHECKSUMS").stat().st_mtime:
        raise Fail(f"{report} is older than {db / 'CHECKSUMS'}: rerun dbcheck")
    archive = db.parent / f"{name}.tar.zst"
    sums = db.parent / "SHA256SUMS"
    for p in (archive, sums):
        if not p.is_file():
            raise Fail(f"no {p}: run the archive rule")
    line = sums.read_text()
    sha = digest(archive, "sha256")
    if line != f"{sha}  {archive.name}\n":
        raise Fail(f"{sums} does not match {archive.name} (sha256 {sha})")
    files = {p.name: p for p in (archive, sums, db / "manifest.tsv")}
    return {"name": name, "version": manifest["version"], "manifest": manifest,
            "files": files, "md5": {n: digest(p, "md5") for n, p in files.items()},
            "sha256": sha}


def describe(manifest: dict) -> str:
    values = {k: int(v) if re.fullmatch(r"[0-9]+", v) else v for k, v in manifest.items()}
    try:
        return TEMPLATE.read_text().format_map(values).strip()
    except KeyError as exc:
        raise Fail(f"{TEMPLATE} names {exc}, which the manifest lacks") from None


def semver(v: str):
    if not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", v or ""):
        raise Fail(f"version {v!r} is not N.N.N")
    return tuple(int(x) for x in v.split("."))


# ------------------------------------------------------------------- record

def latest_published(api: Api, rec_id: str) -> dict:
    """The record, refused unless it is the newest version: a new version is
    made from the newest, or it would inherit an outdated description."""
    rec = api.call("GET", f"/api/records/{rec_id}")
    latest = api.call("GET", rec["links"]["latest"])
    if str(latest["id"]) != str(rec_id):
        raise Fail(f"record {rec_id} (v{rec['metadata'].get('version')}) is not the "
                   f"latest version; that is {latest['id']} "
                   f"(v{latest['metadata'].get('version')})")
    return rec


def file_md5(f: dict) -> str:
    # The deposit API gives a bare md5; bucket uploads give "md5:<hex>".
    return str(f.get("checksum", "")).split(":")[-1]


# ----------------------------------------------------------------- commands

def cmd_status(api: Api, args) -> None:
    rec = api.call("GET", f"/api/records/{args.record}")
    latest = api.call("GET", rec["links"]["latest"])
    dep = api.deposition(args.record)        # proves the token can see it
    print(f"record   {rec['id']}  v{rec['metadata'].get('version')}  {rec['metadata']['title']}")
    print(f"latest   {latest['id']}  v{latest['metadata'].get('version')}")
    print(f"concept  {rec.get('conceptrecid')}  doi {rec.get('conceptdoi')}")
    print(f"state    {dep.get('state')}  submitted={dep.get('submitted')}")
    for f in dep.get("files", []):
        print(f"file     {f.get('filename')}  {f.get('filesize')} B  md5 {file_md5(f)}")
    draft = dep.get("links", {}).get("latest_draft")
    if draft and not draft.rstrip("/").endswith(f"/{rec['id']}"):
        print(f"draft    an unpublished draft is open: {draft}")


def cmd_new_version(api: Api, args) -> None:
    db = preflight(Path(args.db))
    description = describe(db["manifest"])
    rec = latest_published(api, args.record)
    old = rec["metadata"].get("version")
    if semver(db["version"]) <= semver(old):
        raise Fail(f"v{db['version']} is not newer than the record's v{old}")
    print(f"{db['name']}: dbcheck passed, SHA256SUMS matches\n  sha256 {db['sha256']}")
    print(f"record {args.record} is v{old}; making v{db['version']}\n")
    print("description:\n" + description + "\n")

    resp = api.call("POST", f"/api/deposit/depositions/{args.record}/actions/newversion",
                    ok=(201,))
    # The response is the old record; the draft is behind links.latest_draft.
    # Zenodo allows one open draft per record: if one is open, newversion does
    # nothing and latest_draft is that one.
    draft = api.call("GET", resp["links"]["latest_draft"])
    if str(draft["id"]) == str(args.record) or draft.get("submitted"):
        raise Fail(f"Zenodo gave no new draft for {args.record}: {resp['links']['latest_draft']}")
    have = draft["metadata"].get("version")
    if have not in (None, "", old, db["version"]):
        # Someone else's draft. Ours has no version (fresh: zenodo.org does not
        # copy it into a new version, despite the docs), the old one, or the
        # new one (an earlier run of this that stopped part way).
        raise Fail(f"an open draft {draft['id']} is at v{have}, not ours: "
                   f"finish or delete it on the website ({draft['links'].get('html')})")
    did = draft["id"]
    print(f"draft {did} (was v{have})")

    meta = dict(draft["metadata"])
    final = fill(api, draft, db, meta, description)
    review(final, f"was {old}")
    finish(api, did, final, args.publish)


def fill(api: Api, draft: dict, db: dict, meta: dict, description: str) -> dict:
    """Set version, date and description, replace the files, and read the draft
    back: what it holds now, not what we meant to send."""
    did = draft["id"]
    meta["version"] = db["version"]
    meta["publication_date"] = datetime.date.today().isoformat()
    meta["description"] = description
    api.call("PUT", f"/api/deposit/depositions/{did}", body={"metadata": meta})
    print(f"  metadata: version {db['version']}, date {meta['publication_date']}")

    # A new-version draft starts with a snapshot of the old version's files; a
    # resumed draft may hold a partial upload.
    for f in api.call("GET", f"/api/deposit/depositions/{did}/files") or []:
        api.call("DELETE", f"/api/deposit/depositions/{did}/files/{f['id']}", ok=(204,))
        print(f"  removed {f.get('filename')}")
    bucket = draft["links"]["bucket"]
    for name, path in db["files"].items():
        size = path.stat().st_size
        print(f"  uploading {name} ({size / 2**20:.1f} MiB)", flush=True)
        with open(path, "rb") as fh:
            got = api.call("PUT", f"{bucket}/{name}", raw=fh, size=size, ok=(200, 201))
        if file_md5(got) != db["md5"][name]:
            raise Fail(f"{name}: Zenodo received md5 {file_md5(got)}, we sent {db['md5'][name]}")

    final = api.deposition(did)
    held = {f["filename"]: file_md5(f) for f in final.get("files", [])}
    if held != db["md5"]:
        raise Fail(f"draft {did} holds {held}, expected {db['md5']}")
    if final["metadata"].get("version") != db["version"]:
        raise Fail(f"draft {did} says v{final['metadata'].get('version')}")
    print(f"\ndraft {did} holds v{db['version']}: {', '.join(sorted(held))}, md5s match")
    return final


# What a first version must say about itself; the script sets the rest.
REQUIRED_META = ("title", "upload_type", "creators", "license", "access_right")
SET_BY_SCRIPT = ("version", "publication_date", "description")


def read_metadata(path: Path) -> dict:
    try:
        meta = json.loads(path.read_text())
    except (OSError, ValueError) as exc:
        raise Fail(f"cannot read {path}: {exc}") from None
    # "_" keys are notes for whoever fills the file in; Zenodo would refuse them.
    meta = {k: v for k, v in meta.items() if not k.startswith("_")}
    missing = [k for k in REQUIRED_META if not meta.get(k)]
    if missing:
        raise Fail(f"{path} lacks {', '.join(missing)}")
    clash = [k for k in SET_BY_SCRIPT if k in meta]
    if clash:
        raise Fail(f"{path} sets {', '.join(clash)}: these come from the manifest, "
                   f"today and the description template")
    if not all(isinstance(c, dict) and c.get("name") for c in meta["creators"]):
        raise Fail(f"{path}: every creator needs a name, as \"Family, Given\"")
    if "CHANGE_ME" in json.dumps(meta):
        raise Fail(f"{path} still has CHANGE_ME")
    return meta


def cmd_new(api: Api, args) -> None:
    db = preflight(Path(args.db))
    description = describe(db["manifest"])
    meta = read_metadata(Path(args.metadata))
    semver(db["version"])
    print(f"{db['name']}: dbcheck passed, SHA256SUMS matches\n  sha256 {db['sha256']}")
    print("description:\n" + description + "\n")
    if args.draft:
        # Resuming: only a draft that was never published, and holds this
        # database or nothing yet.
        draft = api.deposition(args.draft)
        have = draft["metadata"].get("version")
        if draft.get("submitted"):
            raise Fail(f"{args.draft} is published; use new-version for a later version")
        if have not in (None, "", db["version"]):
            raise Fail(f"draft {args.draft} is at v{have}, not v{db['version']}")
        print(f"continuing draft {draft['id']}")
    else:
        draft = api.call("POST", "/api/deposit/depositions", body={}, ok=(201,))
        # Printed first: if anything below fails, rerun with --draft rather
        # than making a second record.
        print(f"draft {draft['id']} created. If this run stops, rerun with "
              f"--draft {draft['id']}, or delete the draft on the website.")
    final = fill(api, draft, db, dict(meta), description)
    review(final, "new record")
    finish(api, draft["id"], final, args.publish)


def review(dep: dict, origin: str) -> None:
    """What the draft holds, read back: the fields copied from the previous
    version are otherwise seen only on the website, and may need changing."""
    m = dep["metadata"]
    lic = m.get("license")
    rows = [
        ("title", m.get("title")),
        ("version", f"{m.get('version')}          ({origin})"),
        ("date", m.get("publication_date")),
        ("creators", "; ".join(c.get("name", "?") for c in m.get("creators", []))),
        ("license", lic.get("id") if isinstance(lic, dict) else lic),
        ("access", m.get("access_right")),
        ("keywords", "; ".join(m.get("keywords", []))),
    ]
    related = [f"{r.get('relation')} {r.get('identifier')}" for r in m.get("related_identifiers", [])]
    rows += [("related", "\n               ".join(related) or None)]
    files = [f"{f['filename']} ({f.get('filesize', 0) / 2**20:.0f} MiB)" if f.get("filesize", 0) >= 2**20
             else f["filename"] for f in dep.get("files", [])]
    rows += [("files", ", ".join(files))]
    print("\nReview before publishing (edit any of these on the draft page):")
    for key, value in rows:
        print(f"  {key:12s} {value if value else '(none)'}")
    print()


def cmd_edit_description(api: Api, args) -> None:
    note = Path(args.prepend).read_text().strip()
    if not note:
        raise Fail(f"{args.prepend} is empty")
    dep = api.deposition(args.record)
    if note in dep["metadata"].get("description", ""):
        raise Fail(f"record {args.record} already carries this note")
    api.call("POST", f"/api/deposit/depositions/{args.record}/actions/edit", ok=(201,))
    dep = api.deposition(args.record)
    meta = dict(dep["metadata"])
    meta["description"] = note + meta.get("description", "")
    api.call("PUT", f"/api/deposit/depositions/{args.record}", body={"metadata": meta})
    print(f"record {args.record} (v{meta.get('version')}): note added; files untouched")
    finish(api, args.record, api.deposition(args.record), args.publish)


def finish(api: Api, did, dep: dict, publish: bool) -> None:
    link = dep.get("links", {}).get("html", f"{api.host}/deposit/{did}")
    if not publish:
        print(f"NOT published. Read it, then press Publish, or discard it: {link}")
        return
    api.call("POST", f"/api/deposit/depositions/{did}/actions/publish", ok=(202,))
    print(f"published: {link}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sandbox", action="store_true", help="use sandbox.zenodo.org")
    ap.add_argument("--token-file", help="default ~/.zenodo_api, or ~/.zenodo_sandbox_api")
    ap.add_argument("--api-url", help=argparse.SUPPRESS)       # tests only
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("status", help="show a record, its latest version and any open draft")
    s.add_argument("--record", required=True)
    s = sub.add_parser("new", help="draft the first version of a new record")
    s.add_argument("--db", required=True, help="<build>/database/<name>-v<version>")
    s.add_argument("--metadata", required=True, help="e.g. config/zenodo/metadata.json")
    s.add_argument("--draft", help="continue this unpublished draft instead of making one")
    s.add_argument("--publish", action="store_true", help="publish: permanent")
    s = sub.add_parser("new-version", help="draft the next version from a checked database")
    s.add_argument("--record", required=True, help="the latest published version's id")
    s.add_argument("--db", required=True, help="<build>/database/<name>-v<version>")
    s.add_argument("--publish", action="store_true", help="publish: permanent")
    s = sub.add_parser("edit-description", help="put a note at the top of a published record")
    s.add_argument("--record", required=True)
    s.add_argument("--prepend", required=True, help="an HTML file with the note")
    s.add_argument("--publish", action="store_true", help="publish the edit")
    args = ap.parse_args()
    try:
        token = read_token(Path(args.token_file or TOKEN_FILES[args.sandbox]))
        api = Api(args.api_url or HOSTS[args.sandbox], token)
        {"status": cmd_status, "new": cmd_new, "new-version": cmd_new_version,
         "edit-description": cmd_edit_description}[args.cmd](api, args)
    except Fail as exc:
        sys.exit(f"ERROR: {exc}")


if __name__ == "__main__":
    main()
