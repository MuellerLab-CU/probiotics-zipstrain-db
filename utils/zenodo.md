# Publishing a database on Zenodo

`zenodo.py` puts a checked database on Zenodo: the first version of a new
record, or a new version of an existing one. Files are uploaded from the
machine that holds the build, so nothing has to be downloaded first. It is
not part of the workflow: publishing is public and
permanent, so it is run by hand after the build has passed `dbcheck`.

**Every command stops at a private draft.** You read the draft on the
website and press Publish yourself. A draft can be deleted; a published
version cannot. `--publish` exists but is not the intended use.

## Setup, once

```bash
conda env create -f zenodo.yaml        # python only; the script uses the standard library
conda activate zenodo
```

Token: on zenodo.org, Account → Applications → Personal access tokens, with
the scopes **`deposit:write`** and **`deposit:actions`**. Put the token alone,
on one line, in `~/.zenodo_api` (with an editor, so it stays out of your
shell history), then:

```bash
chmod 600 ~/.zenodo_api                # the script refuses a file others can read
```

`--sandbox` uses sandbox.zenodo.org and `~/.zenodo_sandbox_api`. The sandbox
needs its own account and token, and its DOIs are not real.
`--token-file PATH` overrides either file.

Run on a machine with internet access (on CURC Alpine, a login node).

## Commands

```bash
python utils/zenodo.py status --record ID
python utils/zenodo.py new --db <build>/database/<name>-v<version> --metadata config/zenodo/metadata.json
python utils/zenodo.py new-version --record ID --db <build>/database/<name>-v<version>
python utils/zenodo.py edit-description --record ID --prepend note.html
```

**`status`** reads only. It shows the record, its latest version, its files
with md5s, and any open draft. Use it first, to check the token.

**`new`** makes the first version of a new record (a new database, e.g. a
new taxon). Copy `config/zenodo/metadata.json`, replace every `CHANGE_ME`
(title, a taxon keyword) and check the authors, license and related links;
the script refuses a file that still has `CHANGE_ME`, lacks a required field,
or sets `version`, `publication_date` or `description`, which it sets
itself. It runs the same database checks as `new-version` (1 below), creates
a draft and prints its id **first**, then does steps 4–6. If a run stops part
way, rerun with `--draft ID` to continue in that draft rather than create a
second record. After publishing, every later version uses `new-version`
with the published record's id.

**`new-version`** makes the next version. `ID` is the **latest** published
version's record id (not the concept id). In order, it:

1. checks the database:
   - `<build>/dbcheck.txt` says every check passed on this database, and is
     newer than its `CHECKSUMS`;
   - `SHA256SUMS` matches the archive;
   - the folder name is the manifest's `<database_name>-v<version>`;
2. refuses unless `ID` is the latest version and the new version is newer;
3. opens a new-version draft, which copies the record's metadata and files;
4. sets `version` (from the manifest), `publication_date` (today) and the
   description (below), and keeps everything else (title, authors, license,
   keywords, related links) from the record;
5. replaces the files with `<name>-v<version>.tar.zst`, `SHA256SUMS` and
   `manifest.tsv`, and checks each md5 against what Zenodo received;
6. reads the draft back and prints a review block of what it now holds, then
   the draft link.

If it stops part way, run it again: Zenodo allows one open draft per record,
and the script continues in it. It refuses a draft that is not its own.

**`edit-description`** puts an HTML note at the top of a published record's
description, for example on the old version:
`<p><b>Superseded by v1.0.2.</b> …</p>`. Files and DOI are unchanged. It
refuses if the note is already there. The edit stays open until you publish
or discard it on the website.

## The description and metadata

`config/zenodo/description.html` is a template. `{key}` is replaced by the
manifest's value, so counts and versions cannot disagree with the database;
a key the manifest lacks stops the script. `new-version` prints the filled
text before uploading. Edit the template for wording; anything changed on the
draft page before publishing is kept too. Both the template and
`metadata.json` describe *Bifidobacterium*; a new taxon needs its own wording.

## After publishing

1. Note the new DOI and record URL.
2. Add the version's row to bifido-typer's registry
   (`src/bifido_typer/data/databases.tsv`): name, version, archive URL,
   sha256 from `SHA256SUMS`, zipstrain version, DOI.
3. Optionally mark the previous version with `edit-description`. Zenodo
   already shows a "newer version" banner on old versions.
