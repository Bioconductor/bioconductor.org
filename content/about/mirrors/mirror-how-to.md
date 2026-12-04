# How to mirror Bioconductor package repositories #

Mirror Bioconductor's package repositories if your users need frequent
local access to many packages, or can't reach bioconductor.org directly
(for example, from behind a firewall).

bioconductor.org publishes a **manifest**: a list of every file in the
current release and devel package repositories, with sizes and MD5s,
that any HTTP client can sync from. It replaces rsync over SSH from
`master.bioconductor.org`, which is being retired. **No credentials,
sign-up form or SSH key are needed.** You fetch the manifest, fetch the
files, recreate the symlinks and serve the tree.

> **Read this before running any sync command.** `packages/release/` and
> `packages/devel/` are not directories on bioconductor.org. The site
> resolves them on each request, and the object storage behind it has no
> symlinks. A sync scoped to `packages/release/` sees an empty listing
> rather than an error, and with `rclone sync` or `aws s3 sync --delete`
> an empty source **deletes your entire existing mirror to match it**.
> Always sync from the manifest, always `copy` rather than `sync`, and
> do a dry run first.

## Public and private mirrors

A mirror is public if it is listed on our [mirrors page](/about/mirrors/)
and offered by R's `chooseBioCmirror()`. Public mirrors must serve
HTTPS. To host one, fill out the
[public Bioc mirror request form](https://forms.gle/2BREvZfQfwgo2rSR6).
A private mirror needs no request: run the script below.

## What changed from rsync

| | Old | New |
|---|---|---|
| Source | `bioc-rsync@master.bioconductor.org` over SSH | `https://bioconductor.org/api/v1/manifest/index.json` over HTTPS |
| Access | SSH key, requested by form | none |
| Tool | `rsync -zrtlv --delete` | `rclone copy --files-from` |
| Symlinks | `release` and `devel`, made and updated by hand | listed in the manifest index; the script recreates them every run |
| Current version numbers | in the rsync paths | in `index.json`, read every run |

## The manifest

| Endpoint | Contents |
|---|---|
| `GET /api/v1/manifest/index.json` | which versions `release` and `devel` point at, the symlink map, the number of files in each manifest, generation time |
| `GET /api/v1/manifest/<version>/<repo>.tsv.gz` | `path`, `size`, `md5`: one file per line, tab-separated |

The repos are `bioc`, `data-annotation`, `data-experiment`, `workflows`
and `books`, for the current release and devel only. Only the manifest
names use a hyphen. The paths inside them are the usual
`packages/<version>/data/annotation/` and `.../data/experiment/`, so
`options(repos=)` and R's `etc/repositories` work unchanged. The
manifest is regenerated hourly; syncing daily is enough.

Older releases are not in the manifest. If you need them, ask through
the [site problem form](https://github.com/seandavi/bioc-infrastructure/issues/new?template=site-problem.yml).

## Choosing what to mirror

| Scope | Notes |
|---|---|
| `bioc` (`src/contrib`, `bin/windows`, `bin/macosx/*`) | Every mirror needs source. Binaries are comparable in size; skip them if your users build from source. |
| `data-annotation`, `data-experiment` | Large; change rarely. |
| `workflows`, `books` | Small. |

Release and devel together are roughly 320 GB. Check that you have the
space before you start.

## Running the sync

[`mirror-sync.sh`](https://seandavi.github.io/bioc-infrastructure/mirror-sync.sh)
is a short wrapper around `rclone copy`. It needs `bash`, `curl`,
`gunzip`, `jq` and [`rclone`](https://rclone.org/install/), and checks
for them before doing anything. It runs on Linux and macOS
(`brew install jq rclone`).

    curl -fsSLO https://seandavi.github.io/bioc-infrastructure/mirror-sync.sh
    chmod +x mirror-sync.sh
    DEST=/srv/bioc RCLONE_DRY_RUN=true ./mirror-sync.sh   # dry run first
    DEST=/srv/bioc ./mirror-sync.sh

`DEST` is the directory you serve as the site root. From cron, daily is
plenty:

    17 3 * * *  DEST=/srv/bioc /usr/local/bin/mirror-sync.sh >> /var/log/bioc-mirror-sync.log 2>&1

### What it does

1. **Reads `index.json`** for the current release and devel versions,
   every run. Nothing is pinned: at a release, the script follows the
   new version numbers by itself.
2. **Lists every file** in those versions' manifests for the repos you
   carry, then applies your `INCLUDE` and `EXCLUDE` patterns. A failed
   manifest download stops the run.
3. **Copies with `rclone copy --files-from`.** Only new and changed
   files are fetched, judged by size and modification time. rclone
   writes each file under a temporary name and renames it when it is
   complete, so your server never serves a half-written file.
4. **Recreates the symlinks** (`release`, `devel` and the R-version
   aliases inside `contrib/`). rclone can't make them, and without them
   URLs that go through them return 404 on your mirror.

**It never deletes.** Old package versions stay on disk until you remove
them. After each Bioconductor release, delete the retired version
yourself, e.g. `rm -rf /srv/bioc/packages/<old version>`; that also
clears the older tarballs that piled up while it was current.

### Settings

| Variable | Default | |
|---|---|---|
| `DEST` | (required) | Directory you serve as the site root. |
| `REPOS` | `bioc data-annotation data-experiment workflows books` | Which repositories to carry. |
| `INCLUDE` | everything | Extended regex; copy only paths that match. |
| `EXCLUDE` | nothing | Extended regex; skip paths that match. |
| `RCLONE_*` | | Any rclone setting, e.g. `RCLONE_TRANSFERS=16` for more parallel downloads. |

Patterns match the full path, e.g.
`packages/3.24/bioc/src/contrib/limma_4.0.0.tar.gz`. Source packages
only, no data repos:

    DEST=/srv/bioc REPOS="bioc workflows books" INCLUDE='/src/contrib/' ./mirror-sync.sh

The exit status is 0 when the run is done, and non-zero with a message
on stderr otherwise. A failed run has deleted nothing; rerun it.

### Without the script

You can run the script's steps by hand or adapt them. The part that
matters is the file list:

    curl -fsS https://bioconductor.org/api/v1/manifest/3.24/bioc.tsv.gz | gunzip | cut -f1 \
      | grep '/src/contrib/' > files.txt
    test -s files.txt
    rclone copy --http-url https://bioconductor.org :http: /srv/bioc --files-from files.txt --no-traverse

A bare `rclone sync` against a directory URL, the way `rsync` used to
work, isn't possible: the site serves no directory listings.

## Serving

Apache and nginx serve the tree as it is. Two things to get right:

- **Follow symlinks.** Apache needs `Options +FollowSymLinks` on the
  directory, or every `release/` URL returns 403.
- **Do not copy `.htaccess` from the old origin.** It redirects
  old-release traffic to the archive, which would send your users away
  from your own mirror.

Users point at your mirror as before:

    options(BioC_mirror = "https://mirror.example.org")
    BiocManager::install("GEOquery")

## Moving an existing rsync mirror

Point the script at the `DEST` you already serve and run it by hand the
first time. rsync kept the old server's timestamps, which differ from
the new site's, so the first run may download much of the tree again;
later runs fetch only what changed. If `packages/release` or
`packages/devel` is a real directory rather than a symlink, move it
aside first, or the script's link lands inside it. Nothing is deleted,
so files the old tree has that the manifest doesn't stay until you
remove them.

When you have switched, please tell us through the
[site problem form](https://github.com/seandavi/bioc-infrastructure/issues/new?template=site-problem.yml)
so we can close your rsync account.

## More detail

The [full mirror documentation](https://seandavi.github.io/bioc-infrastructure/mirror-how-to.html)
and the design notes in
[`MIRRORS.md`](https://github.com/seandavi/bioc-infrastructure/blob/main/packages/edge/MIRRORS.md)
explain how the manifest is built and why.
