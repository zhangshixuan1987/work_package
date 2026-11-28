"""Publish the notebook products under OUTPUT_ROOT on the NERSC web portal.

``build_index`` writes OUTPUT_ROOT/index.html: one section per group (enso/, stratosphere/, ...), one
collapsible block per notebook with its figures (thumbnails), animations, PDFs and data files.
``make_web_readable`` adds o+rX: with umask 007 the outputs are not served by the portal otherwise.
Notebooks call both through ``rc.publish_outputs(NOTEBOOK)`` in their last cell;
``scripts/make_output_index.py`` runs them for the whole tree. Folders starting with "_" or "." are
not indexed. Standard library only, so the script runs without the analysis environment.
"""
import html
import json
import stat
from datetime import datetime
from pathlib import Path

DIAG = Path(__file__).resolve().parents[1]
OUTPUT_ROOT = Path("/global/cfs/cdirs/e3sm/www/zhan391/e3sm-rtenso2026")
IMAGES = {".png", ".gif", ".jpg", ".jpeg", ".svg"}
VIDEOS = {".webm", ".mp4"}


def notebook_title(group, name):
    """First markdown heading of jupyter/<group>/<name>.ipynb, or the folder name."""
    path = DIAG / "jupyter" / group / f"{name}.ipynb"
    try:
        for cell in json.loads(path.read_text())["cells"]:
            if cell["cell_type"] == "markdown":
                for line in "".join(cell["source"]).splitlines():
                    if line.startswith("#"):
                        return line.lstrip("#").strip()
    except (OSError, ValueError, KeyError):
        pass
    return name


def size(path):
    n = path.stat().st_size
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024


def link(path, root, text=None):
    rel = path.relative_to(root).as_posix()
    return f'<a href="{html.escape(rel)}">{html.escape(text or path.name)}</a>'


def notebook_block(nb_dir, root, group):
    files = sorted(p for p in nb_dir.rglob("*") if p.is_file())
    if not files:
        return ""
    images = [p for p in files if p.suffix.lower() in IMAGES]
    videos = [p for p in files if p.suffix.lower() in VIDEOS]
    other = [p for p in files if p not in images and p not in videos]
    newest = datetime.fromtimestamp(max(p.stat().st_mtime for p in files)).strftime("%Y-%m-%d")
    title = notebook_title(group, nb_dir.name)
    out = [f'<details id="{group}-{nb_dir.name}"><summary><b>{html.escape(nb_dir.name)}</b> &mdash; '
           f'{html.escape(title)} <span class="meta">({len(images)} figures, {len(other)} files, '
           f'updated {newest})</span></summary>']
    if images:
        out.append('<div class="grid">')
        for p in images:
            rel = html.escape(p.relative_to(root).as_posix())
            out.append(f'<figure><a href="{rel}"><img loading="lazy" src="{rel}"></a>'
                       f'<figcaption>{html.escape(p.name)}</figcaption></figure>')
        out.append("</div>")
    if videos:
        out.append("<p><b>Videos:</b> " + " &middot; ".join(link(p, root) for p in videos) + "</p>")
    if other:
        out.append("<table><tr><th>File</th><th>Size</th></tr>")
        for p in other:
            out.append(f"<tr><td>{link(p, root, p.relative_to(nb_dir).as_posix())}</td>"
                       f"<td>{size(p)}</td></tr>")
        out.append("</table>")
    out.append("</details>")
    return "\n".join(out)


def make_web_readable(path, recursive=True):
    """o+r on files, o+rx on directories, for path (and everything below it if recursive)."""
    path = Path(path)
    for p in [path, *(path.rglob("*") if recursive else ())]:
        mode = p.stat().st_mode
        want = mode | stat.S_IROTH | (stat.S_IXOTH if p.is_dir() else 0)
        if want != mode:
            p.chmod(want)


def build_index(root=OUTPUT_ROOT, verbose=True):
    root = Path(root)
    groups = sorted(d for d in root.iterdir() if d.is_dir() and not d.name.startswith(("_", ".")))
    toc, body = [], []
    for g in groups:
        nbs = sorted(d for d in g.iterdir() if d.is_dir())
        blocks = [b for b in (notebook_block(d, root, g.name) for d in nbs) if b]
        if not blocks:
            continue
        toc.append(f'<li><a href="#{g.name}">{g.name}/</a>: '
                   + ", ".join(f'<a href="#{g.name}-{d.name}">{d.name}</a>' for d in nbs) + "</li>")
        body.append(f'<h2 id="{g.name}">{g.name}/</h2>\n' + "\n".join(blocks))
    page = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>E3SM RTENSO2026 diagnostics</title>
<style>
body {{ font-family: sans-serif; margin: 1.5em; max-width: 1400px; }}
details {{ margin: .4em 0; border: 1px solid #ccc; border-radius: 4px; padding: .3em .6em; }}
summary {{ cursor: pointer; }} .meta {{ color: #777; font-size: .9em; }}
.grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(260px, 1fr)); gap: 10px; }}
figure {{ margin: 0; }} img {{ width: 100%; border: 1px solid #eee; }}
figcaption {{ font-size: .75em; word-break: break-all; }}
table {{ border-collapse: collapse; font-size: .85em; margin-top: .5em; }}
td, th {{ padding: 1px 8px; text-align: left; }}
</style></head><body>
<h1>E3SM RTENSO2026 diagnostics</h1>
<p class="meta">One folder per notebook in <code>e3sm_s2d_proc/diagnostic/jupyter/</code>
(<code>&lt;group&gt;/&lt;notebook&gt;/{{figures,data}}/</code>). Generated
{datetime.now():%Y-%m-%d %H:%M} by <code>util/output_index.py</code>.</p>
<ul>{''.join(toc)}</ul>
{''.join(body)}
</body></html>
"""
    (root / "index.html").write_text(page)
    (root / "index.html").chmod(0o664)
    if verbose:
        print(f"[INDEX] {root / 'index.html'}")
    return root / "index.html"
