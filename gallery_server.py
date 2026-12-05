#!/usr/bin/env python3
import os, json, http.server, socketserver
from html import escape

PORT = 8899
ROOT = "/home/users/kstoreyf/quaia2.0/docs"
PLOTS = os.path.join(ROOT, "plots")

os.chdir(ROOT)

_TAB_CSS = """
:root { --fg:#1a1a1a; --muted:#555; --accent:#0b5fff; --rule:#e5e5e5; --bg:#ffffff; }
* { box-sizing:border-box; }
body { margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; color:var(--fg); background:var(--bg); line-height:1.6; }
.wrap { max-width:920px; margin:0 auto; padding:2rem 1.5rem 4rem; }
header { border-bottom:1px solid var(--rule); margin-bottom:2rem; padding-bottom:0.5rem; }
header h1 { margin:0 0 0.25rem; font-size:1.75rem; }
header p { margin:0; color:var(--muted); }
.page-title { font-size:1.4rem; margin:0 0 0.25rem; border-bottom:none; padding-bottom:0; }
.subtitle { color:var(--muted); margin:0 0 1.5rem; }
.tabs { display:flex; gap:0.4rem; flex-wrap:wrap; border-bottom:1px solid var(--rule); margin-bottom:1.5rem; padding-bottom:0.75rem; }
.tab { padding:0.4rem 1.1rem; color:var(--muted); text-decoration:none; font-size:0.95rem; border:1px solid var(--rule); border-radius:999px; }
.tab.active { color:#fff; background:var(--accent); border-color:var(--accent); font-weight:600; }
.tab:hover { color:var(--accent); border-color:var(--accent); }
.grid { display:grid; grid-template-columns:repeat(3,1fr); gap:1rem; align-items:start; }
figure { margin:0; border:1px solid var(--rule); border-radius:4px; overflow:hidden; }
figure img { display:block; width:100%; height:auto; }
figcaption { font-size:0.8rem; color:var(--muted); padding:0.4rem 0.6rem; word-break:break-all; }
"""


def tabs(active):
    def cls(name):
        return ' class="tab active"' if active == name else ' class="tab"'
    return (
        '<nav class="tabs">'
        f'<a{cls("docs")} href="/">Quaia 2.0.0</a>'
        f'<a{cls("explorations")} href="/explorations.html">Explorations</a>'
        f'<a{cls("data")} href="/data.html">Data</a>'
        f'<a{cls("spherex")} href="/spherex.html">SPHEREx × Quaia</a>'
        f'<a{cls("plots")} href="/plots">All plots</a>'
        "</nav>"
    )


def list_plots():
    files = []
    for name in os.listdir(PLOTS):
        if name.lower().endswith(".png"):
            files.append((os.path.getmtime(os.path.join(PLOTS, name)), name))
    files.sort(reverse=True)
    return files


def plots_html():
    files = list_plots()
    items = []
    for _mtime, name in files:
        items.append(
            f'<figure><a href="/plots/{escape(name)}"><img src="/plots/{escape(name)}" '
            f'loading="lazy" alt="{escape(name)}"></a><figcaption>{escape(name)}</figcaption></figure>'
        )
    body = "\n".join(items) if items else "<p>No plots yet.</p>"
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Quaia 2.0 — all plots</title>
<style>{_TAB_CSS}</style></head><body>
<div class="wrap">
<header><h1>Quasars with Gaia DR4</h1></header>
{tabs("plots")}
<h2 class="page-title">All plots</h2>
<p class="subtitle">{len(files)} figures, newest first</p>
<div class="grid">{body}</div>
</div>
</body></html>"""


def local_html(fn):
    """Serve a static page with the local-only 'All plots' tab injected."""
    with open(os.path.join(ROOT, fn)) as f:
        html = f.read()
    # Insert the All plots tab into the first <nav class="tabs"> (the top nav).
    return html.replace('  </nav>',
                        '    <a class="tab" href="/plots">All plots</a>\n  </nav>',
                        1)


class Handler(http.server.SimpleHTTPRequestHandler):
    def do_GET(self):
        if self.path in ("/plots", "/plots.html"):
            body = plots_html().encode()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        elif self.path in ("/", "/index.html", "/data.html", "/explorations.html", "/spherex.html"):
            if self.path in ("/", "/index.html"):
                fn = "index.html"
            elif self.path == "/data.html":
                fn = "data.html"
            elif self.path == "/explorations.html":
                fn = "explorations.html"
            else:
                fn = "spherex.html"
            body = local_html(fn).encode()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        else:
            super().do_GET()

    def log_message(self, fmt, *args):
        pass


socketserver.ThreadingTCPServer.allow_reuse_address = True
httpd = socketserver.ThreadingTCPServer(("0.0.0.0", PORT), Handler)
print("hostname=%s port=%d serving=%s" % (os.popen("hostname").read().strip(), PORT, ROOT), flush=True)
httpd.serve_forever()
