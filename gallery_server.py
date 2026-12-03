#!/usr/bin/env python3
import os, json, http.server, socketserver
from html import escape

PORT = 8899
ROOT = "/home/users/kstoreyf/quaia2.0/docs"
PLOTS = os.path.join(ROOT, "plots")

os.chdir(ROOT)

_TAB_CSS = """
:root { --fg:#1a1a1a; --muted:#555; --accent:#0b5fff; --rule:#e5e5e5; }
* { box-sizing:border-box; }
body { margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; color:var(--fg); }
.wrap { max-width:920px; margin:0 auto; padding:2rem 1.5rem 4rem; }
header { border-bottom:1px solid var(--rule); margin-bottom:2rem; padding-bottom:1rem; }
header h1 { margin:0 0 0.25rem; font-size:1.75rem; }
header p { margin:0; color:var(--muted); }
.tabs { display:flex; gap:0.25rem; border-bottom:1px solid var(--rule); margin-bottom:1.5rem; }
.tab { padding:0.5rem 1rem; color:var(--muted); text-decoration:none; border-bottom:2px solid transparent; font-size:0.95rem; }
.tab.active { color:var(--fg); border-bottom-color:var(--accent); font-weight:600; }
.tab:hover { color:var(--fg); }
.grid { display:grid; grid-template-columns:repeat(3,1fr); gap:1rem; align-items:start; }
figure { margin:0; border:1px solid var(--rule); border-radius:4px; overflow:hidden; }
figure img { display:block; width:100%; height:auto; }
figcaption { font-size:0.8rem; color:var(--muted); padding:0.4rem 0.6rem; word-break:break-all; }
"""


def tabs(active):
    a_docs = ' class="active"' if active == "docs" else ""
    a_plots = ' class="active"' if active == "plots" else ""
    return (
        '<nav class="tabs">'
        f'<a href="/"{a_docs}>Docs</a>'
        f'<a href="/data.html">Data</a>'
        f'<a href="/plots"{a_plots}>All plots</a>'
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
<title>QUaIA 2.0 — all plots</title>
<style>{_TAB_CSS}</style></head><body>
<div class="wrap">
<header><h1>QUaIA 2.0 — plots</h1><p>{len(files)} figures, newest first</p></header>
{tabs("plots")}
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
        elif self.path in ("/", "/index.html", "/data.html"):
            fn = "index.html" if self.path in ("/", "/index.html") else "data.html"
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
