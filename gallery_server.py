#!/usr/bin/env python3
import os, json, http.server, socketserver

PORT = 8899
ROOT = "/home/users/kstoreyf/quaia2.0/docs/plots"


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *a, **kw):
        super().__init__(*a, directory=ROOT, **kw)

    def do_GET(self):
        if self.path == "/list.json":
            files = []
            for name in os.listdir(ROOT):
                if name.lower().endswith(".png"):
                    p = os.path.join(ROOT, name)
                    files.append((os.path.getmtime(p), name))
            files.sort(reverse=True)
            body = json.dumps([n for _, n in files]).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        else:
            super().do_GET()

    def log_message(self, fmt, *args):
        pass


socketserver.ThreadingTCPServer.allow_reuse_address = True
with socketserver.ThreadingTCPServer(("0.0.0.0", PORT), Handler) as httpd:
    print("hostname=%s port=%d serving=%s" % (os.popen("hostname").read().strip(), PORT, ROOT), flush=True)
    httpd.serve_forever()
