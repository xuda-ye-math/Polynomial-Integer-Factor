"""Serve only project files on loopback, under the GitHub Pages project prefix."""
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import argparse
import subprocess
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[2]
PREFIX = "/Polynomial-Integer-Factor/"
FILES = set(subprocess.check_output(
    ["git", "ls-files", "-z"], cwd=ROOT
).decode().split("\0"))
# Include new public source links, tables and tools before staging.
FILES.update(("LICENSE", "Codes/Prism/LICENSE", "Codes/releases/Prism-source.tar.gz"))
FILES.update("Codes/Prism/core/large/" + name for name in (
    "edf.hpp", "multi.hpp", "shrink.hpp", "stream.hpp"
))
FILES.update(("Report/data/means.csv", "Codes/Benchmarks/replay.py", "Codes/Benchmarks/summarize.py"))
# Also support previewing an uncommitted browser build.
FILES.update("Factor/" + name for name in (
    "index.html", "credits.html", "app.js", "polynomial.js", "worker.js",
    "factor.css", "prism.js", "prism.wasm", "chinese.css",
    "prism-mt.js", "prism-mt.wasm", "isolate.js",
))
FILES.update("Codes/Browser/" + name for name in (
    "bridge.cpp", "build.sh", "BUILD.md", "LICENSES.txt", "preview.py",
    "test.mjs", "browser-test.mjs", "timing.mjs"
))


class Handler(SimpleHTTPRequestHandler):
    extensions_map = {
        **SimpleHTTPRequestHandler.extensions_map, ".wasm": "application/wasm",
        ".js": "text/javascript", ".mjs": "text/javascript",
        ".md": "text/plain; charset=utf-8", ".txt": "text/plain; charset=utf-8",
        ".cpp": "text/plain; charset=utf-8", ".hpp": "text/plain; charset=utf-8",
        ".sh": "text/plain; charset=utf-8", ".inc": "text/plain; charset=utf-8",
    }

    def send_head(self):
        path = unquote(urlsplit(self.path).path)
        if path in ("/", PREFIX[:-1]):
            self.send_response(302)
            self.send_header("Location", PREFIX)
            self.end_headers()
            return
        if not path.startswith(PREFIX):
            return self.send_error(404)
        name = path[len(PREFIX):]
        if name == "" or name.endswith("/"):
            name += "index.html"
        if name not in FILES and name + "/index.html" in FILES:
            self.send_response(301)
            request = urlsplit(self.path)
            self.send_header("Location", request._replace(path=request.path + "/").geturl())
            self.end_headers()
            return
        if name not in FILES or name.startswith(".") or not (ROOT / name).resolve().is_relative_to(ROOT):
            return self.send_error(404)
        self.file = ROOT / name
        return super().send_head()

    def translate_path(self, path):
        return str(self.file)

    def list_directory(self, path):
        return self.send_error(404)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    with ThreadingHTTPServer(("127.0.0.1", args.port), Handler) as server:
        print(f"http://127.0.0.1:{server.server_port}{PREFIX}Factor/", flush=True)
        server.serve_forever()
