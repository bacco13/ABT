#!/usr/bin/env python3
"""Serve or export the PneumoVis tyre dashboard."""

import argparse
import csv
from functools import lru_cache
import gzip
import io
import json
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import math
import os
from pathlib import Path
import subprocess
import threading
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
ASSETS = Path(__file__).with_name("pneumovis")
MODELS = ("forma", "pneumos", "arcus", "corona")
SUPPLIED_CROWN_MODELS = ("arcus", "corona")
CONTROLS = {
    "psi": (25, 16, 35),
    "speed": (100, 20, 320),
    "load": (8, 1, 12),
    "camber": (0, -6, 6),
    "patch_alpha": (0, -8, 8),
    "grip": (1, .25, 4),
    "bend": (1, .25, 4),
    "yaw": (1, .25, 4),
    "lateral": (1, .25, 4),
    "vertical": (1, .25, 4),
}


def arguments(values):
    if not isinstance(values, dict) or set(values) - CONTROLS.keys():
        raise ValueError("Unknown dashboard control")
    result = []
    for key, (default, low, high) in CONTROLS.items():
        value = values.get(key, default)
        if type(value) not in (float, int) or not math.isfinite(value) or not low <= value <= high:
            raise ValueError(f"{key} must be between {low} and {high}")
        result.append(float(value))
    return tuple(result)


def find_plotly(explicit):
    candidates = [explicit, os.environ.get("PNEUMOVIS_PLOTLY_JS"),
                  "/usr/share/python3-plotly/plotly.js"]
    try:
        import plotly
        candidates.append(Path(plotly.__file__).parent / "package_data" / "plotly.min.js")
    except ImportError:
        pass
    for name in filter(None, candidates):
        path = Path(name).expanduser()
        if path.is_file():
            return path.read_text(encoding="utf-8")
    raise SystemExit("Install Python plotly or point --plotly-js to a local Plotly.js bundle.")


def build(offline):
    command = ["cargo", "build", "--release", "--example", "tyre_tools", "--message-format=json-render-diagnostics"]
    if offline:
        command.append("--offline")
    result = subprocess.run(command, cwd=ROOT, stdout=subprocess.PIPE, text=True, check=True)
    executable = None
    for line in result.stdout.splitlines():
        event = json.loads(line)
        if event["reason"] == "compiler-artifact" and event["target"]["name"] == "tyre_tools":
            executable = event.get("executable")
        elif event["reason"] == "compiler-message":
            print(event["message"].get("rendered") or "", end="")
    if not executable:
        raise RuntimeError("Cargo did not produce the tyre_tools executable")
    return Path(executable)


def parse_curves(payload):
    curves = {"front": {}, "rear": {}}
    gaps = 0
    for row in csv.DictReader(io.StringIO(payload), strict=True):
        point = [float(row[key]) if row[key] else None for key in ("x", "y", "a", "b")]
        if any(value is not None and not math.isfinite(value) for value in point):
            raise ValueError("Rust returned a non-finite curve sample")
        curves[row["axle"]].setdefault(row["series"], []).append(point)
        gaps += point[1] is None
    expected = {"fy", "fx", "cfy", "hfy", "outline", "pressure", "vertical", "patch"}
    for groups in curves.values():
        if not expected <= groups.keys():
            raise ValueError("Rust returned an incomplete dashboard data set")
    return curves, gaps


def dataset(binary, setup, model, scales):
    command = [str(binary), str(setup), model, *map(str, scales)]
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=120)
    if result.returncode:
        raise RuntimeError(result.stderr.strip()[-1000:] or "Rust tyre evaluation failed")
    curves, gaps = parse_curves(result.stdout)
    return dict(model=model, setup=setup.name, settings=dict(zip(CONTROLS, scales)),
                curves=curves, gaps=gaps)


def payload_json(value):
    # Make the JSON safe in an inline application/json script.
    return json.dumps(value, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")


def inline_script(source):
    return source.replace("</script", "<\\/script").replace("</SCRIPT", "<\\/SCRIPT")


def export(path, template, style, script, plotly, initial):
    page = template.replace('<link rel="stylesheet" href="/pneumovis.css">', f"<style>{style}</style>")
    page = page.replace('<script defer src="/plotly.js"></script>',
                        f"<script>{inline_script(plotly)}</script>")
    page = page.replace('<script defer src="/pneumovis.js"></script>', "")
    page = page.replace('id="pneumovis-data" type="application/json"></script>',
                        f'id="pneumovis-data" type="application/json">{payload_json(initial)}</script>')
    page = page.replace("</body>", f"<script>{inline_script(script)}</script></body>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(page, encoding="utf-8")
    print(path.resolve())


def serve(port, template, style, script, plotly, run):
    assets = {"/": ("text/html", template), "/pneumovis.css": ("text/css", style),
              "/pneumovis.js": ("text/javascript", script), "/plotly.js": ("text/javascript", plotly)}
    assets = {key: (kind, value.encode()) for key, (kind, value) in assets.items()}
    plotly_gzip = gzip.compress(assets["/plotly.js"][1], compresslevel=5)
    running = threading.Lock()

    class Handler(BaseHTTPRequestHandler):
        def reply(self, status, kind, body, compressed=False):
            self.send_response(status)
            self.send_header("Content-Type", f"{kind}; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("X-Content-Type-Options", "nosniff")
            if compressed:
                self.send_header("Content-Encoding", "gzip")
                self.send_header("Vary", "Accept-Encoding")
            self.end_headers()
            self.wfile.write(body)

        def json(self, status, payload):
            self.reply(status, "application/json", payload_json(payload).encode())

        def do_GET(self):
            path = urlsplit(self.path).path
            if path not in assets:
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            kind, body = assets[path]
            compress = path == "/plotly.js" and "gzip" in self.headers.get("Accept-Encoding", "")
            self.reply(HTTPStatus.OK, kind, plotly_gzip if compress else body, compress)

        def do_POST(self):
            if self.path != "/api/run":
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            if self.headers.get_content_type() != "application/json":
                self.json(HTTPStatus.UNSUPPORTED_MEDIA_TYPE, {"error": "Expected JSON controls"})
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if not 1 <= length <= 8192:
                    raise ValueError("Invalid control payload length")
                scales = arguments(json.loads(self.rfile.read(length)))
            except (ValueError, UnicodeError) as err:
                self.json(HTTPStatus.BAD_REQUEST, {"error": str(err)})
                return
            if not running.acquire(blocking=False):
                self.json(HTTPStatus.CONFLICT, {"error": "A tyre sweep is already running"})
                return
            try:
                self.json(HTTPStatus.OK, run(scales))
            except (ValueError, RuntimeError, subprocess.TimeoutExpired) as err:
                self.json(HTTPStatus.UNPROCESSABLE_ENTITY, {"error": str(err)})
            finally:
                running.release()

    with ThreadingHTTPServer(("127.0.0.1", port), Handler) as server:
        print(f"PneumoVis is available at http://127.0.0.1:{server.server_port}", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--setup", type=Path,
                        help="Vehicle setup JSON (defaults to the example for the selected model)")
    parser.add_argument("--model", choices=MODELS, default="forma",
                        help="Brush variant compatible with the setup (default: forma)")
    parser.add_argument("--port", type=int, default=8765,
                        help="Local server port (default: 8765)")
    parser.add_argument("--offline", action="store_true", help="Use Cargo's cached dependencies")
    parser.add_argument("--plotly-js", type=Path, help="Use a local Plotly.js bundle")
    parser.add_argument("--binary", type=Path, help="Use a previously compiled tyre_tools executable")
    parser.add_argument("--export", type=Path, metavar="HTML", help="Write a self-contained interactive snapshot")
    args = parser.parse_args()
    default_setup = ("examples/crown_tyre_setup.json" if args.model in SUPPLIED_CROWN_MODELS
                     else "setup_01.json")
    setup = (args.setup or ROOT / default_setup).resolve()
    if not setup.is_file():
        parser.error(f"setup file does not exist: {setup}")
    if args.binary is not None and not args.binary.is_file():
        parser.error(f"tyre_tools executable does not exist: {args.binary}")

    plotly = find_plotly(args.plotly_js)
    try:
        binary = args.binary.resolve() if args.binary else build(args.offline)
    except FileNotFoundError:
        parser.exit(1, "PneumoVis needs Cargo on PATH or a prebuilt --binary.\n")
    except subprocess.CalledProcessError:
        parser.exit(1, "PneumoVis could not build tyre_tools. See Cargo's output above.\n")
    template, style, script = [(ASSETS / filename).read_text(encoding="utf-8")
                               for filename in ("index.html", "pneumovis.css", "pneumovis.js")]

    @lru_cache(maxsize=12)
    def cached(scales, setup_revision):
        return dataset(binary, setup, args.model, scales)

    def run(scales):
        return cached(scales, setup.stat().st_mtime_ns)

    if args.export:
        export(args.export, template, style, script, plotly, run(arguments({})))
    else:
        serve(args.port, template, style, script, plotly, run)


if __name__ == "__main__":
    main()
