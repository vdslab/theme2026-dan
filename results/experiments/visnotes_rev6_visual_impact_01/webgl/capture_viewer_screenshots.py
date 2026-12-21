"""Headless WebGL2 (ANGLE/SwiftShader) studio captures of viewer_visnotes.html on Rev.6 production layouts.

Usage: python capture_viewer_screenshots.py [shot_name.png ...]
All layouts are read-only inputs from results/experiments/visnotes_rev6_final_01/layouts/.
"""
import functools
import http.server
from pathlib import Path
import socketserver
import subprocess
import sys
import threading
import time

ROOT = Path(r"c:\Users\shink\evico\layered-hyper-graph-visualization")
OUT_DIR = Path(r"C:\Users\shink\.gemini\antigravity-cli\brain\510a31be-cc87-481c-87db-22f690fdfb50")
CHROME = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
if not Path(CHROME).is_file():
    CHROME = r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"

F = "results/experiments/visnotes_rev6_final_01/layouts"
V = "viewer_visnotes.html?hud=0&ghost=1"
TVCG_HERO = "12,1,755,162"
TVCG_CW = "27,10,181,29,686,282,232,44"
TPAMI_HERO = "1314,510,692"
VIS_HERO = "449,858,2736"

SHOTS = [
    ("impact_tvcg_s1_vs_s2_az70.png",
     f"{V}&a={F}/dblp_tvcg/proposed_vertical_seed0.json&b={F}/dblp_tvcg/proposed_selective_oblique_seed0.json"
     f"&hero={TVCG_HERO}&heroframe=1&zoom=0.85&pierce=1&az=70&el=26"),
    ("impact_tvcg_s2_vs_unconstrained_cobweb.png",
     f"{V}&a={F}/dblp_tvcg/proposed_selective_oblique_seed0.json&b={F}/dblp_tvcg/unconstrained_oblique_seed0.json"
     f"&hero={TVCG_CW}&herocolor_b=c2410c&ctxpillars=0.8&heroframe=1&zoom=0.95&pierce=0&az=35&el=26"),
    ("impact_tpami_s1_vs_s2_az95.png",
     f"{V}&a={F}/dblp_tpami_2020/proposed_vertical_seed0.json&b={F}/dblp_tpami_2020/proposed_selective_oblique_seed0.json"
     f"&hero={TPAMI_HERO}&framehero=1314&heroframe=1&zoom=0.62&pierce=1&az=95&el=26"),
    ("impact_tpami_s2_context_az230.png",
     f"{V}&a={F}/dblp_tpami_2020/proposed_selective_oblique_seed0.json&hero={TPAMI_HERO}&pierce=1&zoom=1.45&az=230&el=26"),
    ("impact_vispub_s2_context_az215.png",
     f"{V}&a={F}/vispubdata_2010_2021_lcc/proposed_selective_oblique_seed0.json&hero={VIS_HERO}&pierce=1&zoom=1.45&az=215&el=26"),
    ("impact_tvcg_s2_focus_v12_az230.png",
     f"viewer_visnotes.html?hud=0&lang=en&ctxpillars=0&a={F}/dblp_tvcg/proposed_selective_oblique_seed0.json"
     f"&style=focus&vertex=12&focuszoom=1&az=230&el=26"),
]


class QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, format, *args):
        pass


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    handler = functools.partial(QuietHandler, directory=str(ROOT))
    with socketserver.TCPServer(("127.0.0.1", 0), handler) as httpd:
        port = httpd.server_address[1]
        threading.Thread(target=httpd.serve_forever, daemon=True).start()
        try:
            targets = set(sys.argv[1:])
            for filename, query in SHOTS:
                if targets and filename not in targets:
                    continue
                out_path = OUT_DIR / filename
                cmd = [
                    CHROME, "--headless=new", "--no-sandbox", "--disable-gpu-sandbox", "--enable-webgl",
                    "--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
                    "--ignore-gpu-blocklist", "--window-size=1600,1000", "--force-device-scale-factor=1.5",
                    "--hide-scrollbars", "--virtual-time-budget=12000", f"--screenshot={out_path}",
                    f"http://127.0.0.1:{port}/{query}",
                ]
                t0 = time.time()
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60, check=False)
                size = out_path.stat().st_size if out_path.is_file() else 0
                print(f"{filename}: rc={proc.returncode} size={size}B time={time.time() - t0:.1f}s")
                if proc.returncode != 0 or size == 0:
                    print("STDERR:", proc.stderr[-800:])
        finally:
            httpd.shutdown()


if __name__ == "__main__":
    main()
