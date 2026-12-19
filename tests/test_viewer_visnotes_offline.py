"""Tests for offline Three.js bundling and 1-hop padding consistency in viewer_visnotes."""

from __future__ import annotations

import json
from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ViewerOfflineAndConsistencyTests(unittest.TestCase):
    def test_viewer_html_uses_local_vendor_three_importmap_without_cdn(self):
        html = (ROOT / "viewer_visnotes.html").read_text(encoding="utf-8")
        self.assertNotIn("cdn.jsdelivr.net", html)
        self.assertNotIn("unpkg.com", html)
        self.assertNotRegex(html, r"https?://")

        match = re.search(
            r'<script\s+type="importmap">\s*(\{.*?\})\s*</script>',
            html,
            flags=re.DOTALL,
        )
        self.assertIsNotNone(match, "importmap script block not found")
        importmap = json.loads(match.group(1))
        imports = importmap["imports"]
        self.assertEqual(imports["three"], "./vendor/three/build/three.module.js")
        self.assertEqual(imports["three/addons/"], "./vendor/three/examples/jsm/")

        three_mod = (ROOT / imports["three"].lstrip("./")).resolve()
        three_core = (ROOT / "vendor/three/build/three.core.js").resolve()
        orbit = (ROOT / imports["three/addons/"].lstrip("./") / "controls/OrbitControls.js").resolve()
        pkg_json = ROOT / "vendor/three/package.json"
        license_file = ROOT / "vendor/three/LICENSE"

        for path in (three_mod, three_core, orbit, pkg_json, license_file):
            self.assertTrue(path.is_file(), f"Missing vendored Three.js file: {path}")

        pkg = json.loads(pkg_json.read_text(encoding="utf-8"))
        self.assertEqual(pkg["name"], "three")
        self.assertEqual(pkg["version"], "0.180.0")

        three_mod_head = "\n".join(three_mod.read_text(encoding="utf-8").splitlines()[:20])
        self.assertIn("./three.core.js", three_mod_head)
        orbit_head = "\n".join(orbit.read_text(encoding="utf-8").splitlines()[:20])
        self.assertIn("from 'three'", orbit_head)

    def test_viewer_js_padding_and_offline_message(self):
        js = (ROOT / "viewer_visnotes.js").read_text(encoding="utf-8")
        self.assertIn("const ONE_HOP_PAD = 0.02;", js)
        self.assertIn("const pad = ONE_HOP_PAD;", js)
        self.assertNotIn("CDN", js)
        self.assertIn('import("three")', js)
        self.assertIn('import("three/addons/controls/OrbitControls.js")', js)
        self.assertIn("nodeXYAtLayer(this.data, node, level)", js)
        self.assertIn("[(pt.x - this.bounds.midX) / this.bounds.span, (pt.y - this.bounds.midY) / this.bounds.span]", js)
        self.assertIn("this.xy = (node, level = null) => this.xyAtLayer(node, level);", js)

    def test_viewer_relative_asset_paths_resolve_inside_repo_root(self):
        html = (ROOT / "viewer_visnotes.html").read_text(encoding="utf-8")
        self.assertIn('<script type="module" src="viewer_visnotes.js"></script>', html)
        self.assertTrue((ROOT / "viewer_visnotes.js").is_file())
        # Verify no unexpected remote dependencies in vendored JS heads
        for rel in (
            "vendor/three/build/three.module.js",
            "vendor/three/build/three.core.js",
            "vendor/three/examples/jsm/controls/OrbitControls.js",
        ):
            text = (ROOT / rel).read_text(encoding="utf-8")
            self.assertNotIn("cdn.jsdelivr.net", text)


if __name__ == "__main__":
    unittest.main()
