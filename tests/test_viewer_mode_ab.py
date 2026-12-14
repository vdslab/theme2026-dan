"""Regression tests confirming legacy Free-XY Mode A/B UI is retired from viewer_visnotes.

Free-XY (Mode B) was moved out of the VisNotes main scope, and redundant Mode A/B controls
were intentionally removed per user request. This test guards against accidental reintroduction
of legacy Mode A/B DOM elements or dead helper code while preserving all offline, 1-hop padding,
audit-seam, and role-compliance invariants.
"""

from __future__ import annotations

from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ViewerModeABRetirementTests(unittest.TestCase):
    def test_legacy_mode_ab_ui_and_dead_code_removed(self):
        html = (ROOT / "viewer_visnotes.html").read_text(encoding="utf-8")
        js = (ROOT / "viewer_visnotes.js").read_text(encoding="utf-8")

        retired_dom_ids = (
            "coopt-mode-section",
            "coopt-mode-title",
            "coopt-mode-group",
            "mode-btn-a",
            "mode-btn-b",
            "mode-btn-compare",
            "coopt-mode-hint",
            "label-ab-preset",
            "ab-preset-dataset",
            "load-ab-preset",
            "chip-mental-hints",
            "mental-hints-toggle",
            "label-mental-hints",
            "mode-diff-panel",
            "mode-diff-title",
            "mode-diff-body",
            "focus-align-panel",
            "mode-badge-a",
            "mode-badge-b",
        )
        for dom_id in retired_dom_ids:
            self.assertNotIn(f'id="{dom_id}"', html, f"Retired Mode A/B DOM id still present: {dom_id}")

        retired_js_symbols = (
            "MODE_AB_PRESETS",
            "normalizeCooptMode",
            "inferModeFromText",
            "inferViewMode",
            "computeABComparison",
            "computePillarLengthSum",
            "computeKnnPreservationForIndex",
            "cooptModeTitle",
            "modeDiffTitle",
        )
        for sym in retired_js_symbols:
            self.assertNotIn(sym, js, f"Retired Mode A/B dead code symbol still present in JS: {sym}")

    def test_offline_constraints_audit_seam_and_css_contracts_preserved(self):
        html = (ROOT / "viewer_visnotes.html").read_text(encoding="utf-8")
        js = (ROOT / "viewer_visnotes.js").read_text(encoding="utf-8")

        self.assertIn('data-theme="light"', html)
        self.assertRegex(html, r"#node-results\s*\{[^}]*height\s*:\s*6\.55rem")
        self.assertIsNone(
            re.search(r"^\s*select\s*\{[^}]*height\s*:", html, flags=re.MULTILINE),
            "Global select { height } must not exist",
        )

        self.assertNotRegex(html, r"https?://")
        self.assertNotIn("cdn.jsdelivr.net", html)
        self.assertNotIn("unpkg.com", html)

        external_js_urls = [
            u
            for u in re.findall(r"https?://[^\s\"'`<>)]+", js)
            if not re.match(r"^https?://(127\.0\.0\.1|localhost)", u)
        ]
        self.assertEqual(external_js_urls, [], f"External URLs found in viewer_visnotes.js: {external_js_urls}")
        self.assertNotIn("CDN", js)

        self.assertIn("const ONE_HOP_PAD = 0.02;", js)
        self.assertIn("const pad = ONE_HOP_PAD;", js)
        seam = "    const params = new URLSearchParams(window.location.search);"
        self.assertEqual(js.count(seam), 1, "Audit seam must appear exactly once in viewer_visnotes.js")


if __name__ == "__main__":
    unittest.main()
