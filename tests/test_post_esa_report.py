import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest import mock

from tools import post_esa_report


class _FakeHTTPResponse:
    def __init__(self, status, body=b""):
        self.status = status
        self._body = body if isinstance(body, bytes) else body.encode("utf-8")
        self._stream = io.BytesIO(self._body)

    def read(self, amt=None):
        return self._stream.read() if amt is None else self._stream.read(amt)


class _FakeConnection:
    def __init__(self, host, port=None, timeout=None, handler=None):
        self.host = host
        self.port = port
        self.timeout = timeout
        self._handler = handler
        self._last_response = None
        self.closed = False

    def request(self, method, path, body=None, headers=None):
        self._last_response = self._handler(self.host, self.port, method, path, body, headers or {})

    def getresponse(self):
        return self._last_response

    def close(self):
        self.closed = True


class TestPostEsaReportImages(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.report_dir = self.root / "results" / "experiments" / "exp01"
        self.figures_dir = self.report_dir / "figures"
        self.figures_dir.mkdir(parents=True)

        self.png_bytes_a = b"\x89PNG\r\n\x1a\nFAKE_PNG_A"
        self.png_bytes_b = b"\x89PNG\r\n\x1a\nFAKE_PNG_B"
        self.img_a = self.figures_dir / "overview.png"
        self.img_b = self.report_dir / "side_by_side.png"
        self.img_parent = self.root / "results" / "shared.svg"
        self.img_space = self.figures_dir / "my figure.png"

        self.img_a.write_bytes(self.png_bytes_a)
        self.img_b.write_bytes(self.png_bytes_b)
        self.img_parent.write_text("<svg></svg>", encoding="utf-8")
        self.img_space.write_bytes(self.png_bytes_a)

        self.report_path = self.report_dir / "report.md"

    def tearDown(self):
        self._tmp.cleanup()

    def test_find_local_images_resolves_relative_and_absolute_and_ignores_external_and_code(self):
        abs_path = self.img_b.resolve().as_posix()
        markdown = (
            "# Report\n\n"
            "![overview](figures/overview.png)\n"
            f"![abs]({abs_path} \"Absolute caption\")\n"
            "![parent](../../shared.svg)\n"
            "![space](<figures/my figure.png>)\n"
            "![http](http://example.com/a.png)\n"
            "![https](HTTPS://example.com/b.png)\n"
            "![data](data:image/png;base64,AAAA)\n"
            "![missing](figures/does_not_exist.png)\n"
            "```markdown\n"
            "![in_code](figures/overview.png)\n"
            "```\n"
        )

        found = post_esa_report.find_local_images(markdown, self.report_path)
        targets = [item[0] for item in found]
        resolved = [item[1] for item in found]

        self.assertEqual(
            targets,
            [
                "figures/overview.png",
                abs_path,
                "../../shared.svg",
                "figures/my figure.png",
            ],
        )
        self.assertEqual(
            resolved,
            [
                self.img_a.resolve(),
                self.img_b.resolve(),
                self.img_parent.resolve(),
                self.img_space.resolve(),
            ],
        )

    def test_duplicate_images_are_cached_and_uploaded_once(self):
        markdown = (
            "![first](figures/overview.png)\n"
            "![second](./figures/overview.png \"Same file\")\n"
            "![other](side_by_side.png)\n"
            "![ext](https://example.com/keep.png)\n"
        )
        calls = []

        def fake_uploader(path, token):
            calls.append((path, token))
            return f"https://img.esa.io/uploads/{path.name}"

        stderr_buf = io.StringIO()
        updated, summary = post_esa_report.process_markdown_images(
            markdown,
            self.report_path,
            "dummy-token-value",
            uploader=fake_uploader,
            warn_stream=stderr_buf,
            repo_root=self.root,
        )

        self.assertEqual(len(calls), 2)
        self.assertEqual(calls[0][0], self.img_a.resolve())
        self.assertEqual(calls[1][0], self.img_b.resolve())
        self.assertEqual(len(summary["uploaded"]), 2)
        self.assertEqual(len(summary["failed"]), 0)
        self.assertEqual(stderr_buf.getvalue(), "")

        self.assertIn("![first](https://img.esa.io/uploads/overview.png)", updated)
        self.assertIn('![second](https://img.esa.io/uploads/overview.png "Same file")', updated)
        self.assertIn("![other](https://img.esa.io/uploads/side_by_side.png)", updated)
        self.assertIn("![ext](https://example.com/keep.png)", updated)

    def test_mock_api_policy_and_s3_multipart_upload_and_markdown_replacement(self):
        requests_log = []

        def handler(host, port, method, path, body, headers):
            requests_log.append((host, method, path, body, headers))
            if host == "api.esa.io" and path == f"/v1/teams/{post_esa_report.TEAM}/attachments/policies":
                payload = json.loads(body.decode("utf-8"))
                self.assertEqual(headers["Authorization"], "Bearer dummy-token-value")
                self.assertEqual(payload["type"], "image/png")
                self.assertEqual(payload["name"], "overview.png")
                self.assertEqual(payload["size"], len(self.png_bytes_a))
                response_json = {
                    "attachment": {
                        "endpoint": "https://esa-storage.s3.ap-northeast-1.amazonaws.com",
                        "url": "https://img.esa.io/uploads/production/attachments/1/overview.png",
                    },
                    "form": {
                        "AWSAccessKeyId": "AKIAEXAMPLE",
                        "key": "uploads/production/attachments/1/overview.png",
                        "policy": "encoded-policy",
                        "signature": "encoded-signature",
                        "Content-Type": "image/png",
                        "acl": "public-read",
                    },
                }
                return _FakeHTTPResponse(200, json.dumps(response_json))

            if host == "esa-storage.s3.ap-northeast-1.amazonaws.com":
                self.assertEqual(method, "POST")
                self.assertEqual(path, "/")
                self.assertIn("multipart/form-data; boundary=", headers["Content-Type"])
                # S3 requires all form fields before the binary "file" field.
                key_pos = body.index(b'name="key"')
                policy_pos = body.index(b'name="policy"')
                file_pos = body.index(b'name="file"; filename="overview.png"')
                self.assertLess(key_pos, file_pos)
                self.assertLess(policy_pos, file_pos)
                self.assertIn(self.png_bytes_a, body[file_pos:])
                return _FakeHTTPResponse(204, b"")

            if host == "api.esa.io" and path == f"/v1/teams/{post_esa_report.TEAM}/posts":
                post_data = json.loads(body.decode("utf-8"))
                self.assertIn(
                    "![overview](https://img.esa.io/uploads/production/attachments/1/overview.png)",
                    post_data["post"]["body_md"],
                )
                return _FakeHTTPResponse(201, json.dumps({"url": "https://vdslab.esa.io/posts/9999"}))

            raise AssertionError(f"Unexpected request: {host} {method} {path}")

        def fake_https(host, port=None, timeout=None):
            return _FakeConnection(host, port=port, timeout=timeout, handler=handler)

        self.report_path.write_text(
            "# Exp 01\n\n![overview](figures/overview.png)\n\n## 結論と今後の展望\nDone.\n",
            encoding="utf-8",
        )

        stdout_buf = io.StringIO()
        stderr_buf = io.StringIO()
        with mock.patch.object(post_esa_report, "load_token", return_value="dummy-token-value"), \
                mock.patch.object(post_esa_report, "HTTPSConnection", side_effect=fake_https), \
                redirect_stdout(stdout_buf), \
                redirect_stderr(stderr_buf):
            post_esa_report.main([
                "--upload-images",
                "--title",
                "実験報告 exp01",
                "--report",
                str(self.report_path),
            ])

        self.assertEqual(stdout_buf.getvalue().strip(), "https://vdslab.esa.io/posts/9999")
        self.assertEqual(stderr_buf.getvalue(), "")
        self.assertEqual(len(requests_log), 3)

    def test_403_permission_error_falls_back_safely_and_still_posts(self):
        requests_log = []
        posted_markdown = {}
        secret_token = "secret-token-must-never-appear-in-logs"

        def handler(host, port, method, path, body, headers):
            requests_log.append((host, method, path))
            if path.endswith("/attachments/policies"):
                return _FakeHTTPResponse(403, json.dumps({"error": "forbidden"}))
            if path == f"/v1/teams/{post_esa_report.TEAM}/posts":
                posted_markdown["body_md"] = json.loads(body.decode("utf-8"))["post"]["body_md"]
                return _FakeHTTPResponse(201, json.dumps({"url": "https://vdslab.esa.io/posts/10001"}))
            raise AssertionError(f"Unexpected request: {host} {method} {path}")

        def fake_https(host, port=None, timeout=None):
            return _FakeConnection(host, port=port, timeout=timeout, handler=handler)

        self.report_path.write_text(
            "# Exp 01\n\n"
            "![overview](figures/overview.png)\n"
            "![second](side_by_side.png)\n\n"
            "## 結論と今後の展望\nSummary.\n",
            encoding="utf-8",
        )

        stdout_buf = io.StringIO()
        stderr_buf = io.StringIO()
        with mock.patch.object(post_esa_report, "load_token", return_value=secret_token), \
                mock.patch.object(post_esa_report, "REPO_ROOT", self.root), \
                mock.patch.object(post_esa_report, "HTTPSConnection", side_effect=fake_https), \
                redirect_stdout(stdout_buf), \
                redirect_stderr(stderr_buf):
            post_esa_report.main([
                "--upload-images",
                "--title",
                "実験報告 exp01",
                "--report",
                str(self.report_path),
            ])

        self.assertEqual(stdout_buf.getvalue().strip(), "https://vdslab.esa.io/posts/10001")
        stderr_text = stderr_buf.getvalue()
        self.assertIn("403", stderr_text)
        self.assertIn("Warning:", stderr_text)
        self.assertNotIn(secret_token, stderr_text)

        # Only 1 policy attempt (second image skipped after 403) + 1 post request.
        self.assertEqual(len(requests_log), 2)

        body_md = posted_markdown["body_md"]
        self.assertNotIn(secret_token, body_md)
        self.assertIn(
            "![overview](figures/overview.png)（ローカル画像保存先: `results/experiments/exp01/figures/overview.png`）",
            body_md,
        )
        self.assertIn(
            "![second](side_by_side.png)（ローカル画像保存先: `results/experiments/exp01/side_by_side.png`）",
            body_md,
        )
        self.assertTrue(body_md.rstrip().endswith("Summary."))

    def test_strict_images_aborts_on_upload_failure_without_posting(self):
        requests_log = []

        def handler(host, port, method, path, body, headers):
            requests_log.append((host, method, path))
            if path.endswith("/attachments/policies"):
                return _FakeHTTPResponse(403, json.dumps({"error": "forbidden"}))
            raise AssertionError("Post API must not be called when --strict-images fails.")

        def fake_https(host, port=None, timeout=None):
            return _FakeConnection(host, port=port, timeout=timeout, handler=handler)

        self.report_path.write_text("# Exp 01\n\n![overview](figures/overview.png)\n", encoding="utf-8")

        stderr_buf = io.StringIO()
        with mock.patch.object(post_esa_report, "load_token", return_value="dummy-token-value"), \
                mock.patch.object(post_esa_report, "HTTPSConnection", side_effect=fake_https), \
                redirect_stderr(stderr_buf):
            with self.assertRaises(SystemExit) as ctx:
                post_esa_report.main([
                    "--upload-images",
                    "--strict-images",
                    "--title",
                    "実験報告 exp01",
                    "--report",
                    str(self.report_path),
                ])

        self.assertEqual(ctx.exception.code, 1)
        self.assertEqual(len(requests_log), 1)
        self.assertIn("403", stderr_buf.getvalue())

    def test_s3_upload_error_falls_back_for_failed_image_and_uploads_other_images(self):
        markdown = (
            "![first](figures/overview.png)\n"
            "![second](side_by_side.png)\n"
        )
        attempts = []

        def partial_uploader(path, token):
            attempts.append(path.name)
            if path.name == "overview.png":
                raise post_esa_report.AttachmentUploadError(
                    "Attachment upload endpoint returned HTTP 500.",
                    status_code=500,
                )
            return f"https://img.esa.io/uploads/{path.name}"

        stderr_buf = io.StringIO()
        updated, summary = post_esa_report.process_markdown_images(
            markdown,
            self.report_path,
            "dummy-token-value",
            strict=False,
            uploader=partial_uploader,
            warn_stream=stderr_buf,
            repo_root=self.root,
        )

        self.assertEqual(attempts, ["overview.png", "side_by_side.png"])
        self.assertEqual(len(summary["failed"]), 1)
        self.assertEqual(len(summary["uploaded"]), 1)
        self.assertIn("500", stderr_buf.getvalue())
        self.assertIn(
            "![first](figures/overview.png)（ローカル画像保存先: `results/experiments/exp01/figures/overview.png`）",
            updated,
        )
        self.assertIn("![second](https://img.esa.io/uploads/side_by_side.png)", updated)

    def test_strict_images_requires_upload_images_flag(self):
        stderr_buf = io.StringIO()
        with redirect_stderr(stderr_buf):
            with self.assertRaises(SystemExit) as ctx:
                post_esa_report.main([
                    "--strict-images",
                    "--title",
                    "実験報告 exp01",
                    "--report",
                    str(self.report_path),
                ])
        self.assertEqual(ctx.exception.code, 2)
        self.assertIn("--strict-images requires --upload-images", stderr_buf.getvalue())

    def test_default_behavior_without_upload_images_does_not_call_attachment_api(self):
        posted = {}

        def handler(host, port, method, path, body, headers):
            if "attachments" in path:
                raise AssertionError("Attachments API must not be called without --upload-images.")
            posted["body_md"] = json.loads(body.decode("utf-8"))["post"]["body_md"]
            return _FakeHTTPResponse(201, json.dumps({"url": "https://vdslab.esa.io/posts/10002"}))

        def fake_https(host, port=None, timeout=None):
            return _FakeConnection(host, port=port, timeout=timeout, handler=handler)

        original_md = "# Exp 01\n\n![overview](figures/overview.png)\n"
        self.report_path.write_text(original_md, encoding="utf-8")

        stdout_buf = io.StringIO()
        with mock.patch.object(post_esa_report, "load_token", return_value="dummy-token-value"), \
                mock.patch.object(post_esa_report, "HTTPSConnection", side_effect=fake_https), \
                redirect_stdout(stdout_buf):
            post_esa_report.main([
                "--title",
                "実験報告 exp01",
                "--report",
                str(self.report_path),
            ])

        self.assertEqual(stdout_buf.getvalue().strip(), "https://vdslab.esa.io/posts/10002")
        self.assertEqual(posted["body_md"], original_md)

    def test_check_config_remains_offline(self):
        stdout_buf = io.StringIO()
        with mock.patch.object(post_esa_report, "load_token", return_value="dummy-token-value"), \
                mock.patch.object(
                    post_esa_report,
                    "HTTPSConnection",
                    side_effect=AssertionError("Network must not be used during --check-config"),
                ), \
                redirect_stdout(stdout_buf):
            post_esa_report.main(["--check-config"])

        self.assertIn("ESA_ACCESS_TOKEN is set.", stdout_buf.getvalue())


if __name__ == "__main__":
    unittest.main()
