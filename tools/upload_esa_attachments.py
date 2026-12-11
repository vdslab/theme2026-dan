#!/usr/bin/env python3
"""Upload local image files to esa attachments via API v1 policies + S3 multipart POST.

Reads `ESA_ACCESS_TOKEN` from environment or repository-root `.env.esa.local`
(never prints or records the token value). Uses only the Python standard library.
"""

from __future__ import annotations

import argparse
from contextlib import closing
from datetime import datetime, timezone
import hashlib
from http.client import HTTPSConnection, HTTPException
import json
import mimetypes
import os
from pathlib import Path
from urllib.parse import urlsplit
import uuid

TEAM = "vdslab"
TOKEN_NAME = "ESA_ACCESS_TOKEN"
LOCAL_CONFIG = Path(__file__).resolve().parents[1] / ".env.esa.local"


def load_token() -> str:
    token = os.environ.get(TOKEN_NAME, "").strip()
    if token:
        return token
    try:
        lines = LOCAL_CONFIG.read_text(encoding="utf-8-sig").splitlines()
    except FileNotFoundError:
        return ""
    for line in lines:
        key, _, value = line.partition("=")
        if key.strip() == TOKEN_NAME:
            return value.strip()
    return ""


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def request_attachment_policy(team: str, filename: str, content_type: str, size: int, token: str) -> dict:
    body = json.dumps(
        {
            "type": content_type,
            "name": filename,
            "size": int(size),
        },
        ensure_ascii=False,
    ).encode("utf-8")
    headers = {
        "Authorization": f"Bearer {token}",
        "Content-Type": "application/json; charset=utf-8",
        "Accept": "application/json",
    }
    with closing(HTTPSConnection("api.esa.io", timeout=30)) as conn:
        conn.request("POST", f"/v1/teams/{team}/attachments/policies", body, headers)
        resp = conn.getresponse()
        raw = resp.read().decode("utf-8", errors="replace")
        if resp.status != 200:
            detail = raw
            try:
                parsed = json.loads(raw)
                detail = f"{parsed.get('error', '')}: {parsed.get('message', '')}".strip(": ")
            except Exception:
                detail = raw[:300]
            raise RuntimeError(f"esa policies API returned HTTP {resp.status}: {detail}")
        return json.loads(raw)


def _encode_multipart(form_fields: dict[str, str], filename: str, content_type: str, file_bytes: bytes) -> tuple[bytes, str]:
    boundary = f"----esaUpload{uuid.uuid4().hex}"
    chunks: list[bytes] = []
    # S3 requires all policy form fields BEFORE the file part.
    for key, value in form_fields.items():
        chunks.append(f"--{boundary}\r\n".encode("ascii"))
        chunks.append(f'Content-Disposition: form-data; name="{key}"\r\n\r\n'.encode("utf-8"))
        chunks.append(f"{value}\r\n".encode("utf-8"))

    safe_name = filename.replace('"', "_")
    chunks.append(f"--{boundary}\r\n".encode("ascii"))
    chunks.append(
        f'Content-Disposition: form-data; name="file"; filename="{safe_name}"\r\n'.encode("utf-8")
    )
    chunks.append(f"Content-Type: {content_type}\r\n\r\n".encode("utf-8"))
    chunks.append(file_bytes)
    chunks.append(b"\r\n")
    chunks.append(f"--{boundary}--\r\n".encode("ascii"))
    return b"".join(chunks), f"multipart/form-data; boundary={boundary}"


def upload_to_s3(endpoint: str, form_fields: dict[str, str], file_path: Path, content_type: str) -> int:
    parsed = urlsplit(endpoint)
    if parsed.scheme != "https" or not parsed.netloc:
        raise ValueError(f"Unexpected S3 endpoint URL: {endpoint!r}")
    path = parsed.path or "/"
    if parsed.query:
        path = f"{path}?{parsed.query}"

    file_bytes = file_path.read_bytes()
    body, mp_ct = _encode_multipart(form_fields, file_path.name, content_type, file_bytes)
    headers = {
        "Content-Type": mp_ct,
        "Content-Length": str(len(body)),
    }
    with closing(HTTPSConnection(parsed.netloc, timeout=120)) as conn:
        conn.request("POST", path, body, headers)
        resp = conn.getresponse()
        raw = resp.read().decode("utf-8", errors="replace")
        if resp.status not in (200, 201, 204):
            raise RuntimeError(f"S3 upload returned HTTP {resp.status}: {raw[:300]}")
        return resp.status


def upload_file(file_path: Path, *, team: str, token: str) -> dict:
    if not file_path.is_file():
        raise FileNotFoundError(f"File not found: {file_path}")
    size = file_path.stat().st_size
    content_type, _ = mimetypes.guess_type(file_path.name)
    if not content_type:
        content_type = "application/octet-stream"

    policy_resp = request_attachment_policy(team, file_path.name, content_type, size, token)
    attachment = policy_resp.get("attachment") or {}
    form_fields = policy_resp.get("form") or {}
    endpoint = attachment.get("endpoint")
    url = attachment.get("url")
    if not endpoint or not url or not isinstance(form_fields, dict):
        raise ValueError("Invalid esa attachment policy response structure.")

    s3_status = upload_to_s3(endpoint, form_fields, file_path, content_type)
    return {
        "name": file_path.name,
        "local_path": str(file_path),
        "content_type": content_type,
        "size_bytes": size,
        "sha256": _sha256_file(file_path),
        "s3_status": s3_status,
        "url": url,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path, help="Local image files to upload")
    parser.add_argument("--team", default=TEAM, help=f"esa team name (default: {TEAM})")
    parser.add_argument("--check-config", action="store_true", help="Check token presence offline")
    parser.add_argument("--output-json", type=Path, default=None, help="Optional JSON manifest output path")
    args = parser.parse_args(argv)

    try:
        token = load_token()
    except (OSError, UnicodeError):
        parser.exit(1, "Could not read .env.esa.local as UTF-8.\n")
    if not token:
        parser.exit(1, "Set ESA_ACCESS_TOKEN in .env.esa.local or the environment.\n")
    if args.check_config:
        print("ESA_ACCESS_TOKEN is set. No network request was sent.")
        return 0
    if not args.files:
        parser.error("Provide at least one file to upload (or --check-config).")

    records: list[dict] = []
    for fpath in args.files:
        try:
            rec = upload_file(fpath, team=args.team, token=token)
        except (OSError, HTTPException, RuntimeError, ValueError, KeyError) as exc:
            parser.exit(1, f"Failed uploading {fpath.name}: {exc}\n")
        records.append(rec)
        print(f"UPLOADED {rec['name']} -> {rec['url']} (HTTP {rec['s3_status']}, {rec['size_bytes']} bytes)", flush=True)

    if args.output_json is not None:
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": "esa_attachments_v1",
            "team": args.team,
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "attachments": records,
        }
        args.output_json.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"Saved attachment manifest: {args.output_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
