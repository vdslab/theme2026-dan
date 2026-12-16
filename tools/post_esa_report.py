import argparse
import json
import mimetypes
import os
import re
import sys
import uuid
from contextlib import closing
from http.client import HTTPConnection, HTTPException, HTTPSConnection
from pathlib import Path
from urllib.parse import unquote, urlsplit


TEAM = "vdslab"
CATEGORY = "ゼミ/大学院/dan"
TOKEN_NAME = "ESA_ACCESS_TOKEN"
REPO_ROOT = Path(__file__).resolve().parents[1]
LOCAL_CONFIG = REPO_ROOT / ".env.esa.local"

IMAGE_MIME_TYPES = {
    ".png": "image/png",
    ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg",
    ".gif": "image/gif",
    ".webp": "image/webp",
    ".svg": "image/svg+xml",
    ".bmp": "image/bmp",
    ".tif": "image/tiff",
    ".tiff": "image/tiff",
}

_FENCE_OPEN_RE = re.compile(r"^[ ]{0,3}(`{3,}|~{3,})")
_EXTERNAL_URI_RE = re.compile(r"^(?:https?://|data:)", re.IGNORECASE)
IMAGE_LINK_RE = re.compile(
    r"!\[(?P<alt>(?:\\.|[^\]\r\n])*)\]\("
    r"(?P<ws_before>[ \t]*)"
    r"(?:<(?P<angle_target>[^>\r\n]+)>|(?P<plain_target>[^\s)\r\n]+))"
    r"(?P<tail>(?:[ \t]+(?:\"[^\"]*\"|'[^']*'))?[ \t]*)"
    r"\)"
)


class AttachmentUploadError(RuntimeError):
    """Raised when uploading a local image via esa Attachments API fails."""

    def __init__(self, message, status_code=None):
        super().__init__(message)
        self.status_code = status_code


def load_token():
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


def guess_content_type(file_path):
    suffix = Path(file_path).suffix.lower()
    if suffix in IMAGE_MIME_TYPES:
        return IMAGE_MIME_TYPES[suffix]
    guessed, _ = mimetypes.guess_type(str(file_path))
    return guessed or "application/octet-stream"


def is_external_image_target(target):
    return bool(_EXTERNAL_URI_RE.match(target.strip()))


def resolve_local_image_path(target, base_dir):
    raw = target.strip()
    if not raw or is_external_image_target(raw):
        return None

    candidates = [raw]
    unquoted = unquote(raw)
    if unquoted != raw:
        candidates.append(unquoted)

    for candidate in candidates:
        path = Path(candidate)
        if not path.is_absolute():
            path = base_dir / path
        try:
            resolved = path.resolve()
            if resolved.is_file():
                return resolved
        except OSError:
            continue
    return None


def _split_fenced_code_blocks(markdown):
    chunks = []
    buf = []
    in_fence = False
    fence_char = ""
    fence_len = 0

    for line in markdown.splitlines(keepends=True):
        if not in_fence:
            match = _FENCE_OPEN_RE.match(line)
            if match:
                if buf:
                    chunks.append(("".join(buf), False))
                    buf = []
                in_fence = True
                fence_token = match.group(1)
                fence_char = fence_token[0]
                fence_len = len(fence_token)
                buf.append(line)
            else:
                buf.append(line)
        else:
            buf.append(line)
            close_match = re.match(
                rf"^[ ]{{0,3}}{re.escape(fence_char)}{{{fence_len},}}[ \t]*\r?\n?$",
                line,
            )
            if close_match:
                chunks.append(("".join(buf), True))
                buf = []
                in_fence = False
                fence_char = ""
                fence_len = 0

    if buf:
        chunks.append(("".join(buf), in_fence))
    return chunks


def find_local_images(markdown, report_path):
    base_dir = Path(report_path).resolve().parent
    found = []
    for chunk, is_code in _split_fenced_code_blocks(markdown):
        if is_code:
            continue
        for match in IMAGE_LINK_RE.finditer(chunk):
            raw_target = match.group("angle_target") or match.group("plain_target")
            resolved = resolve_local_image_path(raw_target, base_dir)
            if resolved is not None:
                found.append((raw_target, resolved))
    return found


def encode_multipart_form_data(
    form_fields,
    file_field_name,
    filename,
    file_bytes,
    content_type,
    boundary=None,
):
    boundary = boundary or f"----EsaAttachmentBoundary{uuid.uuid4().hex}"
    parts = []
    for key, value in form_fields.items():
        escaped_key = str(key).replace("\\", "\\\\").replace('"', '\\"').replace("\r", "").replace("\n", "")
        parts.append(f"--{boundary}".encode("ascii"))
        parts.append(f'Content-Disposition: form-data; name="{escaped_key}"'.encode("utf-8"))
        parts.append(b"")
        parts.append(str(value).encode("utf-8"))

    safe_filename = (
        str(filename).replace("\\", "\\\\").replace('"', '\\"').replace("\r", "").replace("\n", "")
    )
    parts.append(f"--{boundary}".encode("ascii"))
    parts.append(
        f'Content-Disposition: form-data; name="{file_field_name}"; filename="{safe_filename}"'.encode("utf-8")
    )
    parts.append(f"Content-Type: {content_type}".encode("utf-8"))
    parts.append(b"")
    parts.append(file_bytes)
    parts.append(f"--{boundary}--".encode("ascii"))
    parts.append(b"")
    return b"\r\n".join(parts), f"multipart/form-data; boundary={boundary}"


def request_attachment_policy(
    file_path,
    content_type,
    file_size,
    token,
    connection_factory=None,
):
    conn_factory = connection_factory or HTTPSConnection
    body = json.dumps(
        {
            "type": content_type,
            "name": Path(file_path).name,
            "size": int(file_size),
        },
        ensure_ascii=False,
    ).encode("utf-8")
    headers = {
        "Authorization": f"Bearer {token}",
        "Content-Type": "application/json; charset=utf-8",
    }

    try:
        with closing(conn_factory("api.esa.io", timeout=30)) as connection:
            connection.request("POST", f"/v1/teams/{TEAM}/attachments/policies", body, headers)
            response = connection.getresponse()
            raw_body = response.read()
    except (OSError, HTTPException) as exc:
        raise AttachmentUploadError(f"Failed to contact esa attachments API: {exc}") from exc

    if response.status in (401, 403):
        raise AttachmentUploadError(
            f"esa attachments API returned HTTP {response.status} "
            "(missing write:attachment scope or unauthorized).",
            status_code=response.status,
        )
    if not (200 <= response.status < 300):
        raise AttachmentUploadError(
            f"esa attachments API returned HTTP {response.status}.",
            status_code=response.status,
        )

    try:
        payload = json.loads(raw_body.decode("utf-8"))
    except (UnicodeError, ValueError) as exc:
        raise AttachmentUploadError("esa attachments API returned invalid JSON.") from exc

    if not isinstance(payload, dict):
        raise AttachmentUploadError("esa attachments API returned an unexpected payload.")
    attachment = payload.get("attachment")
    form = payload.get("form")
    if not isinstance(attachment, dict) or not isinstance(form, dict):
        raise AttachmentUploadError("esa attachments API response missing attachment or form fields.")

    endpoint = attachment.get("endpoint")
    url = attachment.get("url")
    if not isinstance(endpoint, str) or not endpoint or not isinstance(url, str) or not url:
        raise AttachmentUploadError("esa attachments API response missing endpoint or url.")

    return endpoint, form, url


def upload_to_s3_endpoint(
    endpoint,
    form_fields,
    file_path,
    file_bytes,
    content_type,
    https_connection_factory=None,
    http_connection_factory=None,
):
    parsed = urlsplit(endpoint)
    if parsed.scheme not in ("https", "http") or not parsed.hostname:
        raise AttachmentUploadError(f"Invalid attachment upload endpoint: {endpoint}")

    path = parsed.path or "/"
    if parsed.query:
        path = f"{path}?{parsed.query}"

    file_content_type = str(form_fields.get("Content-Type") or content_type)
    body, multipart_content_type = encode_multipart_form_data(
        form_fields=form_fields,
        file_field_name="file",
        filename=Path(file_path).name,
        file_bytes=file_bytes,
        content_type=file_content_type,
    )
    headers = {
        "Content-Type": multipart_content_type,
        "Content-Length": str(len(body)),
    }

    https_factory = https_connection_factory or HTTPSConnection
    http_factory = http_connection_factory or HTTPConnection
    conn_factory = https_factory if parsed.scheme == "https" else http_factory
    try:
        with closing(conn_factory(parsed.hostname, parsed.port, timeout=60)) as connection:
            connection.request("POST", path, body, headers)
            response = connection.getresponse()
            response.read()
    except (OSError, HTTPException) as exc:
        raise AttachmentUploadError(f"Failed to upload attachment to S3 endpoint: {exc}") from exc

    if not (200 <= response.status < 300):
        raise AttachmentUploadError(
            f"Attachment upload endpoint returned HTTP {response.status}.",
            status_code=response.status,
        )


def upload_attachment(
    file_path,
    token,
    policy_connection_factory=None,
    s3_https_connection_factory=None,
    s3_http_connection_factory=None,
):
    resolved_path = Path(file_path)
    try:
        file_bytes = resolved_path.read_bytes()
    except OSError as exc:
        raise AttachmentUploadError(f"Could not read local image '{resolved_path.name}': {exc}") from exc

    content_type = guess_content_type(resolved_path)
    endpoint, form_fields, url = request_attachment_policy(
        resolved_path,
        content_type,
        len(file_bytes),
        token,
        connection_factory=policy_connection_factory,
    )
    upload_to_s3_endpoint(
        endpoint,
        form_fields,
        resolved_path,
        file_bytes,
        content_type,
        https_connection_factory=s3_https_connection_factory,
        http_connection_factory=s3_http_connection_factory,
    )
    return url


def format_local_path_note(resolved_path, repo_root=None):
    root = (repo_root or REPO_ROOT).resolve()
    try:
        display = Path(resolved_path).resolve().relative_to(root).as_posix()
    except ValueError:
        display = Path(resolved_path).resolve().as_posix()
    return f"（ローカル画像保存先: `{display}`）"


def process_markdown_images(
    markdown,
    report_path,
    token,
    strict=False,
    uploader=None,
    warn_stream=None,
    repo_root=None,
):
    base_dir = Path(report_path).resolve().parent
    upload_fn = uploader or upload_attachment
    stderr = warn_stream if warn_stream is not None else sys.stderr

    uploaded_cache = {}
    failed_cache = {}
    auth_error = None
    uploaded_records = []
    failed_records = []

    def _replace_match(match):
        nonlocal auth_error
        raw_target = match.group("angle_target") or match.group("plain_target")
        resolved = resolve_local_image_path(raw_target, base_dir)
        if resolved is None:
            return match.group(0)

        cache_key = os.path.normcase(str(resolved))
        if cache_key in uploaded_cache:
            url = uploaded_cache[cache_key]
            return (
                f"![{match.group('alt')}]("
                f"{match.group('ws_before')}{url}{match.group('tail')})"
            )

        if cache_key in failed_cache:
            failed_records.append((raw_target, resolved, failed_cache[cache_key]))
            return f"{match.group(0)}{format_local_path_note(resolved, repo_root=repo_root)}"

        if auth_error is not None:
            failed_cache[cache_key] = str(auth_error)
            failed_records.append((raw_target, resolved, str(auth_error)))
            return f"{match.group(0)}{format_local_path_note(resolved, repo_root=repo_root)}"

        try:
            url = upload_fn(resolved, token)
            if not isinstance(url, str) or not url:
                raise AttachmentUploadError("Attachment uploader returned no URL.")
        except (AttachmentUploadError, OSError, HTTPException, ValueError, TypeError, KeyError) as exc:
            error_msg = str(exc) or exc.__class__.__name__
            status_code = getattr(exc, "status_code", None)
            if status_code in (401, 403):
                auth_error = exc
                print(
                    f"Warning: Failed to upload image '{raw_target}' ({error_msg}). "
                    "Skipping remaining image uploads and keeping local paths with local-path notes.",
                    file=stderr,
                )
            else:
                print(
                    f"Warning: Failed to upload image '{raw_target}' ({error_msg}). "
                    "Falling back to local image path with local-path note.",
                    file=stderr,
                )
            if strict:
                if isinstance(exc, AttachmentUploadError):
                    raise
                raise AttachmentUploadError(error_msg) from exc

            failed_cache[cache_key] = error_msg
            failed_records.append((raw_target, resolved, error_msg))
            return f"{match.group(0)}{format_local_path_note(resolved, repo_root=repo_root)}"

        uploaded_cache[cache_key] = url
        uploaded_records.append((raw_target, resolved, url))
        return (
            f"![{match.group('alt')}]("
            f"{match.group('ws_before')}{url}{match.group('tail')})"
        )

    out_chunks = []
    for chunk, is_code in _split_fenced_code_blocks(markdown):
        if is_code:
            out_chunks.append(chunk)
        else:
            out_chunks.append(IMAGE_LINK_RE.sub(_replace_match, chunk))

    return "".join(out_chunks), {
        "uploaded": uploaded_records,
        "failed": failed_records,
    }


def post_report(title, markdown, token):
    body = json.dumps(
        {"post": {
            "name": title.replace("#", "&#35;").replace("/", "&#47;"),
            "body_md": markdown,
            "category": CATEGORY,
            "wip": False,
        }},
        ensure_ascii=False,
    ).encode("utf-8")
    headers = {
        "Authorization": f"Bearer {token}",
        "Content-Type": "application/json; charset=utf-8",
    }

    with closing(HTTPSConnection("api.esa.io", timeout=30)) as connection:
        connection.request("POST", f"/v1/teams/{TEAM}/posts", body, headers)
        response = connection.getresponse()
        if response.status != 201:
            raise RuntimeError(f"esa returned HTTP {response.status}.")
        url = json.load(response)["url"]

    if not isinstance(url, str) or not url:
        raise ValueError("esa response has no article URL")
    return url


def update_report(post_number, markdown, token, title=None, message=None):
    post_payload = {
        "body_md": markdown,
        "wip": False,
    }
    if title and title.strip():
        post_payload["name"] = title.strip().replace("#", "&#35;").replace("/", "&#47;")
    if message and message.strip():
        post_payload["message"] = message.strip()

    body = json.dumps({"post": post_payload}, ensure_ascii=False).encode("utf-8")
    headers = {
        "Authorization": f"Bearer {token}",
        "Content-Type": "application/json; charset=utf-8",
    }

    with closing(HTTPSConnection("api.esa.io", timeout=30)) as connection:
        connection.request("PATCH", f"/v1/teams/{TEAM}/posts/{int(post_number)}", body, headers)
        response = connection.getresponse()
        if response.status != 200:
            raise RuntimeError(f"esa returned HTTP {response.status}.")
        url = json.load(response)["url"]

    if not isinstance(url, str) or not url:
        raise ValueError("esa response has no article URL")
    return url


def main(argv=None):
    parser = argparse.ArgumentParser(description="Post or update a Markdown experiment report on esa.")
    parser.add_argument("--check-config", action="store_true", help="Check token presence offline.")
    parser.add_argument("--title", help="Title of the esa article (required for new posts, optional for --update-post).")
    parser.add_argument("--report", type=Path, help="Path to the UTF-8 Markdown report.")
    parser.add_argument("--update-post", type=int, default=None, help="Update an existing esa post number via PATCH.")
    parser.add_argument("--message", default=None, help="Optional revision message for --update-post.")
    parser.add_argument(
        "--upload-images",
        action="store_true",
        help="Upload existing local Markdown images via esa attachments API and replace links with uploaded URLs.",
    )
    parser.add_argument(
        "--strict-images",
        action="store_true",
        help="Abort posting if any local image upload fails (requires --upload-images).",
    )
    args = parser.parse_args(argv)

    if args.strict_images and not args.upload_images:
        parser.error("--strict-images requires --upload-images.")
    if args.update_post is not None and args.update_post <= 0:
        parser.error("--update-post must be a positive integer.")
    if not args.check_config:
        if args.report is None:
            parser.error("--report is required to post or update an article.")
        if args.update_post is None and (not args.title or not args.title.strip()):
            parser.error("--title and --report are required to post a new article.")

    try:
        token = load_token()
    except (OSError, UnicodeError):
        parser.exit(1, "Could not read .env.esa.local as UTF-8.\n")
    if not token:
        parser.exit(1, "Set ESA_ACCESS_TOKEN in .env.esa.local or the environment.\n")
    if args.check_config:
        print("ESA_ACCESS_TOKEN is set. No network request was sent.")
        return

    try:
        markdown = args.report.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeError):
        parser.exit(1, "Could not read the report as UTF-8.\n")
    if not markdown.strip():
        parser.error("The Markdown report is empty.")

    if args.upload_images:
        try:
            markdown, _ = process_markdown_images(
                markdown,
                args.report,
                token,
                strict=args.strict_images,
            )
        except AttachmentUploadError as exc:
            parser.exit(1, f"{exc}\n")

    try:
        if args.update_post is not None:
            url = update_report(
                args.update_post,
                markdown,
                token,
                title=args.title,
                message=args.message,
            )
        else:
            url = post_report(args.title.strip(), markdown, token)
    except RuntimeError as exc:
        parser.exit(1, f"{exc}\n")
    except (OSError, HTTPException, ValueError, TypeError, KeyError):
        parser.exit(1, "Could not confirm the esa post. Check the category before retrying.\n")
    print(url)


if __name__ == "__main__":
    main()
