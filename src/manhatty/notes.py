"""Users, notes and highlights of a manhatty site: a small file database that a shared folder (Dropbox, a network drive) can sync.

  <site>/shared/users/users.json, users.js     the people who can write notes (created by the site's owner: `manhatty user add`)
  <site>/shared/users/<id>.<ext>               their pictures
  <site>/shared/notes/<user id>.json, .js      every note / highlight event of ONE user (append-only; only that user's actions write it)
  <site>/shared/people.js                      the page code: "who is opening?", the user chip, reading and writing notes

Why one file per user: two people adding notes at the same time never write the same file, so a synced folder never gets a conflicted
copy and nothing is lost. Within one `manhatty serve`, writes to a user's file are serialised by a lock and replace the file atomically.
Pages opened with a double-click read every user's notes (script tags) but cannot write; `manhatty serve SITE` adds the small write API:

  GET  /api/ping                    {"ok": true, "write": true}
  POST /api/notes  {user, event}    appends the event to shared/notes/<user>.json(.js); returns the user's events

An event: {id, user, time, table, locus, gene, kind: note | highlight | delete, text, color, ref}. The page folds them: a note stays until
its author deletes it; a locus's highlight is the latest highlight event of any user (color "" = none).
"""
from __future__ import annotations

import json
import os
import re
import shutil
import threading
import time
import uuid
from datetime import datetime, timezone
from importlib import resources
from pathlib import Path

KINDS = {"note", "highlight", "delete"}
COLORS = {"", "yellow", "green", "red", "blue", "purple"}


def _uid(name: str) -> str:
    s = re.sub(r"[^a-z0-9]+", "_", name.strip().lower()).strip("_")
    if not s:
        raise ValueError("user name is empty")
    return s


def _write_atomic(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{uuid.uuid4().hex[:8]}.tmp")
    tmp.write_text(text, encoding="utf-8")
    # On Windows the replace is refused while another program has the file open for a moment: Dropbox / OneDrive uploading it, an
    # antivirus scan, a browser reading it. Wait and retry for up to ~5 s before giving up.
    for i in range(25):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            if i == 24:
                tmp.unlink(missing_ok=True)
                raise
            time.sleep(0.2)


def users_dir(site) -> Path:
    return Path(site) / "shared" / "users"


def read_users(site) -> list[dict]:
    f = users_dir(site) / "users.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else []


def _write_users(site, users: list[dict]) -> None:
    d = users_dir(site)
    _write_atomic(d / "users.json", json.dumps(users, indent=1, ensure_ascii=False))
    _write_atomic(d / "users.js", f"manhatty.put(\"users\",{json.dumps(users, ensure_ascii=False)});\n")
    install_page_code(site)


def install_page_code(site) -> None:
    """shared/people.js: the notes / users code every page loads; and "Open manhatty.bat", the launcher (Windows) that opens the site
    with saving on and installs Python / manhatty first if needed (asking)."""
    _write_atomic(Path(site) / "shared" / "people.js", resources.files("manhatty").joinpath("people.js").read_text(encoding="utf-8"))
    bat = resources.files("manhatty").joinpath("launcher.bat").read_bytes()
    f = Path(site) / "Open manhatty.bat"
    if not f.exists() or f.read_bytes() != bat:
        f.write_bytes(bat)


def add_user(site, name: str, image=None, role: str = "") -> dict:
    users = read_users(site)
    uid = _uid(name)
    u = next((x for x in users if x["id"] == uid), None)
    if u is None:
        u = {"id": uid, "name": name.strip(), "created": datetime.now(timezone.utc).isoformat(timespec="seconds")}
        users.append(u)
    u["name"] = name.strip()
    if role:
        u["role"] = role
    if image:
        src = Path(image)
        if not src.is_file():
            raise FileNotFoundError(image)
        ext = src.suffix.lower() if src.suffix.lower() in (".png", ".jpg", ".jpeg", ".gif", ".webp", ".svg") else ".png"
        for old in users_dir(site).glob(f"{uid}.*"):
            if old.suffix.lower() in (".png", ".jpg", ".jpeg", ".gif", ".webp", ".svg"):
                old.unlink()
        users_dir(site).mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, users_dir(site) / f"{uid}{ext}")
        u["image"] = f"{uid}{ext}"
    _write_users(site, users)
    return u


def remove_user(site, name: str) -> None:
    """Removes the user from the list (their notes stay in shared/notes/ and still show, under their id)."""
    uid = _uid(name)
    users = read_users(site)
    if not any(u["id"] == uid for u in users):
        raise ValueError(f"no user {name!r}")
    _write_users(site, [u for u in users if u["id"] != uid])


_LOCKS: dict[str, threading.Lock] = {}
_GUARD = threading.Lock()


def _lock(key: str) -> threading.Lock:
    with _GUARD:
        return _LOCKS.setdefault(key, threading.Lock())


def notes_file(site, uid: str) -> Path:
    return Path(site) / "shared" / "notes" / f"{uid}.json"


def read_notes(site, uid: str) -> list[dict]:
    f = notes_file(site, uid)
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else []


def add_event(site, uid: str, ev: dict) -> list[dict]:
    """Append one event to the user's file (validated; server time and id) and rewrite its .json and .js atomically."""
    if uid not in {u["id"] for u in read_users(site)}:
        raise ValueError(f"unknown user {uid!r}")
    kind = ev.get("kind")
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {sorted(KINDS)}")
    e = {"id": uuid.uuid4().hex[:12], "user": uid, "time": datetime.now(timezone.utc).isoformat(timespec="seconds"), "kind": kind}
    for k in ("table", "locus", "gene"):
        e[k] = str(ev.get(k) or "")[:200]
    if not e["locus"]:
        raise ValueError("event needs a locus")
    if kind == "note":
        e["text"] = str(ev.get("text") or "").strip()[:5000]
        if not e["text"]:
            raise ValueError("a note needs text")
    elif kind == "highlight":
        e["color"] = str(ev.get("color") or "")
        if e["color"] not in COLORS:
            raise ValueError(f"color must be one of {sorted(COLORS)}")
    else:
        e["ref"] = str(ev.get("ref") or "")
    with _lock(uid):
        events = read_notes(site, uid)
        if kind == "delete" and not any(x["id"] == e["ref"] and x["kind"] == "note" for x in events):
            raise ValueError("only your own notes can be deleted")
        events.append(e)
        f = notes_file(site, uid)
        _write_atomic(f, json.dumps(events, indent=0, ensure_ascii=False))
        _write_atomic(f.with_suffix(".js"), f"manhatty.put({json.dumps('notes:' + uid)},{json.dumps(events, ensure_ascii=False)});\n")
    return events


def serve(site, port: int = 8000, host: str = "127.0.0.1", open_browser: bool = False) -> None:
    """The site over http with the notes API. Every file is sent with no-cache so notes written by others (synced) show on reload.
    open_browser (the launcher, "Open manhatty.bat"): open the main page; if this site is already served on the port, only open it; if
    the port is taken by something else, use a free one."""
    import functools
    import http.server
    import urllib.request
    import webbrowser
    site = Path(site).resolve()
    install_page_code(site)

    class H(http.server.SimpleHTTPRequestHandler):
        def end_headers(self):
            self.send_header("Cache-Control", "no-store")
            super().end_headers()

        def _json(self, code: int, obj) -> None:
            b = json.dumps(obj, ensure_ascii=False).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(b)))
            self.end_headers()
            self.wfile.write(b)

        def do_GET(self):
            if self.path.split("?")[0] == "/api/ping":
                return self._json(200, {"ok": True, "write": True, "users": len(read_users(site)), "site": str(site)})
            q = self.path.split("?")[0]
            if q == "/favicon.ico":
                self.send_response(204)
                self.end_headers()
                return None
            if q.startswith("/shared/notes/") and q.endswith(".json") and not (site / q.lstrip("/")).exists():
                return self._json(200, [])   # a user with no notes yet
            return super().do_GET()

        def do_POST(self):
            if self.path.split("?")[0] != "/api/notes":
                return self._json(404, {"error": "not found"})
            try:
                n = int(self.headers.get("Content-Length") or 0)
                if n > 100_000:
                    raise ValueError("request too large")
                body = json.loads(self.rfile.read(n) or b"{}")
                events = add_event(site, str(body.get("user") or ""), body.get("event") or {})
                return self._json(200, {"ok": True, "events": events})
            except (ValueError, json.JSONDecodeError) as e:
                return self._json(400, {"error": str(e)})
            except OSError as e:   # the file stayed locked (e.g. by Dropbox): the page keeps the note and says it was not saved
                super().log_message("%s", f"not saved, the notes file is busy: {e}")
                return self._json(503, {"error": "the notes file is busy (Dropbox or another program has it open); try again"})

        def log_message(self, fmt, *args):   # the window shows only notes being saved
            if args and "POST /api/" in str(args[0]):
                super().log_message(fmt, *args)

        def log_error(self, fmt, *args):   # a missing file (favicon.ico, ...) is a normal 404, not worth a line
            pass

    h = functools.partial(H, directory=str(site))

    class Server(http.server.ThreadingHTTPServer):
        def handle_error(self, request, client_address):   # a closed tab mid-request: not worth a traceback in the window
            import sys
            if not isinstance(sys.exc_info()[1], (ConnectionError, TimeoutError)):
                super().handle_error(request, client_address)
    try:
        srv = Server((host, port), h)
    except OSError:
        if open_browser:
            try:
                with urllib.request.urlopen(f"http://{host}:{port}/api/ping", timeout=2) as r:
                    if json.loads(r.read()).get("site") == str(site):
                        print(f"already open on http://{host}:{port}/", flush=True)
                        webbrowser.open(f"http://{host}:{port}/index.html")
                        return
            except (OSError, ValueError):
                pass
        srv = Server((host, 0), h)   # the port is used by another program: any free port
    url = f"http://{host}:{srv.server_address[1]}/"
    print(f"serving {site} on {url}  (notes can be added; Ctrl+C or close this window to stop)", flush=True)
    if open_browser:
        webbrowser.open(url + "index.html")
    srv.serve_forever()
