"""Local portal credential. Store only a salted verifier in the private state directory."""
from getpass import getpass
import hashlib
import hmac
import os
import threading
import time
from pathlib import Path
import secrets
from tempfile import NamedTemporaryFile

from settings import state_dir

STATE = state_dir()
VERIFIER = STATE/'web-password'
COOKIE = 'mbs_admin'
TTL = 12 * 3600
_sessions = {}
_lock = threading.Lock()


def derived(password, salt):
    return hashlib.scrypt(password, salt=salt, n=16384, r=8, p=1)


def login(password):
    if not isinstance(password, str) or not 0 < len(password) <= 256:
        return None
    if not VERIFIER.is_file():
        return None
    salt, result = verifier()
    if not hmac.compare_digest(derived(password.encode(), salt), result):
        return None
    now = time.monotonic()
    token = secrets.token_urlsafe(32)
    with _lock:
        for key in [key for key, expiry in _sessions.items() if expiry <= now]:
            del _sessions[key]
        _sessions[token] = now + TTL
    return token


def signed_in(request):
    with _lock:
        return _sessions.get(request.cookies.get(COOKIE), 0) > time.monotonic()


def logout(request):
    with _lock:
        _sessions.pop(request.cookies.get(COOKIE), None)


def verifier():
    data = bytes.fromhex(VERIFIER.read_text().strip())
    if len(data) != 80:
        raise ValueError('Invalid portal password verifier')
    return data[:16], data[16:]


if __name__ == '__main__':
    password = getpass('Пароль сайта для admin: ').encode()
    if not password:
        raise SystemExit('Пустой пароль')
    STATE.mkdir(mode=0o700, parents=True, exist_ok=True)
    salt = secrets.token_bytes(16)
    with NamedTemporaryFile(dir=STATE, delete=False) as f:
        f.write((salt+derived(password, salt)).hex().encode())
    Path(f.name).replace(VERIFIER)
