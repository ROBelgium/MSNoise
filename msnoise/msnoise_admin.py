"""``msnoise admin``: the Flask app that serves the web interface (:mod:`msnoise.web`)."""

import hmac
import os
import secrets

from flask import Flask, abort, redirect, request, session

from .core.db import get_logger

app = Flask(__name__)
# Random per-process key unless MSNOISE_ADMIN_SECRET_KEY is set: sessions and
# CSRF tokens then expire when the server restarts.
app.config['SECRET_KEY'] = (os.environ.get('MSNOISE_ADMIN_SECRET_KEY')
                            or os.environ.get('SECRET_KEY')
                            or os.urandom(32).hex())
app.config.setdefault('CSRF_ENABLED', True)
logger = get_logger('msnoise.admin', loglevel="INFO")
_registered = False


def csrf_token():
    """The session's CSRF token (created on first use)."""
    if "csrf_token" not in session:
        session["csrf_token"] = secrets.token_hex(16)
    return session["csrf_token"]


app.jinja_env.globals["csrf_token"] = csrf_token


@app.before_request
def _check_host():
    # bound to ::1: only the Host [::1] (DNS rebinding)
    if app.config.get("IPV6_LOOPBACK"):
        h = request.host
        if not (h == "[::1]" or h.startswith("[::1]:")):
            abort(400, "Untrusted Host header")


@app.before_request
def _check_token():
    # ACCESS_TOKEN (set by main): the start URL carries ?token=…; the browser
    # session then remembers it. Other users of a shared machine reach the
    # port too: without the token they get 403.
    want = app.config.get("ACCESS_TOKEN")
    if not want or session.get("access_ok"):
        return
    sent = request.args.get("token", "")
    if sent and hmac.compare_digest(sent.encode(), want.encode()):   # bytes: non-ASCII ok
        session["access_ok"] = True
        from urllib.parse import urlencode
        args = [(k, v) for k, v in request.args.items(multi=True) if k != "token"]
        return redirect(request.path + ("?" + urlencode(args) if args else ""))
    abort(403, "Open the URL printed by 'msnoise admin' (it carries the access token).")


@app.after_request
def _no_referrer(resp):
    # the start URL carries the token (removed by a redirect at once, as in
    # Jupyter): never send a URL of this site in a Referer header
    resp.headers.setdefault("Referrer-Policy", "no-referrer")
    resp.headers.setdefault("X-Content-Type-Options", "nosniff")
    resp.headers.setdefault("X-Frame-Options", "DENY")
    return resp


@app.before_request
def _check_csrf():
    # every POST carries the session token: form field or X-CSRFToken (htmx)
    if request.method != "POST" or not app.config.get("CSRF_ENABLED", True):
        return
    sent = request.form.get("csrf_token") or request.headers.get("X-CSRFToken", "")
    if not session.get("csrf_token") or not hmac.compare_digest(
            sent.encode(), session["csrf_token"].encode()):
        abort(400, "CSRF token missing or invalid")


def get_app():
    """The Flask app with the web interface registered."""
    global _registered
    if not _registered:
        from .web import register
        register(app)
        _registered = True
    return app


def main(port=5000, host="127.0.0.1", debug=False):
    """Start the web interface.

    :param host: interface to bind. The default ``127.0.0.1`` only accepts
        connections from this machine. Every visitor needs the access token
        of the printed URL (``MSNOISE_ADMIN_TOKEN`` sets it; random otherwise),
        but the traffic is plain HTTP: on another interface, anyone on the
        network path can read it.
    :param debug: Werkzeug debugger (never on a shared host: it allows remote
        code execution).
    """
    if host in ("127.0.0.1", "localhost"):
        # a page on another site cannot reach us through DNS rebinding
        app.config['TRUSTED_HOSTS'] = ["127.0.0.1", "localhost"]
    elif host == "::1":
        # Werkzeug's TRUSTED_HOSTS rejects every IPv6 Host: _check_host
        app.config['IPV6_LOOPBACK'] = True
    else:
        logger.warning(f"Web interface bound to {host}: plain HTTP, the access "
                       f"token travels in clear on the network.")
    if debug:
        logger.warning("Debug mode: the Werkzeug debugger allows code execution.")
    get_app()
    app.config['ACCESS_TOKEN'] = (os.environ.get('MSNOISE_ADMIN_TOKEN')
                                  or secrets.token_urlsafe(16))
    shown = "localhost" if host in ("127.0.0.1", "::1") else host
    print(f"\nMSNoise web interface: http://{shown}:{port}/?token={app.config['ACCESS_TOKEN']}\n",  # noqa: T201
          flush=True)
    app.config['TEMPLATES_AUTO_RELOAD'] = True
    app.config['SEND_FILE_MAX_AGE_DEFAULT'] = 0
    try:
        app.run(host=host, port=port, debug=debug)
    except KeyboardInterrupt:
        logger.info("Shutting down the web interface")


if __name__ == '__main__':
    main()
