"""``msnoise admin``: the Flask app that serves the web interface (:mod:`msnoise.web`)."""

import hmac
import os
import secrets

from flask import Flask, abort, request, session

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
def _check_csrf():
    # every POST carries the session token: form field or X-CSRFToken (htmx)
    if request.method != "POST" or not app.config.get("CSRF_ENABLED", True):
        return
    sent = request.form.get("csrf_token") or request.headers.get("X-CSRFToken", "")
    if not session.get("csrf_token") or not hmac.compare_digest(sent, session["csrf_token"]):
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
        connections from this machine. There is **no authentication**: binding
        another interface exposes the project (and its database) to the network.
    :param debug: Werkzeug debugger (never on a shared host: it allows remote
        code execution).
    """
    if host in ("127.0.0.1", "localhost"):
        # a page on another site cannot reach us through DNS rebinding
        app.config['TRUSTED_HOSTS'] = ["127.0.0.1", "localhost"]
    elif host != "::1":
        logger.warning(f"Web interface bound to {host}: it has no authentication; "
                       f"anyone who can reach this port can change the project.")
    if debug:
        logger.warning("Debug mode: the Werkzeug debugger allows code execution.")
    get_app()
    app.config['TEMPLATES_AUTO_RELOAD'] = True
    app.config['SEND_FILE_MAX_AGE_DEFAULT'] = 0
    try:
        app.run(host=host, port=port, debug=debug)
    except KeyboardInterrupt:
        logger.info("Shutting down the web interface")


if __name__ == '__main__':
    main()
