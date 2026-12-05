"""MSNoise web interface (``msnoise admin``): task-oriented pages.

The raw database tables stay available under ``/admin/``.
"""
from .views import bp, register  # noqa: F401
