"""Pytest hooks for the MSNoise test suite.

Fails the smoke suite if any ERROR-level msnoise log record is emitted,
even when all tests pass (e.g. config parsing errors that only surface as
log noise). The full integration suite is exempt: it intentionally
exercises error paths.
"""

import pytest


@pytest.fixture(scope="session", autouse=True)
def _fail_on_msnoise_error_logs(request):
    args = " ".join(str(a) for a in request.config.args)
    if "test_smoke.py" not in args:
        yield
        return

    import logging

    errors = []

    class _Collector(logging.Handler):
        def emit(self, record):
            errors.append(record)

    # on the "msnoise" logger: msnoise.core.log.setup() only replaces its
    # own stream handler, so this one stays for the whole session
    handler = _Collector(level=logging.ERROR)
    logging.getLogger("msnoise").addHandler(handler)
    yield
    if errors:
        msgs = "\n".join(f"[{r.levelname}] {r.getMessage()}" for r in errors[:20])
        pytest.fail(
            f"{len(errors)} ERROR-level msnoise log record(s) during smoke "
            f"tests:\n{msgs}"
        )
