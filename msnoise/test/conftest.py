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

    import logbook

    errors = []

    class _Collector(logbook.Handler):
        def emit(self, record):
            if record.level >= logbook.ERROR:
                errors.append(record)

    handler = _Collector(level=logbook.ERROR)
    # Note: never popped — get_logger() pushes StreamHandlers on the same
    # application stack without popping, so pop_application() would assert.
    # The handler dies with the test process; harmless.
    handler.push_application()
    yield
    if errors:
        msgs = "\n".join(f"[{r.level_name}] {r.message}" for r in errors[:20])
        pytest.fail(
            f"{len(errors)} ERROR-level msnoise log record(s) during smoke "
            f"tests:\n{msgs}"
        )
