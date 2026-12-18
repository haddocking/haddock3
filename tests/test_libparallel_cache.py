"""Cache batches retain ordering and main's fail-fast worker behavior."""

from dataclasses import dataclass
from multiprocessing import get_context
from os import _exit
from pathlib import Path
from time import sleep
from types import SimpleNamespace

import pytest

from haddock.core.exceptions import CachedCNSFailure, CNSRunningError
from haddock.libs.libparallel import Scheduler


@dataclass
class CacheTask:
    value: int
    candidate: bool
    trace: Path | None = None
    failure: str | None = None
    delay: float = 0
    cache_context: object = None

    def has_cached_output_file(self):
        return self.candidate

    def cache_outputs_present(self):
        return False

    def cache_writer_completion(self):
        return self.cache_writer_id

    def write_cache_failure_record(self):
        pass

    def run(self):
        if self.delay:
            sleep(self.delay)
        if self.trace is not None:
            with self.trace.open("a") as handle:
                handle.write(f"{self.value}\n")
        if self.failure == "cached":
            raise CachedCNSFailure()
        if self.failure == "expected":
            raise CNSRunningError("expected cache task failure")
        if self.failure == "unexpected":
            raise ValueError("unexpected cache task failure")
        if self.failure in ("exit0", "exit7"):
            _exit(int(self.failure[-1]))
        return self.value


def test_cache_priority_preserves_original_result_order(tmp_path):
    trace = tmp_path / "order.txt"
    tasks = [
        CacheTask(0, False, trace),
        CacheTask(1, True, trace, delay=0.05),
        CacheTask(2, False, trace),
        CacheTask(3, True, trace),
    ]
    scheduler = Scheduler(
        tasks,
        ncores=2,
        max_cpus=2,
        cache_context=SimpleNamespace(source_indexes=(True,)),
    )
    scheduler.run()
    scheduler.finalize_cache_records()

    observed = [int(value) for value in trace.read_text().splitlines()]
    assert set(observed[:2]) == {1, 3}
    assert set(observed[2:]) == {0, 2}
    assert scheduler.results == [0, 1, 2, 3]
    assert not scheduler.cache_writer._thread.is_alive()
    assert all(not worker.is_alive() for worker in scheduler.worker_list)


@pytest.mark.parametrize("failure", ("cached", "expected"))
def test_expected_cache_failures_leave_the_remaining_tasks_runnable(failure):
    scheduler = Scheduler(
        [CacheTask(0, False), CacheTask(1, True, failure=failure)],
        ncores=2,
        max_cpus=2,
        cache_context=SimpleNamespace(source_indexes=(True,)),
    )
    scheduler.run()
    scheduler.finalize_cache_records()
    assert scheduler.results == [0, None]
    assert not scheduler.cache_writer._thread.is_alive()


def _check_cache_worker_failure(failure, message):
    scheduler = Scheduler(
        [CacheTask(0, True, failure=failure), CacheTask(1, True, delay=5)],
        ncores=2,
        max_cpus=2,
        cache_context=SimpleNamespace(source_indexes=(True,)),
    )
    with pytest.raises(RuntimeError, match=message):
        scheduler.run()
    assert scheduler.results == []
    assert not scheduler.cache_writer._thread.is_alive()
    assert all(not worker.is_alive() for worker in scheduler.worker_list)


@pytest.mark.parametrize(
    ("failure", "message"),
    [
        ("unexpected", "unexpected cache task failure"),
        ("exit0", "exited with code 0 before sending results"),
        ("exit7", "exited with code 7 before sending results"),
    ],
)
def test_cache_writer_cannot_hide_a_worker_failure(failure, message):
    process = get_context("spawn").Process(
        target=_check_cache_worker_failure,
        args=(failure, message),
    )
    process.start()
    try:
        process.join(timeout=15)
        assert process.exitcode == 0
    finally:
        if process.is_alive():
            process.kill()
            process.join()
        process.close()
