"""Module in charge of parallelizing the execution of tasks."""

import math
from contextlib import ExitStack
from multiprocessing import Pipe, Process
from multiprocessing.connection import Connection, wait
from traceback import format_exc

from haddock import log
from haddock.core.exceptions import HaddockTaskExecutionError
from haddock.core.typing import (
    AnyT,
    FilePath,
    Generator,
    Optional,
    Sequence,
    SupportsRunT,
    Union,
)
from haddock.libs.libutil import parse_ncores


def split_tasks(lst: Sequence[AnyT], n: int) -> Generator[Sequence[AnyT], None, None]:
    """Split tasks into N-sized chunks."""
    # An empty list would make `n` zero below, and `range(0, 0, 0)` raises
    # ValueError. Nothing to yield in that case.
    if not lst:
        return
    n = math.ceil(len(lst) / n)
    for j in range(0, len(lst), n):
        chunk = lst[j : n + j]
        yield chunk


def get_index_list(nmodels, ncores):
    """
    Optimal distribution of models among cores

    Parameters
    ----------
    nmodels : int
        Number of models to be distributed.

    ncores : int
        Number of cores to be used.

    Returns
    -------
    index_list : list
        List of model indexes to be used for the parallel scanning.
    """
    if nmodels < 1:
        raise ValueError(f"nmodels ({nmodels})) must be greater than 0")
    if ncores < 1:
        raise ValueError(f"ncores ({ncores}) must be greater than 0")
    spc = nmodels // ncores
    # now the remainder
    rem = nmodels % ncores
    # now the list of indexes to be used for the SCAN calculation
    index_list = [0]
    for core in range(ncores):
        if core < rem:
            index_list.append(index_list[-1] + spc + 1)
        else:
            index_list.append(index_list[-1] + spc)
    return index_list


class GenericTask:
    """Generic task to be executed."""

    def __init__(self, function, *args, **kwargs):
        if not callable(function):
            raise TypeError("The 'function' argument must be callable")
        self.function = function
        self.args = args
        self.kwargs = kwargs

    def run(self):
        return self.function(*self.args, **self.kwargs)


class Worker(Process):
    """Work on tasks."""

    def __init__(self, tasks: Sequence[SupportsRunT], results: Connection) -> None:
        super().__init__()
        self.tasks = tasks
        self.result_pipe = results
        log.debug(f"Worker ready with {len(self.tasks)} tasks")

    def run(self) -> None:
        """Send the task results or a formatted traceback to the scheduler."""
        with self.result_pipe:
            try:
                self.result_pipe.send(self._run_tasks())
            except BaseException:  # noqa: BLE001
                # The exception itself may contain objects that cannot be pickled.
                self.result_pipe.send(format_exc())

    def _run_tasks(self) -> list:
        results = []
        for task in self.tasks:
            try:
                result = task.run()
            except HaddockTaskExecutionError as e:
                log.warning(f"Exception in task execution: {e}")
                result = None
            results.append(result)

        return results


class Scheduler:
    """Schedules tasks to run in multiprocessing."""

    def __init__(
        self,
        tasks: list[SupportsRunT],
        ncores: Optional[int] = None,
        max_cpus: bool = False,
    ) -> None:
        """
        Schedule tasks to a defined number of processes.

        Parameters
        ----------
        tasks : list
            The list of tasks to execute. Tasks must have method `run()`.

        ncores : None or int
            The number of cores to use. If `None` is given uses the
            maximum number of CPUs allowed by
            `libs.libututil.parse_ncores` function.
        """
        self.max_cpus = max_cpus
        self.num_tasks = len(tasks)
        self.num_processes = ncores  # first parses num_cores
        self.results: list = []

        # Sort the tasks by input_file name and its length, so we know that 2 comes before 10
        ### Q? Whys is this necessary?
        # Only CNSJobs can be sorted like this
        if all(hasattr(t, "input_file") for t in tasks):
            task_name_dic: dict[int, tuple[FilePath, int]] = {}
            for i, t in enumerate(tasks):
                task_name_dic[i] = (t.input_file, len(str(t.input_file)))  # type: ignore

            sorted_task_list: list[SupportsRunT] = []
            for e in sorted(task_name_dic.items(), key=lambda x: (x[0], x[1])):
                idx = e[0]
                sorted_task_list.append(tasks[idx])
        else:
            sorted_task_list = tasks

        self._job_list = list(split_tasks(sorted_task_list, self.num_processes))
        self.worker_list: list[Worker] = []

        log.info(f"Using {self.num_processes} cores")
        log.debug(f"{self.num_tasks} tasks ready.")

    @property
    def num_processes(self) -> int:
        """Number of processors to use."""  # noqa: D401
        return self._ncores

    @num_processes.setter
    def num_processes(self, n: Union[str, int, None]) -> None:
        self._ncores = parse_ncores(
            n,
            njobs=self.num_tasks,
            max_cpus=self.max_cpus,
        )
        log.debug(f"Scheduler configured for {self._ncores} cpu cores.")

    def run(self) -> None:
        """Run tasks in parallel and raise if a worker fails unexpectedly."""
        self.worker_list = []
        self.results = []

        try:
            with ExitStack() as stack:
                workers = {}
                for jobs in self._job_list:
                    reader, writer = Pipe(duplex=False)
                    stack.enter_context(reader)
                    with writer:
                        worker = Worker(jobs, writer)
                        self.worker_list.append(worker)
                        worker.start()
                    workers[reader] = worker

                results = self._collect_results(workers)

            for worker in self.worker_list:
                worker.join()
                if worker.exitcode != 0:
                    raise RuntimeError(
                        f"{worker.name} exited with code {worker.exitcode}"
                    )
        except BaseException:
            self.terminate()
            raise

        self.results = results
        log.info(f"{self.num_tasks} tasks finished")

    def _collect_results(self, workers: dict[Connection, Worker]) -> list:
        results_by_worker = {}
        # A worker can exit before it is able to send a result or traceback.
        sentinels = {worker.sentinel: reader for reader, worker in workers.items()}
        while workers:
            for ready in wait([*workers, *sentinels]):
                reader = sentinels.get(ready, ready)
                worker = workers.pop(reader, None)
                if worker is None:
                    continue  # Both the pipe and the worker's exit can be ready.
                del sentinels[worker.sentinel]
                results_by_worker[worker] = self._receive_results(reader, worker)
        # Pipe readiness follows completion, while callers need submission order.
        return [
            result
            for worker in self.worker_list
            for result in results_by_worker[worker]
        ]

    @staticmethod
    def _receive_results(reader: Connection, worker: Worker) -> list:
        try:
            if not reader.poll():
                raise EOFError
            result = reader.recv()
        except (EOFError, OSError) as exc:
            worker.join()
            raise RuntimeError(
                f"{worker.name} exited with code {worker.exitcode} before sending results"
            ) from exc

        if isinstance(result, list):
            return result
        raise RuntimeError(f"{worker.name} failed:\n{result}")

    def terminate(self) -> None:
        """Terminate tasks in a controlled way."""
        started = [worker for worker in self.worker_list if worker.pid is not None]
        for worker in started:
            if worker.is_alive():
                worker.terminate()
        for worker in started:
            worker.join(timeout=1)
            if worker.is_alive():
                worker.kill()
                worker.join()

        log.info("The workers terminated in a controlled way")
