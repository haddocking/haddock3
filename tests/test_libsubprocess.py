import pytest
import itertools
import os
from pathlib import Path
import tempfile
import shlex
from unittest.mock import MagicMock
from haddock.gear.known_cns_errors import CNS_FATAL_ABORT, KNOWN_ERRORS
from haddock.libs.libsubprocess import BaseJob, Job, CNSJob


@pytest.fixture
def basejob():
    """Create a BaseJob instance."""
    return BaseJob(
        input_=Path("input"),
        output=Path("output"),
        executable=Path("executable"),
    )


@pytest.fixture
def job():
    """Create a Job instance."""
    return Job(
        input_=Path("input"),
        output=Path("output"),
        executable=Path("executable"),
    )


@pytest.fixture
def cnsjob(mocker):
    """Create a CNSJob instance.

    Here we create a temporary file and set it as the mock CNS executable.
    """
    with tempfile.NamedTemporaryFile() as f:
        f.file.write(b"")
        f.file.flush()
        f.file.seek(0)
        os.chmod(f.name, 0o755)

        mocker.patch("haddock.libs.libsubprocess.global_cns_exec", f.name)

        yield CNSJob(
            input_file=Path("input"),
            output_file=Path("output"),
            cns_exec=Path(f.name),
        )


def test_basejob_run(basejob, mocker):
    """Test the run method of the BaseJob class."""
    basejob.make_cmd = lambda: None
    basejob.cmd = "some_command"

    mock_popen = mocker.patch("subprocess.Popen")
    mock_popen_instance = MagicMock()
    mock_popen.return_value = mock_popen_instance
    mock_popen_instance.communicate.return_value = (b"output", None)

    mock_open = mocker.patch("builtins.open", mocker.mock_open())

    result = basejob.run()

    assert result == b"output"

    basejob.make_cmd()
    assert mock_popen.call_args[0][0] == shlex.split(basejob.cmd)
    mock_open.assert_called_once_with(basejob.output, "w")

    mock_popen.assert_called_once_with(
        shlex.split(basejob.cmd),
        stdout=mock_open(),
        close_fds=True,
    )


def test_basejob_make_cmd(basejob):
    with pytest.raises(NotImplementedError):
        basejob.make_cmd()


def test_jobinputfirst_make_cmd(job):
    job.executable = "executable"
    job.input = "input"
    job.args = [1, 2, 3]

    job.make_cmd()

    assert job.cmd == "executable 123 input"


def test_cnsjob_envvars_setter(cnsjob):
    cnsjob.envvars = {"key": "value"}

    assert cnsjob.envvars == {"key": "value"}
    assert cnsjob._envvars == {"key": "value"}

    with pytest.raises(ValueError):
        cnsjob.envvars = "wrong"


def test_cnsjob_cns_exec_setter(cnsjob, mocker):

    with tempfile.NamedTemporaryFile() as f:
        f.file.write(b"")
        f.file.flush()
        f.file.seek(0)
        os.chmod(f.name, 0o755)

        mocker.patch("haddock.libs.libsubprocess.global_cns_exec", f.name)

        cnsjob.cns_exec = f.name

    with pytest.raises(ValueError):
        cnsjob.cns_exec = "wrong"


def test_cnsjob_run(cnsjob, mocker):

    mock_popen = mocker.patch("subprocess.Popen")
    mock_popen_instance = MagicMock()
    mock_popen.return_value = mock_popen_instance
    mock_popen_instance.communicate.return_value = (b"output", None)

    mocker.patch("builtins.open", mocker.mock_open())
    mocker.patch("haddock.libs.libsubprocess.gzip_files", return_value=None)

    # Try all possible combinations of compress flags
    for comb in itertools.product([True, False], repeat=3):
        compress_inp, compress_out, compress_seed = comb
        result = cnsjob.run(
            compress_inp=compress_inp,
            compress_out=compress_out,
            compress_seed=compress_seed,
        )

        assert result == b"output"


# Tail of a real CNS run that stopped on a fatal error. CNS prints the
# specific error, then this banner, then its memory and timing summary.
CNS_ABORT_TAIL = [
    "   (CNS is in mode: SET ABORT=NORMal END)",
    " *****************************************************",
    " ABORT mode will terminate program execution. ",
    " *****************************************************",
    " Program will stop immediately.",
    "          ====================================================",
    "           Maximum dynamic memory allocation:  4936473744 bytes",
    "           Program stopped at: 21:52:30 on 30-Dec-2026",
    "           CPU time used:    5575.4004 seconds",
    "          ====================================================",
]


def cns_stdout(*blocks):
    """Join blocks of lines the way CNS writes them to stdout."""
    lines = [line for block in blocks for line in block]
    return bytes(os.linesep.join(lines), encoding="utf-8")


def test_contains_cns_stdout_error_clean_run():
    """A run that did not abort is not reported as an error."""
    out = cns_stdout(
        [
            " NBONDS: found   645352 intra-atom interactions",
            " NBONDS: found       46 nonbonded violations",
            " CNSsolve>stop",
            "          ====================================================",
            "           Maximum dynamic memory allocation:  4936473744 bytes",
            "           CPU time used:    5575.4004 seconds",
            "          ====================================================",
        ]
    )

    assert CNSJob.contains_cns_stdout_error(out) is False


def test_contains_cns_stdout_error_internal_error_marker():
    """The pre-existing '^^^^^' marker is still detected."""
    out = cns_stdout([" %PARSER-ERR: syntax error", " ^^^^^"])

    assert CNSJob.contains_cns_stdout_error(out) is True


@pytest.mark.parametrize("known_error", list(KNOWN_ERRORS))
def test_contains_cns_stdout_error_known_errors(known_error):
    """Every listed error is detected when CNS aborts on it."""
    out = cns_stdout([f" %{known_error}"], CNS_ABORT_TAIL)

    assert CNSJob.contains_cns_stdout_error(out) is True


def test_contains_cns_stdout_error_unlisted_fatal_abort():
    """A fatal error that is not listed is detected from the abort banner.

    Without this the job returns no error although CNS stopped before
    writing its output, and the module only notices at the end of the run
    that the model is missing.
    """
    out = cns_stdout(
        [" %SOMETHING error encountered: AN ERROR NOBODY LISTED YET"],
        CNS_ABORT_TAIL,
    )

    assert CNS_FATAL_ABORT not in "".join(KNOWN_ERRORS)
    assert CNSJob.contains_cns_stdout_error(out) is True


def test_contains_cns_stdout_error_abort_after_long_output():
    """The banner is found although the error itself is far from the end.

    A failing job can print hundreds of MB of close-contact warnings between
    the error and the end of the run, and only the tail of stdout is read.
    """
    spam = [
        '%atoms "A   -1   -MET -CA  " and "A   -2   -ALA -CB  " only  0.25 A apart'
    ] * 20000
    out = cns_stdout(
        [" %SWEEPOUT2 error encountered: THERE IS A ZERO DETERMINANT"],
        spam,
        CNS_ABORT_TAIL,
    )

    assert len(out) > 24000
    assert CNSJob.contains_cns_stdout_error(out) is True
