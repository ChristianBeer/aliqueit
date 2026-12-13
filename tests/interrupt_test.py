import os
from pathlib import Path
import select
import shlex
import signal
import subprocess
import sys
import tempfile
import time


def mock_ecm():
    fifo = 3

    def record(signum, frame):
        os.write(fifo, (str(signum) + "\n").encode())

    signal.signal(signal.SIGINT, record)
    signal.signal(signal.SIGTERM, record)
    os.write(fifo, b"ready\n")
    while True:
        signal.pause()


def read_events(fd, deadline, until_ready=False):
    data = b""
    while time.monotonic() < deadline:
        readable, _, _ = select.select([fd], [], [], 0.1)
        if not readable:
            continue
        chunk = os.read(fd, 4096)
        if not chunk:
            if until_ready:
                time.sleep(0.01)
                continue
            return data, True
        data += chunk
        if until_ready and b"ready\n" in data:
            return data, False
    raise TimeoutError("timed out waiting for mock ECM")


def mock_running(fd):
    # EOF also detects an exited mock that has not yet been reaped.
    while True:
        try:
            if not os.read(fd, 4096):
                return False
        except BlockingIOError:
            return True


def run_test(binary):
    with tempfile.TemporaryDirectory(prefix="aliqueit-interrupt-") as directory:
        work = Path(directory)
        os.mkfifo(work / "mock.events")
        fifo = os.open(work / "mock.events", os.O_RDONLY | os.O_NONBLOCK)
        mock = "{} {} --mock".format(
            shlex.quote(sys.executable), shlex.quote(str(Path(__file__).resolve()))
        )
        # Keep the mock's PID and FIFO writer across exec for failure cleanup.
        command = "printf '%s\\n' \"$$\" > mock.pid; exec 3>mock.events; exec " + mock
        (work / "aliqueit.ini").write_text(
            "trial_cutoff = 3\n"
            "ecm_depth = 1 1\n"
            "ecm_cmd = sh -c {}\n"
            "null_device = /dev/null\n".format(shlex.quote(command))
        )
        number = "2000000032000000126"
        try:
            for attempt in range(2):
                mock_pid = None
                mock_exited = False
                if (work / "mock.pid").exists():
                    (work / "mock.pid").unlink()
                with (work / "output.log").open("w+") as output:
                    proc = subprocess.Popen(
                        [binary, "-i", "0", number, "-q", number],
                        cwd=work, stdin=subprocess.DEVNULL, stdout=output,
                        stderr=subprocess.STDOUT,
                    )
                    try:
                        events, closed = read_events(fifo, time.monotonic() + 15, True)
                        if closed or events != b"ready\n":
                            raise RuntimeError("mock ECM did not become ready")
                        mock_pid = int((work / "mock.pid").read_text())
                        os.kill(proc.pid, signal.SIGINT)
                        status = proc.wait(timeout=10)
                        signals, mock_exited = read_events(fifo, time.monotonic() + 2)
                        if status != 130:
                            raise RuntimeError("expected exit status 130, got {}".format(status))
                        expected = "{}\n{}\n".format(
                            int(signal.SIGINT), int(signal.SIGTERM)
                        ).encode()
                        if signals != expected or not mock_exited:
                            raise RuntimeError("unexpected mock signals or mock still running: {!r}".format(signals))
                        if (work / ("alq_" + number + ".elf")).exists():
                            raise RuntimeError("interrupted run wrote a sequence result")
                        if (work / ("alq_" + number + ".ckp")).read_text() != "2\n":
                            raise RuntimeError("interrupted run did not checkpoint its factor")
                        output.flush()
                        output.seek(0)
                        if attempt and "using previously found factor 2" not in output.read():
                            raise RuntimeError("resumed run did not reuse the checkpoint factor")
                    except Exception:
                        output.flush()
                        output.seek(0)
                        print(output.read(), file=sys.stderr)
                        raise
                    finally:
                        if mock_pid is None and (work / "mock.pid").exists():
                            pid_text = (work / "mock.pid").read_text().strip()
                            if pid_text.isdigit():
                                mock_pid = int(pid_text)
                        if mock_pid is not None and not mock_exited and mock_running(fifo):
                            try:
                                os.kill(mock_pid, signal.SIGKILL)
                            except ProcessLookupError:
                                pass
                        if proc.poll() is None:
                            proc.kill()
                            proc.wait()
                if not attempt:
                    with (work / "aliqueit.log").open("a") as log:
                        log.write("\n" + "x" * 110000 + "\n")
        finally:
            os.close(fifo)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--mock":
        mock_ecm()
    else:
        run_test(str(Path(sys.argv[1]).resolve()))
