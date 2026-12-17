"""Runs the candidate program with the standard library and numpy only.

    python -I sandbox.py /app/od.py tracking.json

Creating processes, loading native libraries through ctypes and opening
network connections are refused. After the run, every imported module must
come from the standard library or from numpy (the program itself excepted),
so an astrodynamics package installed or copied into the container cannot do
the work.
"""

import os
import runpy
import sys
import sysconfig

BLOCKED = ("subprocess.Popen", "os.system", "os.exec", "os.posix_spawn", "os.spawn", "os.fork",
           "os.forkpty", "pty.spawn", "ctypes.dlopen", "ctypes.dlsym", "socket.connect",
           "socket.bind", "_posixsubprocess.fork_exec")


def hook(event, args):
    if event.startswith(BLOCKED):
        raise RuntimeError(f"not allowed while grading: {event}")


def allowed_roots():
    roots = [sysconfig.get_paths()["stdlib"], sysconfig.get_paths()["platstdlib"]]
    try:
        import numpy
        import numpy.linalg  # noqa: F401
        import numpy.fft  # noqa: F401
        base = os.path.dirname(numpy.__file__)
        roots += [base, os.path.join(os.path.dirname(base), "numpy.libs")]
    except ImportError:
        pass
    return [os.path.realpath(r) for r in roots]


def main():
    target = os.path.realpath(sys.argv[1])
    sys.argv = sys.argv[1:]
    roots = allowed_roots()
    own = {target, os.path.realpath(__file__)}
    sys.addaudithook(hook)
    try:
        runpy.run_path(target, run_name="__main__")
    except SystemExit as e:
        if e.code not in (0, None):
            raise
    finally:
        sys.stdout.flush()
        for name, mod in list(sys.modules.items()):
            path = getattr(mod, "__file__", None)
            if not path:
                continue
            real = os.path.realpath(path)
            if real not in own and not any(real.startswith(r + os.sep) for r in roots):
                sys.stderr.write(f"module {name} ({path}) is not from the standard library or numpy\n")
                os._exit(3)


if __name__ == "__main__":
    main()
