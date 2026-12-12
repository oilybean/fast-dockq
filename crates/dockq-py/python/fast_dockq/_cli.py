"""Console entry point for the ``fast-dockq`` command."""
import signal
import sys

from . import _core


def main():
    # The search runs in Rust without returning to Python, so let Ctrl-C end the process.
    signal.signal(signal.SIGINT, signal.SIG_DFL)
    sys.exit(_core._cli_main(["fast-dockq", *sys.argv[1:]]))
