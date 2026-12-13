import sys

from .gui import main

# Guard: the 3D loader reads volumes in spawned worker processes, which
# re-import the main module — without it every worker would open a window.
if __name__ == "__main__":
    sys.exit(main())
