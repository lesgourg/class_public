"""
This file only exists so that `cd python && pip install .` keeps working.
The actual build logic (which wrapper to build, old or new, include dirs,
the libclass.a build step, etc.) lives in the repository's root setup.py,
and is not duplicated here -- edit the WRAPPER switch there, not this file.
"""
import os
import runpy

_root_dir = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.chdir(_root_dir)
runpy.run_path(os.path.join(_root_dir, "setup.py"), run_name="__main__")
