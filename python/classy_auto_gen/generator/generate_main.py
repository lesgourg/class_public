"""
Runs all the scripts to auto-generate cclassy_auto.pxd and
partially generate classy_auto.pyx
Author: Fynn Janssen, July 2025
"""

import subprocess
import sys
import time
import os

dirname     = os.path.dirname(__file__)


# Automatically generate the wrapper by calling the subscripts:
# generate_sizes:       generates classy_sizes.py
# generate_pxd:         generates cclassy_auto.pxd
# generate_structures:  generates classy_structures.pyx (classes exposing
#                       the C enums, structures and functions)
# generate_pyx:         merges classy_basics.pyx and classy_structures.pyx into classy_auto.pyx


# List of files to execute in order
files_to_run = ['generate_sizes.py', 'generate_pxd.py', 'generate_structures.py', 'generate_pyx.py']

t = time.time()
try:
    for file in files_to_run:
        result = subprocess.run([sys.executable, os.path.join(dirname, file)], check=True)
except subprocess.CalledProcessError:
    print("\n" + "=" * 80)
    print("ERROR: The python wrapper could not be generated automatically.")
    print("To see the underlying error, retry manually to generate the wrapper with:")
    print("   $ python python/classy_auto_gen/generator/generate_main.py")
    print("=" * 80 + "\n")
    # The next line aborts the build of classy when the wrapper could not be generated automatically.
    sys.exit(1)
print(f"Time to generate the wrapper: \033[92m{time.time()-t:.2f}s\033[0m")
