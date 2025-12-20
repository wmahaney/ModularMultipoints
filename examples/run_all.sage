load("main.sage")

import os
import subprocess
import sys

SAGE = sys.executable 

script_dir = os.path.dirname(os.path.abspath(__file__))
this_file = os.path.basename(__file__)

for filename in os.listdir(script_dir):
    if filename.endswith(".sage") and filename != this_file:
        subprocess.run([SAGE, os.path.join(script_dir, filename)], check=True)
