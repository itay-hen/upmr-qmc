#!/bin/sh
# Run from general/ after make. Needs python3 with numpy and scipy.
# FLIP_SEEDS (default 12) and FLIP_JOBS (default: all cores) set the size of the run.
set -eu
python3 flip/check.py
exec python3 flip/multi.py
