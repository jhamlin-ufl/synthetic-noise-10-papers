#!/bin/sh
# Recomputes the matches, the fits, every figure and the report. Takes a few minutes.
set -e
cd "$(dirname "$0")"
python3 code/check_curves.py
python3 code/fits/boltzmann.py
python3 code/origin_random.py
python3 code/nat_nanotechnol.py
python3 code/acs_ami.py
for f in shared papers nat_commun pss_rrl crops nat_nanotechnol acs_ami points; do python3 code/figures/$f.py; done
cd report && latexmk -pdf -interaction=nonstopmode -halt-on-error report.tex
