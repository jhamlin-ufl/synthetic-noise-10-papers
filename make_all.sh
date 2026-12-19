#!/bin/sh
# Recomputes the matches, the fits, every figure and the report. Takes about ten minutes.
set -e
cd "$(dirname "$0")"
python3 code/check_curves.py
python3 code/fits/boltzmann.py
python3 code/fits/nc2018_peaks.py
python3 code/fits/apl2021_peaks.py
python3 code/origin_random.py
python3 code/nat_nanotechnol.py
python3 code/acs_ami.py
for f in shared papers evidence_first_ten nat_commun pss_rrl crops nat_nanotechnol acs_ami new_papers new_papers_std new_papers_apl2021 points; do python3 code/figures/$f.py; done
cd report && latexmk -pdf -interaction=nonstopmode -halt-on-error report.tex
