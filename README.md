# Synthetic noise in the data of ~~ten~~ 17 papers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25250593.svg)](https://doi.org/10.5281/zenodo.25250593)

This repository holds the data and code behind the report *Synthetic noise from Origin's random-number generator in the data of seventeen papers, 2014–2025* by James Hamlin, Department of Physics, University of Florida. The report is in [`report/report.pdf`](report/report.pdf).

In the seventeen papers, noise on some of the curves presented as measured matches the output of `uniform()`, the random-number function of the plotting program Origin. With the files here, the matches, the fits and the plots in the report can be recomputed.

**Version 2.0** adds seven papers: J. Supercond. Nov. Magn. 28, 431 (2015), Nat. Commun. 9, 4927 (2018), J. Mater. Sci.: Mater. Electron. 30, 6688 (2019), ACS Appl. Mater. Interfaces 11, 17654 (2019), Appl. Phys. Lett. 118, 022408 (2021), Phys. Status Solidi RRL 17, 2200513 (2023) and Nat. Nanotechnol. 20, 1764 (2025). It also adds code that calculates Origin's random numbers without Origin. The results for the ten papers of version 1 are unchanged. The name of the repository still has the "10" of the first version, so that existing links keep working.

![The same noise in two papers and in the output of Origin](report/figures/readme_figure.png)

*The same noise in two papers. Top: resistance values from the Source Data file of Nat. Commun. 11, 3291 (2020). Middle: 100 consecutive points of a microwave-loss curve in Fig. 2 of Phys. Rev. Applied 13, 024012 (2020), read from the published figure. Bottom: numbers 6954 to 7053 from Origin's random-number generator. Nothing has been subtracted or smoothed (Fig. 1 of the report).*

## Quick check without code

Section 3 of the report gives a test that needs only a spreadsheet program. It uses two files:

- `data/deposited/41467_2020_16987_MOESM3_ESM.xls`, the Source Data file of Nat. Commun. 11, 3291 (2020)
- `data/origin/S1_origin_uniform_first50000.csv`, the first 50,000 numbers from Origin

Readers with Origin can generate the numbers themselves with `data/origin/regenerate_in_origin.ogs`.

A second test uses the deposited data of Nat. Nanotechnol. 20, 1764 (2025):

- `data/deposited/7hy5n477tj_v1/fig2c - RvI - sample NbC.txt`, column `H1.85T`, the first 61 values (24 to 36 µA)
- `data/origin/calculated_uniform_627001_642000.csv`, positions 633,461 to 633,521

The correlation of the two columns is 0.994, with nothing subtracted or smoothed.

## Contents

| Path | Contents |
|---|---|
| `report/` | the report (LaTeX and PDF) and its figures |
| `data/points/` | the affected curves of five papers added in version 2.0, with the position of the Origin random number of every point (see Format) |
| `data/affected_curves.csv` | file S2 of the report: the curves with a match in fourteen of the papers, and the positions of the random numbers |
| `data/affected_deposited_columns.csv` | the same for the deposited data of Nat. Commun. 11, 3291 (2020) |
| `data/affected_nat_nanotechnol_2025.csv` | the same for the deposited data of Nat. Nanotechnol. 20, 1764 (2025) |
| `data/affected_acs_ami_2019.csv` | the same for ACS Appl. Mater. Interfaces 11, 17654 (2019), where the random numbers were found in the difference between two curves |
| `data/papers/` | every curve that could be read from the figures of the ten papers of version 1, and the 16 curves of Fig. 2 of ACS Appl. Mater. Interfaces 11, 17654 (2019) |
| `data/curve_index.csv` | one line per curve file: figure, color, number of points, and whether it is among the affected curves |
| `data/source_files.csv` | the figure files that were read, with links and SHA-256 checksums |
| `data/deposited/` | the Source Data file of Nat. Commun. 11, 3291 (2020), and five files of the data set of Nat. Nanotechnol. 20, 1764 (2025), [doi:10.17632/7hy5n477tj.1](https://doi.org/10.17632/7hy5n477tj.1) |
| `data/origin/` | random numbers generated with Origin 2019b: file S1 of the report (the first 50,000) and the next 10,000. The code calculates the numbers it needs with `code/origin_random.py`, which agrees with these files. Positions 627,001 to 642,000, used for Nat. Nanotechnol. 20, 1764 (2025), are also given as a file |
| `code/` | the analysis and the figures. `origin_random.py` calculates Origin's random numbers, `check_curves.py` tests every curve in file S2, `nat_nanotechnol.py` and `acs_ami.py` hold the analysis of two of the papers added in version 2.0, `fits/` holds the fits, and `figures/` draws every figure of the report |
| `results/` | output of the code: correlations, fit parameters and check plots |
| `data/figure_inputs/` | inputs of the report figures that are not in `data/papers/` or `data/points/`: the matched curves of the first ten papers in axis units, and for the papers added in version 2.0 the curves as read and cleaned, the positions of their random numbers and the stored fits |
| `data/published_panels/` | details of the published figures, shown in the report beside the curves read from them |

## All curves are included, not only the affected ones

`data/papers/` contains every curve that could be read from the vector figures of the ten papers of version 1, so that others can analyze them further. **That a curve is included does not mean that there is a problem with it.** The curves with a clear match are listed in the four `affected` files. That a curve is not listed there does not mean that it is free of random numbers.

Curves can be read in this way only from vector images. The following figures are photographs, maps, sketches or raster images of plots, and no curves were read from them (arXiv versions and numbering):

| Paper | Figures |
|---|---|
| Meas. Sci. Technol. 26, 035502 (2015) | 1 |
| Appl. Phys. Lett. 112, 152601 (2018) | 1 |
| Phys. Rev. Applied 11, 054064 (2019) | 1 |
| Phys. Rev. Applied 13, 024012 (2020) | 3, 4 |
| Nat. Commun. 11, 3291 (2020) | 1, 4, 5 |
| Phys. Rev. B 105, 214507 (2022) | 1, 3, 4 |

### Format

Each curve file has two columns, `x_pt` and `y_pt`: the horizontal and vertical position on the page in units of 1/72 inch, with y upward. The rows are in the order in which the figure was drawn. The test for random numbers does not need axis units. To convert to units, use the tick marks in `<figure>_ticks.csv` and the printed numbers in `<figure>_labels.csv`. The files are named by kind (`line` or `markers`). Some figures draw the same data as a line and as markers, or draw an outline on top of a symbol. Such repeats are noted in `data/curve_index.csv`. A few files hold arrows, guides to the eye, legend symbols or printed characters.

Coordinates come directly from the EPS file where possible. For the other figures, the file was converted to SVG first. `data/source_files.csv` states which. It also gives a SHA-256 checksum for each file, which identifies the exact version that was read. To check a downloaded file, compare the output of `sha256sum FILE` (Linux) or `shasum -a 256 FILE` (Mac) with the value in the table.

In `data/affected_curves.csv`, `first_row` is the row of the curve file at which the match begins, and `origin_numbers` gives the first and last position in Origin's sequence, counted from 1. Several ranges mean that the curve contains the sum of them, or, where points are missing, that they follow each other along the curve. `correlation` compares the noise of the curve with the random numbers. Where points are missing from the figure file, the curve is compared in sections of 40 points. `correlation` is then the median over the sections that match, and `sections_matched` gives their number.

For the curves in `data/points/` the file itself gives, for each point, the position of its Origin random number (`position`, and `position_2` where a curve contains the sum of two stretches). This covers curves that use every second, third, fourth or seventh number, and curves with points missing. The column `numbers` of file S2 says whether the numbers themselves or their derivative, U(n+1) − U(n−1), are used (Appl. Phys. Lett. 118, 022408 (2021)). For the spectra of Nat. Commun. 9, 4927 (2018), whose noise size changes along the spectrum, `method` is `scaled residual`: the residual is divided by its local scatter before the comparison. In `data/points/2023_pssRRL_17_2200513/`, the column `used` marks the points away from the peaks, over which the correlation is computed. The coordinates in `data/points/` are in the units of the figure where these were known, and otherwise in page units.

Two papers need a note:

- **Appl. Phys. Lett. 104, 052603 (2014)** was read from the journal PDF. `page3` holds Figs. 3 and 4, and `page4` holds Fig. 5. Fig. 2 and the 11 T curve of Fig. 5 could not be read. The axis numbers of Fig. 5 are stored as shapes, so the tick positions were entered by hand in `code/figures/panels.py`.
- **Nat. Commun. 11, 3291 (2020)** was read from both versions. `fig2`, `fig3` and `fig6` are Figs. 2, 3 and 7 of the journal, read from the arXiv files. `journal_p3`, `journal_p4` and `journal_p8` are pages of the journal PDF with Fig. 2, Figs. 3 and 4, and Fig. 7. The plotted temperatures of Fig. 7(c) contain the same random numbers as the deposited temperature column.

The method used to read curves from figures is described in [arXiv:2210.10766](https://arxiv.org/abs/2210.10766). Code for applying it to other figures is available in [vextract](https://github.com/jhamlin-ufl/vextract/releases/tag/v1.1.0).

## Running the code

Python 3.10 or later, and LaTeX with `latexmk` for the report:

```
pip install -r requirements.txt
./make_all.sh
```

This takes a few minutes. `code/check_curves.py` alone recomputes the correlation of every affected curve with the random numbers and compares it with `data/affected_curves.csv`. The scripts in `code/figures/` draw every figure of the report into `report/figures/`, from which the report is built. For the papers added in version 2.0, `code/figures/points.py` also draws the curves of `data/points/` with their random numbers into `results/figures/`.

## License and credits

The code is under the MIT license. The report, the extracted data and the tables are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The details of published figures in `data/published_panels/` and `report/figures/nc2020_fig4.png`, and the files in `data/deposited/`, come from the papers cited in the report and remain under their original terms. The figures and Source Data of Nat. Commun. 11, 3291, Sci. Rep. 7, 13740 and Phys. Rev. B 105, 214507, and the figures and data set of Nat. Nanotechnol. 20, 1764, are under CC BY 4.0.

This work was inspired by [Blacklight](https://blacklight.science) (blacklight.science) and its article ["Hundreds of papers report randomly generated numbers as data"](https://blacklight.science/posts/papers-report-rng-data/) (December 10, 2026).

Claude (Anthropic) was used, under the author's direction, to write the code, read the curves, carry out the comparisons, make the plots and draft the text.
