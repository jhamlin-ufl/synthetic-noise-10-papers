"""Plot style and helpers of the report figures for the papers added in version 2.0 (the same as in common.py, with the names the
figure scripts use)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import *
from common import FIG
OUT = str(FIG) + '/'


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT + name + '.pdf'); plt.close(fig)
