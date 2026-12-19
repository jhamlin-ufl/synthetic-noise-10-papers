"""Origin's uniform() with the seeding used before version 2016, calculated without Origin.

This is the routine ran1 of Numerical Recipes (first edition), started with the argument 1.
uniform(n) returns the first n numbers of the sequence. Position 1 is index 0.
Run as a script: compares the result with the numbers saved from Origin and writes the part used for Nat. Nanotechnol. 2025.
"""
import csv
from pathlib import Path
import numpy as np

M1, A1, C1 = 259200, 7141, 54773
M2, A2, C2 = 134456, 8121, 28411
M3, A3, C3 = 243000, 4561, 51349


def uniform(n, start=1):
    a = (C1 - start) % M1
    a = (A1 * a + C1) % M1
    b = a % M2
    a = (A1 * a + C1) % M1
    c = a % M3
    table = []
    for _ in range(97):
        a, b = (A1 * a + C1) % M1, (A2 * b + C2) % M2
        table.append((a + b / M2) / M1)
    out = np.empty(n)
    for k in range(n):
        a, b, c = (A1 * a + C1) % M1, (A2 * b + C2) % M2, (A3 * c + C3) % M3
        j = 97 * c // M3
        out[k] = table[j]
        table[j] = (a + b / M2) / M1
    return out


if __name__ == '__main__':
    D = Path(__file__).resolve().parent.parent / 'data' / 'origin'
    u = uniform(642000)
    saved = np.concatenate([np.loadtxt(D / f, delimiter=',', skiprows=1)[:, 1] for f in ('S1_origin_uniform_first50000.csv', 'origin_uniform_50001_60000.csv')])
    print('largest difference from the 60,000 numbers saved from Origin: %.1e' % np.abs(u[:60000] - saved).max())
    with open(D / 'calculated_uniform_627001_642000.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['position', 'uniform'])
        w.writerows((i + 1, repr(float(u[i]))) for i in range(627000, 642000))
