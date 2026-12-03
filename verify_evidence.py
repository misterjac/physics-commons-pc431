"""Reanalyse published points without numerical dependencies.

Optional: supply the arXiv:1509.07396 source tarball as the argument to
repeat the pixel extraction using Pillow. The default uses the same archived
integer pixel centres and derived statistics. Supply --fel-table-text to
recompute the FEL statistics from a layout-preserving text copy of Table 1.
"""
import argparse
import hashlib
import io
from pathlib import Path
import re
import statistics
import tarfile

# Géneaux et al. arXiv figure3.png, panel B. Vertical pixel, from top.
# Last marker is light over a pale wedge, so individual search boxes exclude
# that wedge. The chosen column passes through the light marker centre.
MARKERS = [(1750, 754), (1908, 710), (2066, 509), (2224, 360),
           (2386, 251), (2544, 129), (2702, 119)]
SAVED_CENTRES = [754, 710, 509, 360, 250, 128, 118]
SOURCE_HASH = '7af50a259a803e796c56a5b1f4a106220a87d5d7ec924256d12cdceecddd91e5'
# Our reconstruction-minus-measurement residuals in eV, and duration order
# statistics in fs (minimum, median, maximum), from Azzolin et al., Table 1.
FEL_RESIDUALS = [.01, .02, -.03, 0., -.03, -.05, -.05, -.01, -.01]
FEL_DURATION_SUMMARY = (9.3, 11.9, 17.4)


def fel_statistics(path):
    lines = path.read_text().split("Table 1 Key parameters", 1)[0].splitlines()
    rows = []
    for line in lines:
        cells = line.strip().rstrip('*').split()
        if len(cells) == 8 and cells[0] == str(len(rows) + 1):
            if all(re.fullmatch(r'[+-]?\d+\.\d+', cell) for cell in cells[1:]):
                rows.append([float(cell) for cell in cells[1:]])
    if len(rows) != 9:
        raise ValueError("Expected the nine numbered rows of Table 1 in arXiv:2608.00153v2")
    residuals = [row[1] - row[0] for row in rows]
    durations = [row[4] for row in rows]
    return residuals, (min(durations), statistics.median(durations), max(durations))


def extract(filename):
    from PIL import Image
    with tarfile.open(filename) as archive:
        data = archive.extractfile('figure3.png').read()
    assert hashlib.sha256(data).hexdigest() == SOURCE_HASH
    panel = Image.open(io.BytesIO(data)).convert('RGB')
    assert panel.size == (2898, 2110)
    ys = []
    for x, rough in MARKERS:
        selected = [y for y in range(rough-8, rough+9)
                    if min(panel.getpixel((x, y))) > 195]
        ys.append(round(statistics.mean(selected)))
    assert ys == SAVED_CENTRES
    return ys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source_tar', nargs='?')
    parser.add_argument('--fel-table-text', type=Path)
    args = parser.parse_args()
    ys = extract(args.source_tar) if args.source_tar else SAVED_CENTRES
    # Labelled ticks are centred at 22,169,316,...,757 (1600,...,1100 as).
    delay = [1600-(y-22)*100/147 for y in ys]
    print('Geneaux Fig. 3B, sidebands 10,12,14,16,18,20,22; group delays (as):',
          ' '.join(f'{v:.0f}' for v in delay))
    print(f'SB20 minus SB12: {delay[5]-delay[1]:.1f} as; per two-order step: {(delay[5]-delay[1])/4:.1f} as')
    print(f'SB22 minus SB10: {delay[-1]-delay[0]:.1f} as')
    if args.fel_table_text:
        diffs, duration_summary = fel_statistics(args.fel_table_text)
    else:
        diffs, duration_summary = FEL_RESIDUALS, FEL_DURATION_SUMMARY
    minimum, median, maximum = duration_summary
    print(f'Azzolin Table 1 bandwidth residual (eV) minimum {min(diffs):.3f}, maximum {max(diffs):.3f}, mean {statistics.mean(diffs):.3f}, mean absolute {statistics.mean(map(abs,diffs)):.3f}')
    print(f'Fitted duration range {minimum:.1f} to {maximum:.1f} fs; median {median:.1f} fs')
    print(f'Fringe selection {6025/13068:.1%}; high-quality delay fits {2654/13068:.1%} of initial or {2654/6025:.1%} of fringe-selected shots')


if __name__ == '__main__':
    main()
