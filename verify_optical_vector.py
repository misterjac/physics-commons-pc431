"""Reanalyse experimental, near-IR vector-field sections in Zdagkas et al.

Default: replay sufficient statistics from optical_vector_output.txt.
--source PATH: re-extract from the authors' arXiv:2101.11651 source archive.
"""
import argparse
import hashlib
import io
import tarfile
from pathlib import Path

import numpy as np

IMAGE_NAME = 'reconstruct_radial_pft.png'
IMAGE_HASH = 'e45fc1564b1e1ab20abd726a47945a327a8d2d9a6eee9fd26dbb43cc4cd07807'
WINDOWS = (36, 42, 48)
# Name; time zero, pixels/50 fs; spatial zero, pixels/mm; row and column
# bounds (aperture excludes labels); colour-bar x, start and stop rows.
PANELS = (
    ('Ex', 372.5, 166., 578.5, 80.5, (137, 537), (185, 550), 676, (92, 576)),
    ('Ey', 379.5, 172., 1261.5, 95.8, (810, 1220), (185, 560), 690, (776, 1258)),
)


def extract(source):
    from PIL import Image
    with tarfile.open(source) as archive:
        data = archive.extractfile(IMAGE_NAME).read()
    assert hashlib.sha256(data).hexdigest() == IMAGE_HASH
    raster = np.asarray(Image.open(io.BytesIO(data)).convert('RGB')).astype(float)
    records = []
    for name, tzero, tscale, rzero, rscale, rows, cols, cbx, cby in PANELS:
        y0, y1 = rows
        x0, x1 = cols
        colors = raster[y0:y1, x0:x1, :]
        palette = raster[cby[0]:cby[1], cbx, :]
        unique, inv = np.unique(colors.reshape(-1, 3), axis=0, return_inverse=True)
        index = ((unique[:, None, :] - palette[None, :, :])**2).sum(axis=2).argmin(axis=1)
        field = 1 - 2*index[inv].reshape(colors.shape[:2])/(len(palette)-1)
        t = 50*(tzero-np.arange(x0, x1))/tscale
        pos = (rzero-np.arange(y0, y1))/rscale
        intensity = field**2
        background = np.median(intensity[:, abs(t)>45], axis=1)
        intensity = np.maximum(0, intensity-background[:, None])
        # Five neighbouring rendered rows per spatial sample. Store intensity
        # and its first time moment for three windows independently.
        for start in range(0,len(pos)-4,5):
            spot = slice(start, start+5)
            integrated = intensity[spot].mean(axis=0)
            stats = []
            for window in WINDOWS:
                take = abs(t) <= window
                stats.extend((integrated[take].sum(), integrated[take]@t[take]))
            records.append((name, np.mean(pos[spot]), *stats))
    return records


def summaries(records):
    for name, *_ in PANELS:
        values = np.array([r[1:] for r in records if r[0] == name])
        pos = values[:,0]
        for j, window in enumerate(WINDOWS):
            power, moment = values[:,1+2*j:3+2*j].T
            slopes = []
            for cutoff in (.12,.20,.30):
                keep = power > cutoff*power.max()
                weights = np.sqrt(power[keep])
                slopes.append(np.polyfit(pos[keep],moment[keep]/power[keep],1,w=weights)[0])
            print(f'{name} |t| <= {window} fs; slopes (fs/mm), 12%,20%,30% thresholds: '+
                  ' '.join(f'{v:+.3f}' for v in slopes))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source')
    args = parser.parse_args()
    if args.source:
        records = extract(args.source)
    else:
        saved = Path(__file__).with_name('optical_vector_output.txt').read_text()
        records = [(p[1], *map(float,p[2:])) for line in saved.splitlines()
                   if (p:=line.split()) and p[0]=='ROW']
    summaries(records)
    if args.source:
        print('ROW comp pos_mm sum36 sum36t sum42 sum42t sum48 sum48t'.replace('ROW','columns'))
        for name, *numbers in records:
            print('ROW',name,*(f'{v:.8f}' for v in numbers))


if __name__ == '__main__':
    main()
