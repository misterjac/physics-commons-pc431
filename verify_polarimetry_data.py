"""Extract or replay polarization-dependent XUV interference, Kong et al., Fig. 4b."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re

import numpy as np

FIGURE_SHA = 'dfad9800291959768d39a75efc8985a0febc726cc6df512b84dd4873d35df7d3'
X_FIRST, X_LAST = 1136, 1435
BOXES = ((1142, 1279), (1292, 1430))
MARKS = np.array([1131, 1189, 1246, 1303, 1361, 1418, 1476])
FIT_PERIOD = np.mean(np.diff(MARKS))
XY = np.arange(X_FIRST, X_LAST+1)


def trace(figure):
    from PIL import Image
    if sha256(figure.read_bytes()).hexdigest() != FIGURE_SHA:
        raise ValueError('This coordinate calibration requires the published 1512 x 572 figure')
    pixels = np.asarray(Image.open(figure).convert('RGB'))
    assert pixels.shape == (572, 1512, 3)
    # The labelled legend lies below row 425. Pure curve colours exclude axes, boxes and red guides.
    data = np.full((len(XY),2), np.nan)
    for k,color in enumerate([(0,0,255),(0,127,0)]):
        mask = np.all(pixels[80:425] == color, axis=2)
        for i,col in enumerate(XY):
            yy = np.flatnonzero(mask[:,col]);
            if yy.size:
                data[i,k] = 80 + np.median(yy)
    return data


def fringe(x, y, window, degree, period):
    valid = (x>=window[0]) & (x<=window[1]) & np.isfinite(y)
    x = x[valid]
    local = 2*(x-np.mean(window))/(window[1]-window[0])
    carrier = 2*np.pi*(x-MARKS[0])/period
    design = np.column_stack([local**n for n in range(degree+1)]+[np.cos(carrier), np.sin(carrier)])
    intensity = (486-y[valid])*1.2/(486-69)
    coeff = np.linalg.lstsq(design, intensity, rcond=None)[0]
    sine, cosine = coeff[-1],coeff[-2]
    amplitude = np.hypot(sine,cosine)
    rms = np.sqrt(np.mean((design@coeff-intensity)**2))
    return np.angle(cosine-1j*sine), amplitude, rms, len(x)


def evaluate(traces, origin=0, crop=0, degree=2, period=FIT_PERIOD, dense=False):
    if dense:
        x = XY
    else:
        # The calibrated X axis spans 60 positions in 421 rendered pixels.
        points = np.rint(1074 + (np.arange(61)+origin)*421/60).astype(int)
        x = points[(points>=X_FIRST)&(points<=X_LAST)]
    fitted=[]
    for left,right in BOXES:
        fitted.append([fringe(x, traces[x-X_FIRST,k], (left+crop,right-crop), degree,period) for k in (0,1)])
    angles = np.array([[s[0] for s in row] for row in fitted])
    differences = np.degrees(np.angle(np.exp(1j*(angles[:,0]-angles[:,1]))))
    return float((differences[1]-differences[0])%360),differences,fitted


def report(data):
    value,rel,stats = evaluate(data)
    print(f'Figure SHA-256 {FIGURE_SHA}; average red guide spacing {FIT_PERIOD:.3f} figure px, {FIT_PERIOD*60/421:.4f} detector px')
    print('Central quadratic fits, analyzer, phase [degrees], modulation [plot units], residual RMS [plot units], sampled points')
    for box,label in enumerate(('left','right')):
        for k,pol in enumerate(('p','s')):
            phase, amplitude,rms,count=stats[box][k]
            print(f'  {label} {pol}: {np.degrees(phase):+.3f}, {amplitude:.5f}, {rms:.5f}, {count:d}')
    print(f'Apparent local p-minus-s fringe phases {rel[0]:+.3f}, {rel[1]:+.3f} deg')
    print(f'Differential Jones fringe phase {value:.3f} deg modulo 360; distance from a pi flip {abs(180-value):.3f} deg')
    dense = evaluate(data,dense=True)[0]
    print(f'All rendered columns, quadratic baseline: {dense:.3f} deg (diagnostic check only)')
    variants = [evaluate(data,origin,crop,degree,period)[0] for origin in (-.25,0,.25)
                for crop in (0,3.5,7) for degree in (1,2,3) for period in FIT_PERIOD*np.array([.99,1.,1.01])]
    p = np.percentile(variants,[0,10,50,90,100]); assert p[0]>90 and p[-1]<270
    print(f'{len(variants)} sensitivity fits, min/p10/median/p90/max in degrees: '+', '.join(f'{v:.3f}' for v in p))
    print(f'Maximum displacement from 180 deg in that family {max(abs(np.array(variants)-180)):.3f} deg')
    assert 170<value<176


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--figure',type=Path)
    parser.add_argument('--archive',type=Path, default=Path(__file__).with_name('polarimetry_data_output.txt'))
    args=parser.parse_args()
    if args.figure:
        data=trace(args.figure)
    else:
        rows=re.search(r'^BEGIN PANEL TRACES\n(.*?)^END PANEL TRACES$',args.archive.read_text(),re.S|re.M)
        if rows is None: raise ValueError('Missing panel rows')
        numeric=np.fromstring(rows[1],sep=' ').reshape(-1,3)
        assert np.array_equal(numeric[:,0], XY)
        data=numeric[:,1:]
    report(data)
    if args.figure:
        print('BEGIN PANEL TRACES')
        for i,(p,s) in enumerate(data):
            print(f'{XY[i]} {p:.1f} {s:.1f}')
        print('END PANEL TRACES')

if __name__=='__main__':
    main()
