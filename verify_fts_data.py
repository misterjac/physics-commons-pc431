"""Reanalyse two measured EUV diffraction frames and the 11-harmonic delay design."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
from PIL import Image


FILES = {
    "delays": ("92314297147840645cdaef5ef8da5b4f", 141037),
    "frame128": ("3d11306d7444911cadd68064370db1c0", 16777410),
    "frame366": ("65fff6058f085579a14d5c4b90c9e08e", 16777410),
}


def require_original(path, key):
    expected_md5, size = FILES[key]
    assert path.stat().st_size == size
    with path.open("rb") as stream:
        assert hashlib.md5(stream.read()).hexdigest() == expected_md5


def delay_matrix(times, alternate, indices):
    orders = np.arange(13, 34, 2)
    frequencies = 299792458. * orders / 1.030e-6
    selected = alternate[indices] if alternate is not None else times[indices, None]
    matrix = np.exp(-2j*np.pi*selected*frequencies) / np.sqrt(len(indices))
    singular = np.linalg.svd(matrix, compute_uv=False)
    gram = np.einsum("ni,nj->ij", matrix.conj(), matrix, optimize=False)
    offdiag = abs(gram-np.eye(len(orders)))
    rank = np.linalg.matrix_rank(matrix)
    floor = singular[-1] if rank == len(orders) else 0.
    return rank, floor, singular[0], np.max(offdiag)


def analyze_times(path):
    per_harmonic = np.loadtxt(path)
    assert per_harmonic.shape == (501,11)
    times = per_harmonic.mean(axis=1)
    # script4_11delays_1024_px_reco.py: the mean inter-peak spacing telescopes
    # to the two terminal fitted indices. The range starts at data[1:]+48.
    fit_low, fit_high = 43.53531114,111.38740714
    half_period_frames = int(len(times)/((fit_high-fit_low)/10))
    inds = 49+np.linspace(0,half_period_frames,11,endpoint=False).astype(int)
    print("GRO.data YA0MNQ v1.0; original MD5 checks passed.")
    print("Effective 11-delay acquisition rows:", list(map(int,inds)))
    print("Frame mean delays, fs: 128 {:.7f}; 366 {:.7f}".format(*(times[[128,366]]*1e15)))
    for desc, idx, alt in [("two observed frames",[128,366],None),
                           ("published 11 delays",inds,None),
                           ("500 delays",np.arange(1,501),None),
                           ("11 delays, individual harmonic fits",inds,per_harmonic)]:
        rank,low,hi,overlap = delay_matrix(times, alt, idx)
        cond = hi/low if low else float("inf")
        print(f"{desc}: rank {rank}/11; min gain {low:.6f}; max gain {hi:.6f}; "
              f"condition {cond:.6f}; max off-diagonal overlap {overlap:.6f}")
    assert delay_matrix(times,None,inds)[0] == 11


def analyze_frames(first, second):
    with Image.open(first) as im:
        a = np.array(im, dtype=float)
    with Image.open(second) as im:
        b = np.array(im, dtype=float)
    assert a.shape == b.shape == (2048,2048)
    n = len(a)
    h = np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(b-a))) / a.size
    dy, dx = 64,512
    y, x = n//2+dy,n//2+dx
    # Direct DFT of the original frames in the authors' centred detector convention.
    pos = np.arange(n)-n//2
    ex, ey = np.exp(-2j*np.pi*pos*dx/n), np.exp(-2j*np.pi*pos*dy/n)
    def single(frame):
        return np.sum(ey*np.einsum("ij,j->i",frame,ex,optimize=False))/frame.size
    za, zb = single(a), single(b)
    print("Centred spatial Fourier bin (dy,dx)=(64,512), normalized by the pixel count:")
    print(f"  frame 128 {za.real:+.9f}{za.imag:+.9f}i; frame 366 {zb.real:+.9f}{zb.imag:+.9f}i")
    print(f"  366 minus 128 {h[y,x].real:+.9f}{h[y,x].imag:+.9f}i; magnitude {abs(h[y,x]):.9f}")
    assert abs(h[y,x]-(zb-za)) < 1e-12
    assert abs(h[n//2-dy,n//2-dx]-h[y,x].conjugate()) < 1e-12
    def patch_rms(y,x):
        return np.sqrt(np.mean(abs(h[y-8:y+9,x-8:x+9])**2))
    sig = patch_rms(y,x)
    comparison = patch_rms(n//2+dx,n//2-dy)
    print(f"  17x17 patch RMS {sig:.7f}; equal-radius perpendicular comparison "
          f"{comparison:.7f}; amplitude ratio {sig/comparison:.4f}")
    print("Direct detector-space sums and conjugate Fourier bin verified.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in FILES:
        parser.add_argument(key, type=Path)
    files = vars(parser.parse_args())
    for key,path in files.items():
        require_original(path,key)
    analyze_times(files["delays"])
    analyze_frames(files["frame128"],files["frame366"])
