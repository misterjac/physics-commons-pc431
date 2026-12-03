"""Synthetic square-law spatial interferometer and coherent-atom spectral shearing test."""
from collections import defaultdict, deque
from math import pi, sqrt

import numpy as np


def main():
    rng = np.random.default_rng(431)
    energies = np.arange(9)
    pixels = [(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1) if (x, y) != (0, 0)]
    nodes = [(k, pos, pol) for k in energies for pos in pixels for pol in (0, 1)]
    index = {n: i for i, n in enumerate(nodes)}
    def field(n):
        k, (x, y), pol = n
        r = (0.8 + .12*x + .04*k) * (1 if pol == 0 else .7 + .05*y)
        phase = np.angle(x + 1j*y) + .08*k*k + .09*x*k + .04*y*k*k + pol*(.6 + .2*x*k - .13*y*k)
        return r*np.exp(1j*phase)
    signal = np.array([field(n) for n in nodes])
    edges = []
    for i, (k, (x, y), pol) in enumerate(nodes):
        for dest in [(k, (x+1, y), pol), (k, (x, y+1), pol)]:
            if dest in index:
                edges.append((i, index[dest], 'spatial'))
        if pol == 0:
            edges.append((i, index[k, (x, y), 1], 'Jones'))
    anchor = (1, 0)
    for k in energies[:-1]:
        edges.append((index[k, anchor, 0], index[k+1, anchor, 0], 'atom'))
    n = len(nodes)
    shots = 100000
    ixs = np.array([e[0] for e in edges]); jxs = np.array([e[1] for e in edges])
    gains = np.array([.73*np.exp(.51j) if t == 'atom' else .87*np.exp(-.14j) for _, _, t in edges])
    phase = np.array([1, 1j, -1, -1j])
    ideal = abs(signal[ixs, None] + phase*gains[:,None]*signal[jxs,None])**2
    counts = rng.poisson(shots*ideal)/shots
    def demodulate(I):
        return ((I[:,0]-I[:,2]) + 1j*(I[:,3]-I[:,1]))/(4*gains)
    C = signal[jxs]*signal[ixs].conj()
    err = max(abs(demodulate(ideal)-C)); assert err < 3e-15
    obs = demodulate(counts)
    eta = abs(obs-C)/abs(C)
    assert max(eta)<1
    links = defaultdict(list)
    for m, (i, j, _) in enumerate(edges):
        z = obs[m]/abs(obs[m]); bound = np.arcsin(eta[m]); links[i].append((j, z, bound)); links[j].append((i,z.conjugate(),bound))
    root = index[4,anchor,0]; recovered = {root: 1.+0j}; bounds = {root:0.}; queue = deque([root]);
    while queue:
        i = queue.popleft()
        for j,z,h in links[i]:
            if j not in recovered:
                recovered[j] = recovered[i]*z; bounds[j]=bounds[i]+h;queue.append(j)
    assert len(recovered)==n
    z = np.array([recovered[i] for i in range(n)])
    ground = signal/abs(signal); ground *= ground[root].conjugate()
    delta = abs(np.angle(z*ground.conjugate())); tree_bound = np.array([bounds[i] for i in range(n)])
    assert np.all(delta<=tree_bound+1e-12)
    # Average products render a different time profile invisible without energy links.
    shifted = signal*np.exp(.19j*np.array([k*k for k,_,_ in nodes])); C2=shifted[jxs]*shifted[ixs].conj()
    spatial = np.array([t!='atom' for _,_,t in edges]); assert max(abs((C2-C)[spatial]))<2e-15
    assert max(abs((C2-C)[~spatial]))>1
    # Photocurrent, calibration and edge-variance check by independent Poisson experiments.
    g = gains[-1]; u, v = signal[ixs[-1]], signal[jxs[-1]]
    simulations = rng.poisson(shots*ideal[-1], size=(30000,4))/shots
    Cz = ((simulations[:,0]-simulations[:,2])+1j*(simulations[:,3]-simulations[:,1]))/(4*g)
    theoretical = (abs(u)**2+abs(g*v)**2)/(4*shots*abs(g)**2)
    ratio = np.mean(abs(Cz-v*u.conjugate())**2)/theoretical; assert .96<ratio<1.04
    print(f'{n} active Jones samples, {sum(spatial)} spatial/polarization edges, {sum(~spatial)} atomic energy edges')
    print(f'Ideal four-step complex-product error {err:.3g}')
    print(f'Synthetic Poisson scale {shots} counts per unit intensity; max measured fractional edge error {max(eta):.6f}')
    print(f'Tree phase RMSE {np.sqrt(np.mean(delta**2)):.6f} rad; worst {max(delta):.6f} rad; max path bound {max(tree_bound):.6f} rad')
    print(f'Unobservable common spectral chirp: worst spatial change {max(abs((C2-C)[spatial])):.3g}, worst atomic change {max(abs((C2-C)[~spatial])):.6f}')
    print(f'Atomic single-edge complex MSE: simulated/exact {ratio:.6f} ({len(Cz)} independent repetitions)')
    amplitude = .8
    for q in (12,70,408):
        discrepancy = abs(np.exp(2j*pi*q*sqrt(2))-1)
        center = 1/(4*q)
        step = 1/(4*q)
        phase_samples = np.exp(1j*amplitude*np.sin(2*pi*q*np.array([center-step, center, center+step])))
        invariant = phase_samples[0]*phase_samples[2]/phase_samples[1]**2
        assert abs(invariant-np.exp(-2j*amplitude)) < 1e-12
        print(f'Two shears 1 and sqrt(2), Fourier index {q}: linear phase discrepancy {discrepancy:.6f}, '
              f'nonlinear discrepancy <= {amplitude*discrepancy:.6f}, distance from affine phases >= {abs(1-invariant)/4:.6f}')

if __name__ == '__main__':
    main()
