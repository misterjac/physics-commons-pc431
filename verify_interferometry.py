"""Simulate complex vector-pulse heterodyne imaging with two independent acquisition schemes."""
import numpy as np

PLANCK_EV_FS = 4.135667696
HBAR_EV_FS = PLANCK_EV_FS / (2*np.pi)
N_DELAY = 1024
DT_FS = .020


def field_and_analyzers():
    y,x = np.meshgrid(np.linspace(-1,1,16),np.linspace(-1,1,18),indexing="ij")
    x,y = x[...,None],y[...,None]
    energies = np.arange(N_DELAY//2)*PLANCK_EV_FS/(N_DELAY*DT_FS)
    bins = np.flatnonzero((energies>=30)&(energies<=90))
    energy = energies[bins]
    u = (energy-60)/30
    b = np.exp(-1.6*u*u)
    sx = x-.35*u
    env = b*np.exp(-1.45*(sx*sx+y*y))
    ex = (sx+1j*y)*env*np.exp(1j*(2.5*u*x+1.1*u*y+1.8*u**2))
    ey = (.53+.26j*(x-y))*b*np.exp(-1.7*((x+.18*u)**2+(y-.2*u)**2))
    ey *= np.exp(1j*(-2.1*u*x+2.7*u*y-1.6*u*u+.5*x))
    field = np.stack((ex,ey),axis=-1)
    mat = np.empty((*ex.shape,2,2),dtype=complex)
    mat[...,0,0] = (.94+.05*x)*np.exp(1j*(.43*u+.2*y))
    mat[...,0,1] = (.18+.05*y)*np.exp(1j*(.7*x-.1*u))
    mat[...,1,0] = (-.12+.05*x)*np.exp(1j*(.2*y+.2*u))
    mat[...,1,1] = (.84+.06*y)*np.exp(1j*(.15*x-.3*u))
    return bins,energy,field,mat


def delay_movie(bins, cross, baseline):
    # Positive-frequency amplitudes generate a real camera image at each delay.
    spectral = np.zeros((*cross.shape[:2],N_DELAY,2),complex)
    spectral[:,:,bins] = cross
    movie = baseline.sum(axis=2,keepdims=True) + 2*np.fft.fft(spectral,axis=2).real
    assert movie.min() >= 0
    for n in (0,1,23,482,859):
        independently = baseline.sum(axis=2)+2*np.einsum("xyfj,f->xyj",cross,np.exp(-2j*np.pi*bins*n/N_DELAY)).real
        np.testing.assert_allclose(movie[:,:,n],independently,atol=2e-10)
    return np.fft.ifft(movie,axis=2)[:,:,bins]


def camera_response(counts, invert=False):
    """Known charge sharing after the combiner, with reflecting detector edges."""
    data = counts
    for axis, share in enumerate((.20,.12,.17)):
        moved = np.moveaxis(data,axis,0)
        n = len(moved)
        mix = np.diag(np.full(n,1-share))
        mix[0,0] += share/2
        mix[-1,-1] += share/2
        idx = np.arange(n-1)
        mix[idx,idx+1] = share/2
        mix[idx+1,idx] = share/2
        flat = moved.reshape(n,-1)
        result = np.linalg.solve(mix,flat) if invert else mix @ flat
        data = np.moveaxis(result.reshape(moved.shape),0,axis)
    return data


def main():
    # Each column is the far field of one of two calibrated point dipoles.
    # Rotating the physical basis into an outgoing collimated plane preserves
    # the Gram matrix. Test azimuthal and polar angles including large NA.
    smallest = 1.
    error = 0.
    for theta_rad in np.linspace(0,np.pi/3,7):
        for phi in np.linspace(0,2*np.pi,13,endpoint=False):
            svec = np.array([np.sin(theta_rad)*np.cos(phi),np.sin(theta_rad)*np.sin(phi),np.cos(theta_rad)])
            radiation = (np.eye(3)-np.outer(svec,svec))[:,:2]
            actual = np.linalg.svd(radiation,compute_uv=False)
            error = max(error,np.linalg.norm(actual-[1.,svec[2]],ord=np.inf))
            smallest = min(smallest,actual[-1])
    assert error<1e-14
    print(f"Scalar reference with two dipole paths, 0 to 60 degrees: minimum singular value "
          f"{smallest:.6f}; analytic check {error:.2e}.")
    bins,energy,field,mat = field_and_analyzers()
    inverse = np.linalg.inv(mat)
    cross = (mat @ field[...,None])[...,0]
    baseline = (abs(field)**2).sum(axis=-1,keepdims=True) + (abs(mat)**2).sum(axis=-1)
    norm = np.linalg.norm(field)
    def recover(c):
        return (inverse @ c[...,None])[...,0]
    repeat_error = np.linalg.norm(recover(delay_movie(bins,cross,baseline))-field)/norm
    delay = np.pi*HBAR_EV_FS/(30+90)
    theta = (energy*delay/HBAR_EV_FS)[None,None,:,None]
    # Simultaneous balanced ports of two path biases. No repeated shots are used here.
    quadratures = [cross.real, (cross*np.exp(-1j*theta)).real]
    ports = np.stack([np.stack(((baseline+2*q)/2,(baseline-2*q)/2),axis=-1)
                      for q in quadratures],axis=-1)
    assert ports.min() >= 0
    def from_ports(raw):
        d = (raw[...,0,:]-raw[...,1,:])/2
        return d[...,0] + 1j*(d[...,1]-d[...,0]*np.cos(theta))/np.sin(theta)
    shot_error = np.linalg.norm(recover(from_ports(ports))-field)/norm
    blurred = camera_response(ports)
    blurred_error = np.linalg.norm(recover(from_ports(blurred))-field)/norm
    deblurred_error = np.linalg.norm(recover(from_ports(camera_response(blurred,invert=True)))-field)/norm
    assert blurred.min() >= 0 and abs(blurred.sum()/ports.sum()-1)<1e-12
    assert deblurred_error < 5e-14 and blurred_error > .005
    print(f"Post-combiner spatial and spectral pixel mixing: direct error {blurred_error:.6f}; "
          f"calibrated error {deblurred_error:.3e}, inverse norm <= {1/(.60*.76*.66):.4f}.")
    sing = np.linalg.svd(mat,compute_uv=False)
    print(f"Grid {field.shape[1]} x {field.shape[0]} x {len(energy)} positive energies, "
          f"{energy[0]:.4f} to {energy[-1]:.4f} eV; two unknown complex components.")
    print(f"Scan: {N_DELAY} samples every {DT_FS*1000:.1f} as; period {N_DELAY*DT_FS:.2f} fs; "
          f"energy resolution {PLANCK_EV_FS/(N_DELAY*DT_FS):.6f} eV; Nyquist {PLANCK_EV_FS/(2*DT_FS):.3f} eV.")
    print(f"Two delay biases: 0 and {delay*1000:.5f} as; "
          f"quadrature minimum singular value >= {np.sqrt(1-np.cos(np.pi/4)):.6f}; "
          f"calibrated analyzer minimum singular value {sing.min():.6f}.")
    print(f"Field relative errors: delay camera {repeat_error:.3e}, simultaneous spectral ports {shot_error:.3e}.")
    assert max(repeat_error,shot_error)<5e-14
    # A 100-nm spatial pitch admits every sampled transverse mode as a forward
    # propagating vacuum field on this band. Include its longitudinal component.
    ny,nx = field.shape[:2]
    kx = (2*np.pi*np.fft.fftfreq(nx,.1))[None,:,None]
    ky = (2*np.pi*np.fft.fftfreq(ny,.1))[:,None,None]
    k = energy[None,None,:]/.1973269804  # reciprocal micrometres
    kz = np.sqrt(k*k-kx*kx-ky*ky)
    def longitudinal(transverse):
        waves = np.fft.fft2(transverse,axes=(0,1))
        return np.fft.ifft2(-(kx*waves[...,0]+ky*waves[...,1])/kz,axes=(0,1))
    ez = longitudinal(field)
    recovered_ez = longitudinal(recover(from_ports(ports)))
    ez_error = np.linalg.norm(ez-recovered_ez)/np.linalg.norm(ez)
    assert ez_error < 2e-14
    print(f"100-nm spatial sampling: maximum admitted NA {np.max(np.hypot(kx,ky)/k):.5f}, "
          f"||Ez||/||Et|| {np.linalg.norm(ez)/norm:.5f}; longitudinal relative error {ez_error:.3e}.")
    singular = np.linalg.svd(field.reshape(-1,len(energy),2)[...,0],compute_uv=False)
    rank1_res = np.linalg.norm(singular[1:])/np.linalg.norm(singular)
    assert rank1_res>.3
    print(f"Relative error of even the optimal separable space x frequency fit to Ex: {rank1_res:.6f}.")
    # Parseval: this is also the relative RMS error of the joint complex time field.
    rng = np.random.default_rng(431)
    for scale in (50.,800.):
        counts = rng.poisson(scale*ports)
        est = recover(from_ports(counts/scale))
        observed = np.linalg.norm(est-field)/norm
        variance_c = baseline/(2*scale*np.sin(theta)**2)
        expected = np.sqrt(np.sum((abs(inverse)**2).sum(axis=-2)*variance_c))/norm
        assert abs(observed/expected-1)<.025
        print(f"Poisson scale {scale:.0f}: expected detected photons {scale*ports.sum():.0f}, "
              f"relative field RMS theoretical {expected:.5f}, sampled {observed:.5f}.")
    jitter_fs = .005
    print(f"5 as rms Gaussian timing jitter: 90 eV visibility {np.exp(-.5*(90*jitter_fs/HBAR_EV_FS)**2):.5f}.")
    print(f"Rectangular 30–90 eV passband: analytic-envelope first zero at {1000*PLANCK_EV_FS/60:.3f} as.")


if __name__=="__main__":
    main()
