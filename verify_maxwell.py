"""Numerical checks of spectral vector-field recovery; Python standard library only."""
import cmath
import math
import random


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))  # bilinear Maxwell transversality


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def scale(a, s):
    return tuple(x*s for x in a)


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def project(a, n):
    return add(a, scale(n, -dot(n, a)))


def norm(a):
    return math.sqrt(sum(abs(x)**2 for x in a))


def check_one_plane():
    print("One outgoing wave: tangential TM gain, longitudinal recovery, normalized magnetic noise gain")
    for angle in (0, 60, 85, 89.9):
        u, w = math.sin(math.radians(angle)), math.cos(math.radians(angle))
        d = (u, 0, w)
        e = (w, 0, -u)
        h = cross(d, e)  # ZH
        assert abs(dot(d,e)) < 1e-13
        assert abs(e[2] + u*e[0]/w) < 1e-13 and abs(e[2] + u*h[1]) < 1e-13
        print(f"  theta={angle:5.1f}: {w:.8f}  {-u:.8f}  {u:.8f}")
    # Fixed transverse spatial frequency. Includes propagating and evanescent mixtures.
    for u in (.78, 1., 1.34):
        w = cmath.sqrt(1-u*u)
        total_e, total_h = (0j,)*3, (0j,)*3
        for sign, amplitude, te in ((1,1+.3j,.15j),(-1,-.8+.4j,.12)):
            d = (u,0,sign*w)
            e = add(scale((sign*w,0,-u), amplitude), (0,te,0))
            total_e, total_h = add(total_e,e), add(total_h,cross(d,e))
        assert abs(total_e[2]+u*total_h[1]) < 1e-12
    print("  Magnetic recovery passed for both signs of kz, grazing and evanescence.")


def check_oblique():
    angle = math.radians(53)
    n1, n2, line = (0,0,1), (math.sin(angle),0,math.cos(angle)), (0,1,0)
    expected = math.sqrt(1-abs(dot(n1,n2)))
    worst = scale(add(n1,n2), 1/norm(add(n1,n2)))
    gain = math.hypot(norm(project(worst,n1)),norm(project(worst,n2)))
    assert abs(gain-expected) < 1e-13
    print(f"Colocated projections 53 degrees: minimum gain {gain:.8f}")
    print("One-way, folded oblique views: normalized data/target in plane L2 packet limit")
    for eps in (.03,.01,.003,.001):
        sz = 3*eps
        sx = (eps-sz*n2[2])/n2[0]
        s = (sx, math.sqrt(1-sz*sz-sx*sx), sz)
        r = add(s, scale(n2,-2*dot(n2,s)))
        a, b = project(n1,s),scale(project(n1,r),-1)
        # Common angular envelope. Jacobian weights give squared spatial-plane L2 norms.
        signal2 = abs(dot(n1,a))**2/s[2]+abs(dot(n1,b))**2/r[2]
        data2 = norm(project(a,n1))**2/s[2]+norm(project(b,n1))**2/r[2]
        data2 += norm(project(add(a,b),n2))**2/abs(dot(n2,s))
        ratio = math.sqrt(data2/signal2)
        assert s[2] > 0 and r[2] > 0 and ratio < 6*eps
        print(f"  epsilon={eps:.4f}: {ratio:.7f}")
    # Azimuthal angular-spectrum sum. Every measurement plane through 'line'
    # has a purely normal field although the target-plane value is nonzero.
    q, longitudinal = .8,.6
    residue, target = 0., 0.
    for n in (n1,n2):
        radial = cross(line,n)
        for radius in (.3,1.3,2.4):
            x = add(scale(radial,radius),scale(line,.23))
            sum_e = (0j,)*3
            for j in range(128):
                phi = 2*math.pi*j/128
                d = (q*math.cos(phi),longitudinal,q*math.sin(phi))
                sum_e = add(sum_e,scale(cross(d,line),cmath.exp(1j*dot(d,x))/128))
            residue = max(residue,norm(project(sum_e,n)))
            target = max(target,abs(dot(n,sum_e)))
    print(f"Two-plane azimuthal null: tangential max {residue:.2e}, normal max {target:.6f}")
    assert residue < 1e-13 and target > .3


def check_pulse():
    # A nonseparable synthetic field with phase, polarization and angle varying
    # jointly. Use spectral curl for each temporal/spatial bin; compare inverse sums.
    rng = random.Random(431)
    modes=[]
    for i, omega in enumerate((.76,1.,1.24,1.53)):
        u,v = .12+.17*i, .04*(-1)**i
        d = (u,v,math.sqrt(1-u*u-v*v))
        p = project((complex(rng.random(),rng.random()), 1j*(-1)**i, 1),d)
        h = cross(d,p)
        modes.append((omega,d,p,h))
    err=0.; variation=[]
    for x,y in ((0,0),(.62,.27),(-.32,.42)):
        local=[]
        for t in (0,.4,1.5,2.9):
            original=recovered=0j
            for omega,d,p,h in modes:
                phase=cmath.exp(1j*omega*(d[0]*x+d[1]*y-t))
                original += p[2]*phase
                recovered += -(d[0]*h[1]-d[1]*h[0])*phase
            err=max(err,abs(original-recovered)); local.append(original.real)
        variation.append(local)
    assert err < 1e-12 and max(abs(a-b) for a,b in zip(*variation[:2]))>.05
    print(f"Nonseparable three-position four-frequency pulse: max complex error {err:.2e}")
    print(f"100-as temporal first zero requires h/(100 as) = {4.135667696e-15/1e-16:.5f} eV bandwidth")


if __name__ == "__main__":
    check_one_plane()
    check_oblique()
    check_pulse()
