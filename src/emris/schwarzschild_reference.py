# SPDX-License-Identifier: GPL-3.0-only
"""Independent reference for a point particle on a bound Schwarzschild orbit.

First-order perturbation theory in the frequency domain, in units G = c = M = 1
and per unit particle mass. The Regge-Wheeler equation is integrated
numerically, transformed to the Teukolsky function (Chandrasekhar
transformation) and integrated over the orbit. It needs NumPy and SciPy and
reads no table of a waveform package. It is a small reference for checks, not
a waveform generator.

Formulas: Sasaki and Tagoshi, Living Rev. Relativ. 6, 6 (2003), sections 2-4;
Cutler, Kennefick and Poisson, Phys. Rev. D 50, 3816 (1994).
"""
from dataclasses import dataclass
from functools import lru_cache
from math import factorial, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Orbit:
    """Equatorial geodesic with r = p/(1 + e cos(chi)), sampled at periapsis phase chi."""

    p: float
    e: float
    energy: float
    angular_momentum: float
    radial_period: float
    omega_phi: float
    omega_r: float
    chi: np.ndarray
    time: np.ndarray       # odd function of chi
    phi: np.ndarray        # odd function of chi
    time_rate: np.ndarray  # dt/dchi


@lru_cache(maxsize=32)
def orbit(p: float, e: float, samples: int = 128) -> Orbit:
    if not (0 <= e < 1 and p > 6+2*e):
        raise ValueError("stable bound orbit required: 0 <= e < 1 and p > 6 + 2e")
    chi = 2*pi*np.arange(samples)/samples
    c = np.cos(chi)
    root = np.sqrt(p-6-2*e*c)
    dt = p**2*sqrt((p-2)**2-4*e**2)/((p-2-2*e*c)*(1+e*c)**2*root)
    dphi = sqrt(p)/root
    period, advance = 2*pi*dt.mean(), 2*pi*dphi.mean()

    def integral(rate):
        # Spectral integration of a smooth periodic even function.
        a = np.fft.rfft(rate)/samples
        k = np.arange(1, samples//2)
        return a[0].real*chi+np.sin(np.outer(chi, k))@(2*a[1:samples//2].real/k)

    return Orbit(p, e, sqrt(((p-2)**2-4*e**2)/(p*(p-3-e**2))), p/sqrt(p-3-e**2),
                 period, advance/period, 2*pi/period, chi, integral(dt), integral(dphi), dt)


def harmonic(l: int, m: int, theta: float) -> float:
    """Spin-weighted (s = -2) spherical harmonic at zero azimuth; 2 pi int S^2 d(cos) = 1."""
    c, s = np.cos(theta/2), np.sin(theta/2)
    total = 0.
    for k in range(max(0, m-2), min(l+m, l-2)+1):
        total += (-1)**k*c**(2*l+m-2-2*k)*s**(2*k-m+2)/(
            factorial(k)*factorial(k-m+2)*factorial(l+m-k)*factorial(l-2-k))
    return total*sqrt((2*l+1)/(4*pi)*factorial(l+m)*factorial(l-m)*factorial(l+2)*factorial(l-2))


@lru_cache(maxsize=1024)
def _equator(l, m):
    """S and its first two angular derivatives at the equator, from the S equation."""
    s = harmonic(l, m, pi/2)
    # S is a trigonometric polynomial of degree l: Fourier differentiation is exact.
    n = 4*l+8
    theta = pi/2+2*pi*np.arange(n)/n
    values = np.array([harmonic(l, m, t) for t in theta])
    k = np.fft.fftfreq(n, 1/n)
    a = np.fft.fft(values)/n
    return s, (1j*k*a).sum().real, (-k*k*a).sum().real


def _star(r):
    return r+2*np.log(r/2-1)


def _asymptotic(l, r, w):
    """Solution exp(i w r*) (1 + O(1/r)) of the Regge-Wheeler equation and its slope."""
    lam = l*(l+1)
    a, previous, value, slope = 1+0j, 0j, 0j, 0j
    for k in range(200):
        term = a*r**-k
        value += term
        slope += -k*term/r
        a, previous = ((k*(k+1)-lam)*a-(2*(k-1)*(k+1)-6)*previous)/(2j*w*(k+1)), a
        if abs(a*r**-(k+1)) < 1e-17:
            break
    else:
        raise RuntimeError("asymptotic series did not converge")
    e = np.exp(1j*w*_star(r))
    return value*e, (slope+1j*w/(1-2/r)*value)*e


@lru_cache(maxsize=4096)
def _homogeneous(l, omega, r_min, r_max, tolerance):
    """Ingoing and outgoing Regge-Wheeler solutions on the orbit.

    Returns both interpolants, the incident amplitude A_inc of the solution
    that is exp(-i w r*) at the horizon, and the horizon amplitude of its
    Teukolsky transform.
    """
    lam = l*(l+1)
    b = [1+0j]
    for k in range(80):
        get = lambda j: b[j] if 0 <= j < len(b) else 0  # noqa: E731
        rhs = (4*k*(k-1)+2*k-24j*omega*k-2*lam+6)*get(k)
        rhs += ((k-1)*(k-2)-12j*omega*(k-1)-lam)*get(k-1)-2j*omega*(k-2)*get(k-2)
        b.append(-rhs/(4*(k+1)**2-16j*omega*(k+1)))
    x0, powers, b = .5, np.arange(len(b)), np.array(b)
    g = (b*x0**powers).sum()
    dg = (b[1:]*powers[1:]*x0**powers[:-1]).sum()
    r0 = 2+x0
    phase = np.exp(-1j*omega*_star(r0))

    def integrate(start, stop, x, dx, w):
        """Integrate X = exp(i w r*) g; the factor removes the oscillation of X."""
        def rhs(r, y):
            f = 1-2/r
            return (y[1], ((lam/r**2-6/r**3)*y[0]-(2/r**2+2j*w)*y[1])/f)

        phase = np.exp(-1j*w*_star(start))
        solution = solve_ivp(rhs, (start, stop), [x*phase, (dx-1j*w/(1-2/start)*x)*phase],
                             method="DOP853", rtol=tolerance, atol=1e-200, dense_output=True)
        if not solution.success:
            raise RuntimeError(solution.message)

        def evaluate(r):
            g, dg = solution.sol(r)
            factor = np.exp(1j*w*_star(r))
            return g*factor, (dg+1j*w/(1-2/r)*g)*factor
        return evaluate

    outer = max(1.1*r_max, (.5*lam+25)/omega)
    up = integrate(outer, .999*r_min, *_asymptotic(l, outer, omega), omega)
    inner = integrate(r0, 1.001*r_max, g*phase, (dg-1j*omega/(1-2/r0)*g)*phase, -omega)
    # The Wronskian f (X_in X_up' - X_in' X_up) is constant and equals 2 i w A_inc.
    (x, dx), (y, dy) = inner(r_max), up(r_max)
    a_inc = (1-2/r_max)*(x*dy-dx*y)/(2j*omega)
    return inner, up, a_inc, (b[1]+2*b[2])/2


def _teukolsky(l, omega, r, x, dx):
    """Teukolsky function R (s = -2) and two radial derivatives from X and X'."""
    lam, w = l*(l+1), omega
    f, f1, f2 = 1-2/r, 2/r**2, -4/r**3
    v, v1 = lam/r**2-6/r**3, -2*lam/r**3+18/r**4
    alpha, alpha1 = -f1/f, -f2/f+(f1/f)**2
    beta = v/f-(w/f)**2
    beta1 = v1/f-v*f1/f**2+2*w**2*f1/f**3
    x2 = alpha*dx+beta*x
    x3 = alpha1*dx+alpha*x2+beta1*x+beta*dx
    u, u1, u2, u3 = r*x, x+r*dx, 2*dx+r*x2, 3*x2+r*x3
    # Y/f with Y = f u' + i w u, then R = r^2 f (f d/dr + i w)(Y/f)/c0.
    y = u1+1j*w*u/f
    y1 = u2+1j*w*(u1/f-u*f1/f**2)
    y2 = u3+1j*w*(u2/f-2*u1*f1/f**2-u*f2/f**2+2*u*f1**2/f**3)
    z, z1 = f*y1+1j*w*y, f1*y1+f*y2+1j*w*y1
    c0 = (l-1)*l*(l+1)*(l+2)-12j*w
    delta, delta1 = r*(r-2), 2*r-2
    value, slope = delta*z/c0, (delta1*z+delta*z1)/c0
    k = r*r*w
    potential = -(k*k+4j*(r-1)*k)/delta+8j*w*r+(l-1)*(l+2)
    return value, slope, delta1/delta*slope+potential/delta*value


@lru_cache(maxsize=8192)
def mode(p: float, e: float, l: int, m: int, n: int, samples: int = 128,
         tolerance: float = 1e-11) -> tuple[float, complex, complex]:
    """Frequency and amplitudes Z of one harmonic at infinity and at the horizon.

    psi4 -> (1/r) sum Z S(theta) exp(i m phi - i omega (t - r*)), hence
    h_plus - i h_cross = -(2/r) sum Z S/omega^2 exp(...), for an orbit at
    periapsis and phi = 0 at t = 0, and dE/dt = sum |Z|^2/(4 pi omega^2).
    """
    if l < 2 or abs(m) > l:
        raise ValueError("l >= 2 and |m| <= l required")
    o = orbit(p, e, samples)
    omega = m*o.omega_phi+n*o.omega_r
    if omega == 0:
        raise ValueError("a static harmonic does not radiate")
    if omega < 0:
        other, z, h = mode(p, e, l, -m, -n, samples, tolerance)
        return -other, (-1)**l*z.conjugate(), (-1)**l*h.conjugate()
    inner, up, a_inc, b_trans = _homogeneous(l, omega, p/(1+e), p/(1-e), tolerance)
    r = p/(1+e*np.cos(o.chi))
    b_inc = -a_inc/(4*omega**2)

    s, s1, s2 = _equator(l, m)
    l2 = s1-m*s                          # L2+ S at the equator
    l12 = s2-2*m*s1+(m*m-2)*s            # L1+ L2+ S at the equator
    delta, f = r*(r-2), 1-2/r
    energy, momentum = o.energy, o.angular_momentum
    radial = np.sign(np.sin(o.chi))*np.sqrt(np.maximum(
        energy**2-f*(1+(momentum/r)**2), 0))
    tdot = energy/f
    plus = energy+radial
    # Sources projected on the tetrad, per unit mass.
    c_nn = plus**2/(4*r**2*tdot)
    c_mn = 1j*momentum*plus/(2*sqrt(2)*r**3*tdot)
    c_mm = -momentum**2/(2*r**4*tdot)
    kd = r*r*omega/delta
    kd1 = -2*omega/(r-2)**2
    rho = 1/r
    a_nn = -2/delta**2*c_nn*r**4*l12
    a_mn0 = 2*sqrt(2)/delta*c_mn*r**3*l2*(1j*kd+2*rho)
    a_mn1 = 2*sqrt(2)/delta*c_mn*r**3*l2
    a_mm0 = -r**2*c_mm*s*(-1j*kd1-kd**2+2j*rho*kd)
    a_mm1 = -2*r**2*c_mm*s*(1j*kd+rho)
    a_mm2 = -r**2*c_mm*s
    phase = np.exp(1j*(omega*o.time-m*o.phi))*o.time_rate

    def project(solution):
        value, slope, curvature = _teukolsky(l, omega, r, *solution(r))
        source = (a_nn+a_mn0+a_mm0)*value-(a_mn1+a_mm1)*slope+a_mm2*curvature
        return 4*pi**2/o.radial_period*(source*phase).mean()/(2j*omega*b_inc)

    # c0 cancels between the horizon amplitude of R_in and that of R_up.
    return omega, complex(project(inner)), complex(project(up)*b_trans/(-4*omega**2))


def fluxes(p: float, e: float, l: int, m: int, n: int, **options) -> tuple[float, float, float]:
    """Frequency and energy fluxes dE/dt at infinity and into the horizon for one harmonic.

    The angular-momentum fluxes are these values times m/omega. The harmonic
    (l, -m, -n) carries the same flux and is not included.
    """
    omega, z, h = mode(p, e, l, m, n, **options)
    w = abs(omega)
    starobinsky = ((l-1)*l*(l+1)*(l+2))**2+144*w**2
    absorbed = 256*4**5*w**4*(w**2+1/16)*(w**2+1/4)/starobinsky
    return omega, abs(z)**2/(4*pi*w**2), absorbed*abs(h)**2/(4*pi*w**2)


@dataclass(frozen=True)
class Harmonic:
    """One harmonic with positive frequency; (l, -m, -n) follows by symmetry."""

    l: int
    m: int
    n: int
    omega: float
    amplitude: complex  # Z at infinity
    infinity: float     # dE/dt of the pair (l, m, n) and (l, -m, -n)
    horizon: float


def harmonics(p: float, e: float, cut: float = 1e-5, l_max: int = 12, **options) -> list[Harmonic]:
    """Harmonics in order of l until one l adds less than ``cut`` of the flux.

    For each (l, m), n is scanned in both directions from the circular value
    until two successive harmonics are below cut/10 of the quadrupole flux.
    m decreases from l until two successive values are below the same level.
    """
    o = orbit(p, e)
    scale = 6.4*p**-5*(1-e*e)**1.5
    peak = (1+e)**.5/(1-e)**1.5-1  # excess of the periapsis over the mean frequency
    found, total = [], 0.

    def add(l, m, n):
        omega = m*o.omega_phi+n*o.omega_r
        if omega <= 0:
            return None
        omega, infinity, horizon = fluxes(p, e, l, m, n, **options)
        z = mode(p, e, l, m, n, **options)[1]
        found.append(Harmonic(l, m, n, omega, z, 2*infinity, 2*horizon))
        return 2*(infinity+horizon)

    for l in range(2, l_max+1):
        start, quiet = len(found), 0
        for m in range(l, -l-1, -1):
            row = len(found)
            if e == 0:
                add(l, m, 0)
                continue
            first = 0
            while m*o.omega_phi+first*o.omega_r <= 0:
                first += 1
            for n, step in ((first, 1), (first-1, -1)):
                weak = 0
                while weak < 2:
                    flux = add(l, m, n)
                    if flux is None:
                        break
                    done = step < 0 or n >= abs(m)*peak
                    weak = weak+1 if flux < cut/10*scale and done else 0
                    n += step
            # The flux falls with l - m, with an alternation of even and odd.
            quiet = quiet+1 if sum(h.infinity+h.horizon for h in found[row:]) < cut/10*scale else 0
            if quiet == 2:
                break
        contribution = sum(h.infinity+h.horizon for h in found[start:])
        total += contribution
        if contribution < cut*total:
            return found
    raise RuntimeError("harmonic sum did not converge; increase l_max")


def energy_and_momentum_flux(modes: list[Harmonic]) -> tuple[float, float]:
    """Total dE/dt and dL/dt, at infinity and into the horizon."""
    return (sum(h.infinity+h.horizon for h in modes),
            sum((h.infinity+h.horizon)*h.m/h.omega for h in modes))


def snapshot(modes: list[Harmonic], times, theta: float, phi: float):
    """r (h_plus - i h_cross) at retarded times, without radiation reaction."""
    total = np.zeros(len(times), dtype=complex)
    for h in modes:
        wave = -2*h.amplitude/h.omega**2*np.exp(1j*(h.m*phi-h.omega*np.asarray(times)))
        total += harmonic(h.l, h.m, theta)*wave
        total += harmonic(h.l, -h.m, theta)*(-1)**h.l*wave.conj()
    return total
