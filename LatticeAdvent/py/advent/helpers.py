"""Functions provided to the reader (the parts that would take too long)."""

import math

try:  # Day 1 needs no numpy; later days do.
    import numpy as np
except ImportError:  # pragma: no cover
    np = None

# --------------------------------------------------------------------------
# Day 1
# --------------------------------------------------------------------------

#: Average logarithmic energy decrement per collision (free, at rest).
XI = {"H1": 1.0, "O16": 0.1200}


def hellstrand_ri(cell):
    """Effective resonance integral of U-238 in a UO2 rod (b), Hellstrand.

    ``I = 4.45 + 26.6 sqrt(S/M)`` with S/M = 2/(r rho) in cm^2/g (isolated
    rod, room temperature).
    """
    s_over_m = 2.0 / (cell["r_fuel"] * cell["rho_fuel"])
    return 4.45 + 26.6 * math.sqrt(s_over_m)

# --------------------------------------------------------------------------
# Faddeeva function (Day 3)
# --------------------------------------------------------------------------

_WEIDEMAN_N = 32


def _weideman_coefficients(n=_WEIDEMAN_N):
    """Polynomial coefficients of Weideman's rational approximation."""
    m = 2 * n
    m2 = 2 * m
    k = np.arange(-m + 1, m)
    big_l = math.sqrt(n / math.sqrt(2.0))
    theta = k * math.pi / m
    t = big_l * np.tan(theta / 2.0)
    f = np.exp(-t * t) * (big_l * big_l + t * t)
    f = np.concatenate(([0.0], f))
    a = np.real(np.fft.fft(np.fft.fftshift(f))) / m2
    return big_l, a[1:n + 1][::-1]


_WEIDEMAN = []


def faddeeva(z):
    """Faddeeva function w(z) = exp(-z^2) erfc(-iz) for Im z >= 0.

    Weideman's rational approximation (SIAM J. Numer. Anal. 31, 1994) with
    N = 32 terms; relative error below 1e-10 in the upper half plane.

    Args:
        z: complex scalar or array with non-negative imaginary part.
    """
    if not _WEIDEMAN:
        _WEIDEMAN.extend(_weideman_coefficients())
    big_l, coef = _WEIDEMAN
    z = np.asarray(z, dtype=complex)
    if np.any(z.imag < 0):
        raise ValueError("faddeeva: only implemented for Im z >= 0")
    lz = big_l - 1j * z
    zz = (big_l + 1j * z) / lz
    p = np.polyval(coef, zz)
    return 2.0 * p / lz ** 2 + (1.0 / math.sqrt(math.pi)) / lz


# --------------------------------------------------------------------------
# Energy grids (Days 2-3)
# --------------------------------------------------------------------------

def resonance_grid(nuc, e_min, e_max, temperature=0.0, per_decade=200,
                   per_resonance=201, widths=60.0):
    """Energy grid that resolves every resonance of ``nuc`` in [e_min, e_max].

    A logarithmic background grid plus, per resonance, points spaced like
    tan() so they crowd at the peak and still reach ``widths`` half-widths
    out. The width used is the larger of the natural and the Doppler width at
    ``temperature``.

    Returns:
        sorted unique energies (eV), numpy array.
    """
    n_dec = max(2, int(per_decade * math.log10(e_max / e_min)) + 1)
    grids = [np.geomspace(e_min, e_max, n_dec)]
    awr = nuc["awr"]
    for e0, _j, gn, gg, gf in nuc["resonances"]:
        if not e_min < e0 < e_max:
            continue
        half = 0.5 * (gn + gg + gf)
        if temperature > 0:
            doppler = math.sqrt(4.0 * e0 * 8.617333262e-5 * temperature / awr)
            half = max(half, doppler)
        u = np.linspace(-1.0, 1.0, per_resonance)
        pts = e0 + half * np.tan(u * math.atan(widths))
        grids.append(pts[(pts > e_min) & (pts < e_max)])
    return np.unique(np.concatenate(grids))



def linearize(f, energies, tol=1e-3, atol=1e-4, max_iter=30):
    """Refine ``energies`` until linear interpolation reproduces ``f``.

    Adaptive bisection, as NJOY's RECONR does: every interval [E1, E2] is
    tested at its midpoint Em. If the straight line between f(E1) and f(E2)
    misses f(Em) by more than ``tol * |f(Em)| + atol``, Em joins the grid
    and both halves are tested again on the next pass. All intervals of a
    pass are tested at once (vectorised); passes stop when none fails.

    Parameters
    ----------
    f : callable
        f(E) returns sigma in b for an array of energies E. It returns
        either one array, or a 2D array with one row per reaction (an
        interval is split if any row fails).
    energies : numpy.ndarray
        Starting grid in eV, e.g. from ``resonance_grid``. It must already
        contain every peak.
    tol : float, optional
        Relative tolerance at the midpoints. Default 1e-3 (0.1 %).
    atol : float, optional
        Absolute tolerance in b, so that values near zero do not demand
        endless points. Default 1e-4.
    max_iter : int, optional
        Largest number of bisection passes. Default 30.

    Returns
    -------
    numpy.ndarray
        The refined grid in eV, sorted, including all starting points.
    """
    e = np.unique(np.asarray(energies, dtype=float))
    y = np.atleast_2d(f(e))
    for _ in range(max_iter):
        mid = 0.5 * (e[:-1] + e[1:])
        ym = np.atleast_2d(f(mid))
        lin = 0.5 * (y[:, :-1] + y[:, 1:])
        bad = np.any(np.abs(ym - lin) > tol * np.abs(ym) + atol, axis=0)
        if not bad.any():
            break
        e = np.concatenate([e, mid[bad]])
        y = np.concatenate([y, ym[:, bad]], axis=1)
        order = np.argsort(e)
        e, y = e[order], y[:, order]
    return e

# --------------------------------------------------------------------------
# k-meter: resonance escape from pointwise data (Days 2-3)
# --------------------------------------------------------------------------

def sigma0_wigner(cell, N, V, data):
    """Background cross section of U-238 in the pin, Wigner rational approx.

    sigma0 = (sum over other fuel nuclides of N sigma_s + 1/lbar) / N_U238,
    with mean chord lbar = 4V/S = 2 r_fuel. The moderator is assumed black
    (no Dancoff correction): Days 14-17 replace it.

    sigma_s here is each nuclide's thermal scattering cross section
    (U-235: 15 b), not the potential scattering 4 pi a^2 (11.6 b) that
    Day 12's background_sigma0 uses: 62.57 b here against 62.46 b there.
    Kept as it is so the k values of Days 2-11 stay put.

    Returns:
        sigma0 in barns.
    """
    fuel = N["fuel"]
    pot = sum(fuel[n] * data["nuclides"][n]["thermal"]["scatter"]
              for n in fuel if n != "U238")
    return (pot + 1.0 / (2.0 * cell["r_fuel"])) / fuel["U238"]


def effective_ri(energy, capture, total, sigma0, e_low=1.0, sigma_p=0.0):
    """NR effective resonance integral,
    int capture * (sigma_p + sigma0)/(total + sigma0) dE/E.

    sigma_p is the absorber's own potential scattering: with it the flux
    is 1/E between resonances (the k-meter passes 4 pi a^2; 0 gives the
    flux of Day 5's Bondarenko weight, 15 % too low between resonances at
    sigma0 = 62 b).

    Trapezoidal rule in lethargy over the given pointwise data, from
    ``e_low`` up to the last energy.

    Args:
        energy, capture, total: pointwise U-238 data (eV, b, b).
        sigma0: background cross section (b).
    """
    e = np.asarray(energy)
    m = e >= e_low
    f = (np.asarray(capture)[m] * (sigma_p + sigma0)
         / (np.asarray(total)[m] + sigma0))
    u = np.log(e[m])
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(u)))


def erf(x):
    """Error function on numpy arrays (numpy has none; math.erf per element).

    Exact to double precision, unlike the usual rational approximations,
    which matters for detailed balance of the free-gas kernel (Day 8).
    """
    return np.vectorize(math.erf, otypes=[float])(x)


def erfc(x):
    """Complementary error function on arrays, 1 - erf(x) without the
    cancellation for large x."""
    return np.vectorize(math.erfc, otypes=[float])(x)


def rk4(f, y0, x):
    """Classical 4th-order Runge-Kutta for y' = f(x, y) on the given grid.

    Args:
        f: right-hand side, f(x, y) -> array like y.
        y0: value at x[0].
        x: grid (any spacing, increasing).

    Returns:
        array [len(x), len(y0)] of the solution at every grid point.
    """
    y = np.empty((len(x), len(y0)))
    y[0] = y0
    for i in range(len(x) - 1):
        h = x[i + 1] - x[i]
        xi, yi = x[i], y[i]
        k1 = np.asarray(f(xi, yi))
        k2 = np.asarray(f(xi + h / 2, yi + h / 2 * k1))
        k3 = np.asarray(f(xi + h / 2, yi + h / 2 * k2))
        k4 = np.asarray(f(xi + h, yi + h * k3))
        y[i + 1] = yi + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y


# ------------------------------------------------------------------ Day 10

def ive(m, x):
    """Scaled modified Bessel functions I_m(x) exp(-x) of integer order.

    Miller's backward recurrence I_{k-1} = I_{k+1} + (2k/x) I_k, started
    well above the largest order and normalised with the identity
    exp(x) = I_0 + 2 sum_{k>=1} I_k. Stable for every x >= 0 (scipy is not
    loaded in the browser, so this replaces scipy.special.ive).

    Args:
        m: integer order(s), any sign (I_{-m} = I_m); array or scalar.
        x: scalar argument >= 0.

    Returns:
        array like m.
    """
    m = np.abs(np.asarray(m, dtype=int))
    x = float(x)
    if x == 0.0:
        return (m == 0).astype(float)
    top = int(max(m.max(initial=0), x) + 30 + 10 * math.sqrt(max(x, 1.0)))
    v = np.zeros(top + 2)
    v[top] = 1e-300
    for k in range(top, 0, -1):
        v[k - 1] = v[k + 1] + 2.0 * k / x * v[k]
        if v[k - 1] > 1e250:                  # rescale; ratios are all we need
            v[k - 1:top + 1] *= 1e-250
    norm = v[0] + 2.0 * v[1:].sum()           # = exp(x) * (common scale)
    return v[m] / norm


def _gauss_cells(beta, d_beta, mean, var):
    """Normal density averaged over cells of width d_beta centred on beta
    (integrates to 1 on the grid even when narrower than a cell)."""
    sd = math.sqrt(2.0 * var)
    out = np.zeros_like(beta)
    near = np.abs(beta - mean) < 10 * sd + d_beta
    lo = (beta[near] - d_beta / 2 - mean) / sd
    hi = (beta[near] + d_beta / 2 - mean) / sd
    out[near] = 0.5 * (erf(hi) - erf(lo)) / d_beta
    return out


def law_kernel(lines, w_t, temperature, A, sigma_bound, e_max=4.5,
               d_beta=0.05, n_alpha=200):
    """sigma(E -> E') (b/eV) from a scattering law made of discrete lines
    convolved with free translation (Day 10).

    The asymmetric law S(alpha, beta) is tabulated on a uniform beta grid
    for log-spaced alpha: the lines from ``lines(alpha)`` are shared
    linearly between their two neighbouring grid points, then convolved
    (FFT) with the cell-averaged translational Gaussian (mean -w_t alpha,
    variance 2 w_t alpha). The kernel

        sigma(E -> E') = sigma_b A / (4 E) int_{alpha-}^{alpha+} S dalpha,
        alpha+- = (sqrt E' +- sqrt E)^2 / (A kT),  beta = (E' - E) / kT,

    is read from the cumulative alpha integral of the table by bilinear
    interpolation (as in NJOY's THERMR, without its adaptive grids).

    Args:
        lines: function alpha -> (shifts, amplitudes) in beta units.
        w_t: translational weight (1 / mass of the moving molecule).
        temperature: K; A: mass ratio of the target; sigma_bound: b.
        e_max: largest E and E' the kernel is asked for (eV).

    Returns:
        function kernel(E, Ep), broadcasting; ``kernel.p1(E, Ep)`` is its
        first Legendre moment (Day 18's mean cosine).
    """
    from .data import K_BOLTZMANN
    kt = K_BOLTZMANN * temperature
    half = int(math.ceil((e_max / kt + 2.0) / d_beta))
    b_max = half * d_beta
    beta = d_beta * np.arange(-half, half + 1)   # beta[half] = 0 exactly
    nb = len(beta)
    alpha = np.geomspace(1e-6, 4.0 * e_max / (A * kt) * 1.02, n_alpha)
    nfft = 1 << int(math.ceil(math.log2(2 * nb)))
    S = np.empty((n_alpha, nb))
    for i, a in enumerate(alpha):
        c, amp = lines(a)
        c, amp = np.asarray(c, dtype=float), np.asarray(amp, dtype=float)
        t = (c + b_max) / d_beta
        j = np.floor(t).astype(int)
        f = t - j
        ok = (j >= 0) & (j < nb - 1)
        grid = np.zeros(nb)
        np.add.at(grid, j[ok], amp[ok] * (1 - f[ok]))
        np.add.at(grid, j[ok] + 1, amp[ok] * f[ok])
        g = _gauss_cells(beta, d_beta, -w_t * a, 2.0 * w_t * a)
        conv = np.fft.irfft(np.fft.rfft(grid, nfft) * np.fft.rfft(g, nfft),
                            nfft)
        S[i] = conv[half: half + nb]          # g is centred on beta = 0
    S = np.maximum(S, 0.0)                    # FFT round-off around zero
    C = np.empty_like(S)
    C[0] = S[0] * alpha[0]
    C[1:] = C[0] + np.cumsum(0.5 * (S[1:] + S[:-1]) * np.diff(alpha)[:, None],
                             axis=0)
    # cumulative of alpha S, for the first Legendre moment (P1)
    aS = alpha[:, None] * S
    C1 = np.empty_like(S)
    C1[0] = 0.5 * aS[0] * alpha[0]
    C1[1:] = C1[0] + np.cumsum(0.5 * (aS[1:] + aS[:-1])
                               * np.diff(alpha)[:, None], axis=0)
    la0, dla = math.log(alpha[0]), math.log(alpha[1] / alpha[0])

    def cumulative(a, b, C=C):
        t = (np.log(np.maximum(a, 1e-300)) - la0) / dla
        i = np.clip(np.floor(t).astype(int), 0, n_alpha - 2)
        ft = np.clip(t - i, 0.0, 1.0)
        u = (b + b_max) / d_beta
        j = np.clip(np.floor(u).astype(int), 0, nb - 2)
        fu = np.clip(u - j, 0.0, 1.0)
        c = ((1 - ft) * ((1 - fu) * C[i, j] + fu * C[i, j + 1])
             + ft * ((1 - fu) * C[i + 1, j] + fu * C[i + 1, j + 1]))
        return np.where(a < alpha[0], c * (a / alpha[0]) ** (2 if C is C1
                                                            else 1), c)

    def kernel(E, Ep):
        E, Ep = np.broadcast_arrays(np.asarray(E, float), np.asarray(Ep, float))
        b = (Ep - E) / kt
        am = (np.sqrt(Ep) - np.sqrt(E)) ** 2 / (A * kt)
        ap = (np.sqrt(Ep) + np.sqrt(E)) ** 2 / (A * kt)
        return sigma_bound * A / (4.0 * E) * (cumulative(ap, b)
                                              - cumulative(am, b))
    def kernel_p1(E, Ep):
        """First Legendre moment, int mu sigma(E -> E', mu) dmu (b/eV):
        mu = (E + E' - A kT alpha) / (2 sqrt(E E')) under the alpha
        integral, so it needs the cumulative of alpha S as well."""
        E, Ep = np.broadcast_arrays(np.asarray(E, float), np.asarray(Ep, float))
        b = (Ep - E) / kt
        am = (np.sqrt(Ep) - np.sqrt(E)) ** 2 / (A * kt)
        ap = (np.sqrt(Ep) + np.sqrt(E)) ** 2 / (A * kt)
        r = 2.0 * np.sqrt(E * Ep)
        c0 = cumulative(ap, b) - cumulative(am, b)
        c1 = cumulative(ap, b, C1) - cumulative(am, b, C1)
        return sigma_bound * A / (4.0 * E) * ((E + Ep) * c0
                                              - A * kt * c1) / r
    kernel.p1 = kernel_p1
    kernel.table = {"alpha": alpha, "beta": beta, "S": S}
    return kernel


def group_transfer(kernel, bounds, weight, n_sub=16, tol=1e-2, also=None):
    """Group-to-group transfer cross sections from any kernel sigma(E -> E'):

        S[g, h] = int_g w(E) int_h sigma(E -> E') dE' dE / int_g w(E) dE

    Day 8's thermal_matrix with the kernel as an argument: n_sub log-spaced
    intervals per group, refined once with Day 2's ``linearize`` so that
    every row sigma(E_i -> E') is linear in E' to ``tol`` (values below
    1e-6 of the row's peak are not resolved), then the trapezoidal rule in E
    and E' on the same points.

    Args:
        kernel: function (E, Ep) -> b/eV, broadcasting.
        bounds: group boundaries (eV), descending.
        weight: in-group spectrum, function of E.
        tol: linearization tolerance; None keeps the n_sub points.
        also: a second kernel (e.g. ``kernel.p1``) integrated on the same
            points, which are refined for ``kernel`` alone.

    Returns:
        G x G array (b), row = from, column = to; with ``also`` a pair
        (matrix of kernel, matrix of also).
    """
    b = np.asarray(bounds, dtype=float)
    e = np.unique(np.concatenate([np.geomspace(b[g + 1], b[g], n_sub + 1)
                                  for g in range(len(b) - 1)]))
    if tol:
        peak = np.abs(kernel(e[:, None], e[None, :])).max(axis=1,
                                                           keepdims=True)
        e = linearize(lambda ep: kernel(e[:, None], ep[None, :]), e, tol,
                      1e-6 * peak)
    W = group_weights(e, b)
    m = np.asarray(weight(e), dtype=float)[:, None] * W
    out = [(m.T @ k(e[:, None], e[None, :]) @ W) / m.sum(axis=0)[:, None]
           for k in ((kernel,) if also is None else (kernel, also))]
    return out[0] if also is None else tuple(out)


def group_weights(energies, bounds):
    """Trapezoidal weights of sorted ``energies`` inside each group.

    W[i, g] is the weight of point i in the integral over group g, so
    int_g f dE ~ sum_i W[i, g] f(E_i). A point on a boundary carries weight
    in both groups. Every boundary must be one of the points.

    Returns:
        N x G array (eV).
    """
    e = np.asarray(energies, dtype=float)
    b = np.asarray(bounds, dtype=float)
    W = np.zeros((len(e), len(b) - 1))
    for g in range(len(b) - 1):
        i = np.nonzero((e >= b[g + 1]) & (e <= b[g]))[0]
        d = np.diff(e[i])
        W[i[:-1], g] += d / 2
        W[i[1:], g] += d / 2
    return W


# ------------------------------------------------------------------ Day 11

def pchip(xn, yn, x):
    """Monotone piecewise-cubic interpolation (Fritsch-Carlson, the rule of
    scipy's PchipInterpolator): no overshoot between the nodes. Outside the
    nodes the end cubics are extended.

    Args:
        xn, yn: nodes (xn increasing); x: where to evaluate (array).
    """
    xn, yn = np.asarray(xn, float), np.asarray(yn, float)
    x = np.asarray(x, float)
    h = np.diff(xn)
    d = np.diff(yn) / h
    m = np.zeros_like(yn)
    for k in range(1, len(xn) - 1):
        if d[k - 1] * d[k] > 0:
            w1, w2 = 2 * h[k] + h[k - 1], h[k] + 2 * h[k - 1]
            m[k] = (w1 + w2) / (w1 / d[k - 1] + w2 / d[k])

    def end(h0, h1, d0, d1):
        s = ((2 * h0 + h1) * d0 - h0 * d1) / (h0 + h1)
        if s * d0 <= 0:
            return 0.0
        if d0 * d1 <= 0 and abs(s) > 3 * abs(d0):
            return 3 * d0
        return s
    m[0] = end(h[0], h[1], d[0], d[1])
    m[-1] = end(h[-1], h[-2], d[-1], d[-2])
    i = np.clip(np.searchsorted(xn, x) - 1, 0, len(xn) - 2)
    t = (x - xn[i]) / h[i]
    h00, h10 = (1 + 2 * t) * (1 - t) ** 2, t * (1 - t) ** 2
    h01, h11 = t * t * (3 - 2 * t), t * t * (t - 1)
    return (h00 * yn[i] + h10 * h[i] * m[i] + h01 * yn[i + 1]
            + h11 * h[i] * m[i + 1])


def tabulated(f, y_min=1e-7, y_max=400.0, n=6000):
    """A fast stand-in for a smooth function f(y) > 0 of y > 0: f is
    evaluated once on a log grid, then interpolated linearly in ln y.
    A float argument takes a pure-Python path (no numpy call), which is
    what an ODE solver calling f at every step needs.

    Returns:
        function of a float or an array.
    """
    grid = np.geomspace(y_min, y_max, n)
    vals = np.asarray(f(grid), dtype=float)
    lv = vals.tolist()
    l0 = math.log(y_min)
    dl = math.log(grid[1] / grid[0])
    lgrid = np.log(grid)

    def g(y):
        if isinstance(y, float):
            t = (math.log(min(max(y, y_min), y_max)) - l0) / dl
            i = min(int(t), n - 2)
            w = t - i
            return lv[i] * (1 - w) + lv[i + 1] * w
        return np.interp(np.log(np.clip(y, y_min, y_max)), lgrid, vals)
    return g


def _proton_gas_gh(y):
    """G and H of the free proton gas (Day 11, Step 2): H = 1/s,
    G = (1 - erf(sqrt y) / (2 y s)) / s, with s = N / y."""
    r = np.sqrt(y)
    e = erf(r)
    N = (y + 0.5) * e + r / math.sqrt(math.pi) * np.exp(-y)
    dN = e + np.exp(-y) / np.sqrt(math.pi * y)
    return y * y * dN / N ** 2, y / N


def water_gh(y, law):
    """Cadilhac's G(y) and H(y) for hydrogen in this water (Day 11),
    y = E/kT at law["cadilhac"]["temperature"]. For an ODE solver wrap
    each in ``tabulated``.

    Monotone cubics in x = sqrt(y) through the fitted nodes, blended
    linearly into the free proton gas between x_hi and x_free, where the
    water's hydrogen scatters like a free proton anyway.

    Returns:
        (G, H): arrays like y.
    """
    c = law["cadilhac"]
    y = np.asarray(y, float)
    x = np.sqrt(y)
    xn = np.concatenate([[0.0], c["x"]])
    xc = np.minimum(x, xn[-1])
    g = pchip(xn, np.concatenate([[0.0], c["G"]]), xc)
    h = pchip(xn, np.concatenate([[0.0], c["H"]]), xc)
    gf, hf = _proton_gas_gh(np.maximum(y, 1e-12))
    t = np.clip((x - c["x_hi"]) / (c["x_free"] - c["x_hi"]), 0.0, 1.0)
    return (1 - t) * g + t * gf, (1 - t) * h + t * hf


def slowing_down_exact(nuc, temperature, sigma0, bounds=None, e_min=3.0,
                       e_max=1000.0, A=None, per_eps=100):
    """Exact slowing-down flux in a homogeneous mixture of one resonance
    absorber with a background (Day 12).

    Per absorber atom, with the background acting as a narrow-resonance
    moderator (it hands every neutron a fresh 1/E, sigma0 per unit
    lethargy) and the absorber's own elastic scattering treated exactly:

        (sigma_t(E) + sigma0) phi(E) = sigma0 / E
            + 1/(1 - alpha) int_E^{E/alpha} sigma_s(E') phi(E') dE'/E',

    alpha = ((A - 1)/(A + 1))^2. In lethargy, with psi = E phi, the integral
    has the kernel e^{-(u - u')} over one maximum lethargy gain
    eps = ln(1/alpha); it is kept as a running sum, so one sweep from high
    to low energy (trapezoid, implicit in the new point) solves it. Above
    e_max the flux is taken as psi = 1 with the scattering of the top point.

    Args:
        nuc: nuclide of the evaluation (pointwise data at ``temperature``).
        sigma0: background per absorber atom (b).
        bounds: group boundaries (eV); those inside [e_min, e_max] are
            added to the grid exactly, so group averages need no
            interpolation.
        A: mass ratio of the scatterer (default: the nuclide's); A = 1 makes
            every collision a hydrogen collision, a large A a heavy one.
        per_eps: lethargy steps per maximum lethargy gain (at most 2e-4
            per step).

    Returns:
        (energy ascending, phi, xs): flux per unit energy (1/E far from
        resonances without absorption) and the pointwise reactions.
    """
    from .pointwise import pointwise
    A = nuc["awr"] if A is None else float(A)
    alpha = ((A - 1.0) / (A + 1.0)) ** 2
    eps = math.log(1.0 / alpha) if alpha > 0 else math.inf
    du = min(eps / per_eps, 2e-4)
    n = int(math.ceil(math.log(e_max / e_min) / du))
    du = math.log(e_max / e_min) / n
    u = np.arange(n + 1) * du                    # u = ln(e_max / E)
    E = e_max * np.exp(-u)
    xs = pointwise(nuc, E, temperature)
    st, ss = xs["total"], xs["elastic"]
    c = 1.0 / (1.0 - alpha)
    k = int(round(eps / du)) if alpha > 0 else None
    eu = np.exp(u)
    psi = np.empty(n + 1)
    G = np.empty(n + 1)          # int_{-inf}^{u_i} sigma_s psi e^{u'} du'
    psi[0], G[0] = 1.0, ss[0]
    for i in range(1, n + 1):
        if k is None:
            g_lo = 0.0
        else:
            j = i - k
            g_lo = G[j] if j >= 0 else ss[0] * math.exp(u[i] - k * du)
        prev = ss[i - 1] * psi[i - 1] * eu[i - 1]
        base = G[i - 1] + 0.5 * du * prev - g_lo
        psi[i] = ((sigma0 + c * base / eu[i])
                  / (st[i] + sigma0 - 0.5 * c * du * ss[i]))
        G[i] = G[i - 1] + 0.5 * du * (prev + ss[i] * psi[i] * eu[i])
    E, psi = E[::-1], psi[::-1]
    if bounds is not None:
        b = np.asarray(bounds, dtype=float)
        add = b[(b > E[0]) & (b < E[-1])]
        add = add[~np.isin(add, E)]
        if len(add):
            p_add = np.exp(np.interp(np.log(add), np.log(E), np.log(psi)))
            E = np.concatenate([E, add])
            psi = np.concatenate([psi, p_add])
            order = np.argsort(E)
            E, psi = E[order], psi[order]
    return E, psi / E, pointwise(nuc, E, temperature)


# --------------------------------------------------------------------------
# Day 14: escape from a cylinder
# --------------------------------------------------------------------------

#: Gauss-Legendre nodes and weights on [0, pi/2], for the Bickley function
#: and the chord integral of the cylinder (48 points: 1e-10 relative).
_GL_N = 48


def _gauss_quarter():
    t, w = np.polynomial.legendre.leggauss(_GL_N)
    return 0.25 * math.pi * (t + 1.0), 0.25 * math.pi * w


def ki3(x):
    """Bickley-Naylor function Ki_3(x) = int_0^{pi/2} cos^2(t) e^{-x/cos t} dt.

    Ki_n is what an exponential attenuation e^{-Sigma s} becomes when the
    neutron's direction is integrated over the polar angle of an infinite
    cylinder (the chord seen in the plane, x, is stretched to x/cos t in
    3D). Ki_3(0) = pi/4.

    Args:
        x: optical length(s) >= 0, any shape.
    """
    th, wt = _gauss_quarter()
    x = np.asarray(x, dtype=float)
    c = np.cos(th)
    return np.sum(wt * c * c * np.exp(-x[..., None] / c), axis=-1)


def _escape_exact(tau):
    """P_esc of a cylinder of optical radius tau by direct quadrature."""
    th, wt = _gauss_quarter()
    c = np.cos(th)
    trans = (4.0 / math.pi) * np.sum(wt * c * ki3(2.0 * tau[..., None] * c),
                                     axis=-1)
    small = tau < 1e-6
    safe = np.where(small, 1.0, tau)
    # a thin rod: 1 - T = 2 tau to first order (Cauchy), so P_esc -> 1
    return np.where(small, 1.0, (1.0 - trans) / (2.0 * safe))


_ESCAPE_TABLE = {}


def _escape_table():
    """log P_esc on 3000 log-spaced optical radii 1e-6 ... 1e4 (cached)."""
    if not _ESCAPE_TABLE:
        lt = np.linspace(math.log(1e-6), math.log(1e4), 3000)
        _ESCAPE_TABLE["lt"] = lt
        _ESCAPE_TABLE["lp"] = np.log(_escape_exact(np.exp(lt)))
    return _ESCAPE_TABLE["lt"], _ESCAPE_TABLE["lp"]


def cylinder_escape(sigma_t, radius):
    """Exact first-flight escape probability from an infinite cylinder
    with a flat, isotropic source (Day 14).

    A neutron born uniformly inside escapes without collision with

        P_esc = (1 - T) / (Sigma_t lbar),   lbar = 4V/S = 2 r,

    where T is the probability that a neutron entering through the surface
    (cosine current) crosses without collision. For the cylinder, with the
    impact parameter y = sin(t) of the chord in the plane (length
    2 r cos t) and the polar angle folded into Ki_3,

        T = (4/pi) int_0^{pi/2} cos(t) Ki_3(2 Sigma_t r cos t) dt.

    Up to 3000 values are computed directly (1e-10); longer arrays, such
    as a pointwise energy grid, are interpolated in a cached table of
    log P against log(Sigma_t r) (3e-6), which is 20 times faster.

    Args:
        sigma_t: macroscopic total cross section(s) (1/cm), any shape.
        radius: cylinder radius (cm).

    Returns:
        P_esc, same shape as ``sigma_t``: 1 for a transparent rod,
        1/(Sigma_t lbar) for a black one.
    """
    tau = np.asarray(sigma_t, dtype=float) * radius
    if tau.size <= 3000:
        return _escape_exact(tau)
    lt, lp = _escape_table()
    t = np.clip(tau, 1e-6, None)
    out = np.exp(np.interp(np.log(t), lt, lp))
    big = tau > 1e4
    out = np.where(big, 1.0 / (2.0 * np.where(big, tau, 1.0)), out)
    return np.where(tau < 1e-6, 1.0, out)


# --------------------------------------------------------------------------
# Day 16: Dancoff correction of a rod lattice
# --------------------------------------------------------------------------

def lattice_dancoff(r, pitch, sigma_m, lattice="square", n_y=128, n_a=128,
                    tau_max=25.0):
    """Dancoff correction C of a rod in an infinite lattice of black rods,
    by Carlvik's direct method (AE-257, eqs. 2-3).

    A neutron leaves the rod surface with a cosine distribution. Seen in
    the plane, its path is a straight line with impact parameter y in
    [-r, r] and angle a; it crosses the moderator for a length t before it
    meets another rod (or never). Folding in the polar angle,

        C = (1 / Ki3(0)) * average over y and a of Ki3(Sigma_m t).

    The average over a runs over the symmetry sector (45 degrees square,
    30 degrees hexagonal), both by Gauss-Legendre (``n_y`` x ``n_a``
    points; with 128 x 128 the AE-257 tables are met to about 2e-4).
    Rods farther than ``tau_max`` mean free paths are ignored.

    Args:
        r: rod radius (cm); pitch: lattice pitch (cm).
        sigma_m: moderator macroscopic total cross section (1/cm).
        lattice: "square" or "hex".
    """
    reach = tau_max / sigma_m + 2.0 * pitch
    n = int(math.ceil(reach / pitch)) + 1
    i, j = np.meshgrid(np.arange(-n, n + 1), np.arange(-n, n + 1),
                       indexing="ij")
    if lattice == "square":
        cx, cy, a0 = i * pitch, j * pitch, math.pi / 4
    elif lattice == "hex":
        cx, cy = (i + 0.5 * j) * pitch, j * pitch * math.sqrt(3.0) / 2
        a0 = math.pi / 6
    else:
        raise ValueError(f"lattice {lattice!r}: 'square' or 'hex'")
    c = np.stack([cx.ravel(), cy.ravel()], axis=1).astype(float)
    dist = np.hypot(c[:, 0], c[:, 1])
    c = c[(dist > 0) & (dist < reach)]
    ty, wy = np.polynomial.legendre.leggauss(n_y)
    y, wy = r * ty, 0.5 * wy                 # average over y in [-r, r]
    ta, wa = np.polynomial.legendre.leggauss(n_a)
    angles, wa = 0.5 * a0 * (ta + 1.0), 0.5 * wa
    s_exit = np.sqrt(r * r - y * y)          # leaving the central rod
    total = 0.0
    for a, w in zip(angles, wa):
        along = c[:, 0] * math.cos(a) + c[:, 1] * math.sin(a)
        off = -c[:, 0] * math.sin(a) + c[:, 1] * math.cos(a)
        db = off[None, :] - y[:, None]
        hit = (np.abs(db) < r) & (along[None, :] > 0)
        s_in = np.where(hit, along[None, :]
                        - np.sqrt(np.clip(r * r - db * db, 0.0, None)),
                        np.inf)
        t = s_in.min(axis=1) - s_exit
        tau = np.where(np.isfinite(t), sigma_m * t, 1e9)
        total += w * float(np.sum(wy * ki3(tau)))
    return total / (math.pi / 4.0)


# ---------------------------------------------------------------- Day 19

_KI3_TABLE = {}


def ki3_fast(x):
    """Ki_3 by linear interpolation in a table (2e-6 absolute), for the
    millions of calls of a collision-probability matrix. 0 beyond x = 60."""
    if not _KI3_TABLE:
        grid = np.concatenate([np.linspace(0.0, 1.0, 4001)[:-1],
                               np.geomspace(1.0, 60.0, 4000)])
        _KI3_TABLE["x"], _KI3_TABLE["y"] = grid, ki3(grid)
    return np.interp(x, _KI3_TABLE["x"], _KI3_TABLE["y"], right=0.0)


def annular_tracks(radii, n_per=8):
    """Chords through a cylinder made of annuli, for collision
    probabilities.

    All directions in the plane are equivalent in an annular cell, so one
    direction suffices: parallel chords at heights y in (-R, R), placed by
    Gauss-Legendre quadrature in every band between two radii. In the band
    (r_{k-1}, r_k) the chord through annulus k has a square-root edge at
    y = r_k; the substitution y = r_k - (r_k - r_{k-1}) s^2 makes it smooth
    for the quadrature in s. Each chord runs from the
    outer surface inwards and out again; the innermost annulus it reaches
    is crossed once, the others twice.

    Args:
        radii: outer radii of the annuli, ascending (cm); the last is the
            cell surface.
        n_per: Gauss points per band.

    Returns:
        dict with radii, volumes (areas pi (r_i^2 - r_{i-1}^2)), weights
        (K,) in cm (they integrate dy over both halves), regions (K, L)
        the annulus of each segment along the chord (-1 = padding), and
        lengths (K, L) in cm, L = 2 n - 1.
    """
    r = np.asarray(radii, dtype=float)
    n = len(r)
    edges = np.concatenate([[0.0], r])
    x, w = np.polynomial.legendre.leggauss(n_per)
    ys, ws = [], []
    s, ws_ = 0.5 * (x + 1.0), 0.5 * w           # Gauss on s in (0, 1)
    for k in range(n):
        lo, hi = edges[k], edges[k + 1]
        ys.append(hi - (hi - lo) * s * s)
        ws.append(2.0 * (hi - lo) * s * ws_)
    ys = np.concatenate(ys)
    ws = 2.0 * np.concatenate(ws)              # y < 0 mirrors y > 0
    L = 2 * n - 1
    reg = -np.ones((len(ys), L), dtype=int)
    ln = np.zeros((len(ys), L))
    for t, y in enumerate(ys):
        h = np.sqrt(np.maximum(r * r - y * y, 0.0))
        seg = h - np.concatenate([[0.0], h[:-1]])
        inner = int(np.argmax(seg > 0))
        out = list(range(n - 1, inner - 1, -1))
        path = out + out[-2::-1]
        lens = ([seg[i] for i in out[:-1]] + [2.0 * seg[inner]]
                + [seg[i] for i in out[-2::-1]])
        reg[t, :len(path)] = path
        ln[t, :len(path)] = lens
    return {"radii": r, "volumes": math.pi * np.diff(edges ** 2),
            "weights": ws, "regions": reg, "lengths": ln}
