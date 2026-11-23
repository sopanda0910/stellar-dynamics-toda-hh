"""Frequency analysis: a compact NAFF (Laskar 1990, 1993).

For a quasi-periodic signal f(t) = sum_k a_k exp(i w_k t), NAFF finds w_k to
accuracy ~1/T^4 (Hann window, p=1) instead of the FFT's 1/T bin width:
  1. window the signal, FFT, take the highest peak as a first guess;
  2. maximise |<f, e^{i w t}>| over w near that guess;
  3. subtract a e^{i w t} and repeat for the next line.

Use complex signals z = q + i p (sign of the frequency then carries the sense
of rotation).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

from .potentials import POTENTIALS, make_rhs


def _window(n, p=1):
    t = np.arange(n) / (n - 1)
    w = (1.0 - np.cos(2 * np.pi * t)) ** p
    return w / w.sum()


def naff(f, dt, n_freq=5, p=1):
    """Return (freqs, amps) of the n_freq strongest lines of complex series f
    sampled at interval dt. freqs in angular units (rad / time)."""
    f = np.asarray(f, dtype=complex).copy()
    n = len(f)
    t = np.arange(n) * dt
    w = _window(n, p)
    dw = 2 * np.pi / (n * dt)  # FFT bin width
    freqs, amps = [], []
    for _ in range(n_freq):
        spec = np.fft.fft(f * w)
        k = np.argmax(np.abs(spec))
        w0 = 2 * np.pi * np.fft.fftfreq(n, dt)[k]

        def neg_amp(om):
            return -np.abs(np.sum(f * w * np.exp(-1j * om * t)))

        res = minimize_scalar(neg_amp, bounds=(w0 - dw, w0 + dw), method="bounded",
                              options={"xatol": 1e-13 * max(1.0, abs(w0))})
        om = res.x
        e = np.exp(1j * om * t)
        a = np.sum(f * w * np.conj(e)) / np.sum(w * np.abs(e) ** 2)
        freqs.append(om)
        amps.append(a)
        f = f - a * e
    return np.array(freqs), np.array(amps)


def sample_orbit(w0, t_end, pot="hh", dt=0.05):
    """Uniformly sampled orbit, shape (4, n)."""
    _, force = POTENTIALS[pot]
    t = np.arange(0.0, t_end, dt)
    sol = solve_ivp(make_rhs(force), (0.0, t[-1]), w0, method="DOP853",
                    rtol=1e-11, atol=1e-12, t_eval=t)
    return sol.y


def leading_frequencies(w, dt, n_freq=1):
    """Leading NAFF frequencies of x + i p_x and y + i p_y."""
    fx, _ = naff(w[0] + 1j * w[2], dt, n_freq)
    fy, _ = naff(w[1] + 1j * w[3], dt, n_freq)
    return fx, fy


def frequency_diffusion(w0, t_end, pot="hh", dt=0.05):
    """Laskar's diffusion indicator: log10 |Δν/ν| of the leading frequency of
    y + i p_y between the two halves of the orbit. Regular orbits give about
    -8 or below; chaotic orbits about -3 to -1."""
    w = sample_orbit(w0, t_end, pot, dt)
    h = w.shape[1] // 2
    _, f1 = leading_frequencies(w[:, :h], dt)
    _, f2 = leading_frequencies(w[:, h:2 * h], dt)
    return np.log10(abs(f2[0] - f1[0]) / abs(f1[0]) + 1e-16)
