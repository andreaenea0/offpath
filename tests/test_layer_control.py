"""Independent geometry and spectral checks on the two layer contrasts."""

from fractions import Fraction as Q
from itertools import pairwise, product
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "research"))
    import layer_control

    return layer_control


def pair(directions, x):
    t = sum(a * a for a in x)
    return [
        (
            1
            - Q(
                3 * sum(a * b for a, b in zip(u, x, strict=True)) ** 2,
                t * sum(i * i for i in u),
            )
        )
        ** 2
        for u in directions
    ]


def test_projection_identity(model):
    # Both sides have degree four after clearing denominators.
    for x, y, z in product(range(-2, 3), repeat=3):
        t = x * x + y * y + z * z
        if not t:
            continue
        m = pair(model.DIRECTIONS + model.BODY, (x, y, z))
        assert model.project(m[:9]) == Q(6 * (3 * x * x - t), 7 * t)
        assert model.body(m[9:]) == Q(8 * x * x * y * z, t * t)
        assert model.off_diagonal(m) == Q(18 * y * z, 7 * t)
    assert sum(map(abs, model.WEIGHTS)) == Q(18, 7)
    with pytest.raises(ValueError):
        model.project([1] * 8)


def test_quadrupole_under_common_tilt(model):
    rng = np.random.default_rng(411)
    axes = np.array(model.DIRECTIONS + model.BODY)
    axes = axes / np.linalg.norm(axes, axis=1)[:, None]
    atoms = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1], [1, 0, 0]]) / np.sqrt(
        [[3], [3], [3], [3], [1]]
    )
    for _ in range(10):
        frame, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        b = axes @ frame
        m = (1 - 3 * (b @ atoms.T) ** 2) ** 2
        cubic = m[:, :4].sum(1)
        assert float(model.project(cubic[:9])) == pytest.approx(0, abs=1e-13)
        assert float(model.off_diagonal(cubic)) == pytest.approx(0, abs=1e-13)
        signal = m @ np.array([2, 2, 1, 1, 0.5])
        x, y, z = b[0]
        expected = 0.5 * 12 / 7 * (3 * x * x - 1) / 2 + 2 * y * z * 2 * 6 / 7
        assert float(model.project(signal[:9])) == pytest.approx(expected, abs=1e-13)


def direct(model, p, phase, radius):
    # Absolute lattice membership, one real origin per plane. Compute all 13
    # dipolar moments directly, without invoking projected or lagged coefficients.
    dirs = model.DIRECTIONS + model.BODY
    m = [Q(0)] * len(dirs)
    for i, probability in enumerate(p):
        a = i + phase
        origin = (a, 2 * (a % 2) - a, a % 2)
        for x, y, z in product(range(-radius, radius + 1), repeat=3):
            t = x * x + y * y + z * z
            if not (0 < t <= radius * radius and 0 <= i + x < len(p)):
                continue
            r = (x, y, z)
            u, v, w = [b + c for b, c in zip(origin, r, strict=True)]
            if not u % 2 == v % 2 == w % 2 or (u + v + w) % 4 != 3 * (u % 2):
                continue
            wt = probability * p[i + x] * Q(512, t**3) / sum(p)
            m = [a + wt * b for a, b in zip(m, pair(dirs, r), strict=True)]
    return model.project(m[:9]), model.body(m[9:]), model.off_diagonal(m)


def test_sparse_interfaces_against_all_pairs(model):
    slabs = [(2, Q(1, 5)), (1, 0), (1, 1), (4, Q(3, 5)), (1, Q(3, 5)), (2, Q(1, 7))]
    profile = [p for n, p in slabs for _ in range(n)]
    radius = 8
    for phase in (0, -1):
        expected = direct(model, profile, phase, radius)
        got = [model.kernel(radius).film(slabs)]
        got.extend(
            model.film_registry(slabs, phase, yz=yz, radius=radius) for yz in (False, True)
        )
        assert all(
            abs(ref - val.value) < Q(1, 10**14) for ref, val in zip(expected, got, strict=True)
        )
    with pytest.raises(ValueError):
        model.film_registry([(4, 0)])
    with pytest.raises(ValueError):
        model.registry(0)


def test_quotient_bound_and_nullspace(model):
    k = model.kernel()
    lo, hi = model.bounds(k)
    assert Q(".105") < lo < 1 and 39 < hi < 40
    assert model.quotient_error(k) < Q("1.567")
    # Independent positive definiteness check with the leading constant removed.
    a = np.asarray(k.coeff, dtype=float) / model.SCALE
    b = np.diag(a[2:127:2]) + np.diag(a[3:126:2] / 2, 1) + np.diag(a[3:126:2] / 2, -1)
    b[0, 0] -= 0.835
    assert np.linalg.eigvalsh(b).min() > 0
    for n in range(1, 10):
        for p in ([Q(3, 5)] * n, [1, 0] * n):
            v = k.profile(p)
            assert abs(v.value) <= v.error
        if n > 1:
            p = [Q(i, n) for i in range(2)] * n + [0]
            t = sum((x - p[i - 2]) ** 2 for i, x in enumerate(p)) / (4 * sum(p))
            v = k.profile(p)
            assert lo * t < -v.value - v.error and -v.value + v.error < hi * t


def test_phase_signal_blur_and_residuals(model):
    # Alternating sums independently verified for all lags of several periods.
    for n in range(1, 15):
        p = [1] * n + [0] * n
        smeared = [Q(p[i] + p[i - 1], 2) for i in range(2 * n)]

        def corr(v, j):
            return sum((-1) ** i * x * v[(i + j) % len(v)] for i, x in enumerate(v))

        for j in range(1, 6 * n, 2):
            assert corr(p, j) == (0 if n % 2 else (-1) ** (j // n))
            assert corr(smeared, j) == 0
        for yz in (False, True):
            b = model.registry(n, yz=yz)
            assert b.value == -model.registry(n, phase=1, yz=yz).value
            if n % 2:
                assert b.value == b.error == 0
            else:
                assert b.value - b.error > 0
    for r in model.kernels(128)[1:]:
        assert Q(sum(map(abs, r.coeff[2:])), model.SCALE) + r.error(0) < Q("0.66")
    assert float(model.registry(12).value) * model.scale() == pytest.approx(0.688233, abs=1e-6)
    assert float(model.registry(12, yz=True).value) * model.scale() == pytest.approx(
        0.654987, abs=1e-6
    )
    hz = model.unit(3.567, 10.705) * 1e-6
    mounted = model.specimen(12, True)
    p = model.film_registry(mounted, -mounted[0][0])
    assert float(p.value) * hz == pytest.approx(0.146339, abs=1e-6)


def test_tetragonal_false_positive(model):
    assert model.strain_control(0, radius=8).value == 0
    b = model.strain_control()
    assert b.value + b.error < 0
    c = model.strain_control(Q(".00015"))
    assert c.value - c.error > 0
    with pytest.raises(ValueError):
        model.strain_control(Q(".01"))


def test_six_directions_resolve_adjacent_plane_asymmetry(model):
    gain, err = model.lag_one_certificate()
    assert 42 < gain < 43 and 0 < err < Q("0.0000195")
    rng = np.random.default_rng(921)
    for n in (2, 3, 7, 9, 14, 32, 55):
        p = [Q(int(x), 10) for x in rng.integers(0, 11, size=n)]
        p[0] = 1
        x = sum((-1) ** i * a * b for i, (a, b) in enumerate(pairwise(p))) / sum(p)
        slabs = [(1, z) for z in p]
        for phase in (0, 1):
            b = model.film_registry(slabs, phase)
            q = model.film_registry(slabs, phase, yz=True)
            # Synthetic data with independent baselines in the two families.
            h = Q(7, 3) * q.value - Q(9, 4) * b.value
            measured = [100 + h, 100, 20 + b.value, 20 + b.value, 20 - b.value, 20 - b.value]
            assert abs(model.lag_one(measured, 1) - (-1) ** phase * x) < err
    with pytest.raises(ValueError):
        model.lag_one([0] * 6, 0)
