"""Independent checks for orbital phases, nonlinear observables and error budgets."""

import numpy as np
import pytest

from offpath.recoil import compact, local, outside_budget, stencil


def fields(t):
    x, y, z = np.cos(2 * t).T
    c = np.prod(np.cos(t), axis=1)
    s = np.prod(np.sin(t), axis=1)
    p = c - s
    a, b, d = 1 - y * z, 1 - z * x, 1 - x * y
    e = (a + b + d) / 3
    return p, e, (x, y, z)


def random_angles():
    rng = np.random.default_rng(42)
    return np.vstack(
        (
            rng.uniform(-np.pi, np.pi, (500, 3)),
            np.zeros(3),
            np.full(3, np.pi / 2),
            np.full(3, np.pi / 4),
            [0, 0, np.pi / 2],
        )
    )


@pytest.mark.parametrize("degree", [1, 2, 3])
def test_reference_fourier_convention(degree):
    t = random_angles()
    p, e, _ = fields(t)
    rule = stencil(degree)
    f = np.exp(1j * t @ rule.g.T)
    expected = p * sum(x * (1 - p * p) ** i for i, x in enumerate([1, 0.5, 0.375][:degree]))
    np.testing.assert_allclose(f @ rule.p, expected, atol=5e-14, rtol=0)
    np.testing.assert_allclose(f @ rule.v, e**degree, atol=5e-14, rtol=0)
    assert np.all(abs(expected - np.sign(p)) <= e**degree + 1e-13)


def test_tighter_aperture_and_witness():
    t = random_angles()
    r = compact()
    p, e, (x, y, z) = fields(t)
    f = np.exp(1j * t @ r.g.T)
    q = (f @ r.p).real
    v = (f @ r.v).real
    # Independent evaluation in elementary symmetric polynomials.
    s1, s2, s3 = x + y + z, x * y + y * z + z * x, x * y * z
    expected = 1 - s1**2 * s2 / 12 - s1**2 / 6 - s1 * s3 / 4 + 2 * s2**2 / 3 - s2 / 2 - s3**2
    np.testing.assert_allclose(v, expected, atol=1e-13, rtol=0)
    assert np.all(v <= e**3 + 1e-13)
    assert np.all(abs(np.sign(p) - q) <= v + 1e-13)
    assert np.all(abs(np.sign(p) - q) <= e**3 + 1e-13)
    np.testing.assert_allclose(q[-4:], [1, -1, 0, 0], atol=1e-13)
    assert len(r.g) == 187
    assert (r.g**2).sum(axis=1).max() == 48
    odd = r.g[r.p != 0]
    even = r.g[r.v != 0]
    assert np.all(odd % 2 == 1) and np.all(even % 2 == 0)
    assert np.all(even.sum(axis=1) % 4 == 0)
    assert (odd**2).sum(axis=1).max() == 43


@pytest.mark.parametrize("r", [compact(), stencil(3)])
def test_mixed_thermal_law_and_adversarial_coefficient_errors(r):
    # No Gaussianity or reflection symmetry. Use a one-sided cloud at each site.
    rng = np.random.default_rng(547)
    t = rng.exponential(0.06, (38, 3))
    t[22:] += np.pi / 2
    weights = rng.dirichlet(np.ones(len(t)))
    f = weights @ np.exp(1j * t @ r.g.T)
    truth = weights @ np.sign(fields(t)[0])
    eps = 2e-6
    for sign in (-1, 1):
        row = sign * r.p - r.v
        direction = np.divide(row.conj(), abs(row), out=np.zeros_like(row), where=abs(row) > 0)
        direction[len(row) // 2] = 0
        lo, hi = r.interval(f + eps * direction, error=eps)
        assert lo <= truth <= hi
    reflected = (1j) ** (r.g.sum(axis=1) % 4) * f.conj()
    np.testing.assert_allclose(
        r.interval(reflected), -np.array(r.interval(f))[::-1], atol=1e-12
    )


def test_boundary_mass_and_site_leakage():
    r = compact()
    f = np.exp(1j * r.g.sum(axis=1) * (np.pi / 4))
    np.testing.assert_allclose(r.interval(f), [-1, 1], atol=1e-13)
    # A mistaken basin assignment of 1% shifts the signed mean by 2%.
    wrong = 0.99 + 0.01 * (1j) ** (r.g.sum(axis=1) % 4)
    np.testing.assert_allclose(r.interval(wrong, leakage=0.02), [0.96, 1.0], atol=1e-13)


def test_invalid_coefficients():
    with pytest.raises(ValueError):
        stencil(0)
    r = compact()
    a = np.ones(len(r.g), complex)
    for kwargs in ({"leakage": -1}, {"error": np.nan}, {"leakage": np.inf}):
        with pytest.raises(ValueError):
            r.interval(a, **kwargs)
    for bad in (a[:-1], 0.5 * a, a * 2, np.full_like(a, np.inf)):
        with pytest.raises(ValueError):
            r.interval(bad)
    a[0] = 0
    with pytest.raises(ValueError, match="conjugate"):
        r.interval(a)


def test_phase_origin_invariance():
    # A change in the site phase of an eigenvector requires the inverse
    # change in the corresponding probe column. Check a cross term, not just |A|².
    rng = np.random.default_rng(35)
    q = np.array([0, 8, 15]) / 16
    tau = np.array([[0, 0, 0], [0.25, 0.25, 0.25]])
    u = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
    g = np.array([[1, 1, 1], [0, 0, 0]])

    def cross(probe, modes):
        amplitudes = ((probe @ modes.T) * np.exp(2j * np.pi * (probe @ tau.T))).sum(axis=1)
        return amplitudes[0] * amplitudes[1].conj()

    full = q + g
    change = np.exp(2j * np.pi * (tau @ q))[:, None]
    direct = cross(full, u)
    reduced = ((full @ (u * change).T) * np.exp(2j * np.pi * (g @ tau.T))).sum(axis=1)
    np.testing.assert_allclose(direct, reduced[0] * reduced[1].conj(), atol=1e-13)
    assert abs(direct - cross(full, u * change)) > 0.1


@pytest.mark.parametrize("kind", ["all", "allowed"])
def test_eight_site_rule_against_assigned_labels(kind):
    rng = np.random.default_rng(2026)
    r = local(kind)
    cap = np.pi / 4
    a = np.pi * np.array([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]])
    sites = np.vstack((a, a + np.pi / 2))
    labels = np.repeat([1, -1], 4)
    draws = rng.integers(8, size=300)
    t = sites[draws] + rng.uniform(-cap, cap, (len(draws), 3))
    f = np.exp(1j * t @ r.g.T)
    q, v = f @ r.p, f @ r.v
    error = abs(q - labels[draws])
    assert np.all(error <= v.real + 1e-12)
    factor = 63 if kind == "all" else 19
    assert np.all(v.real <= factor * fields(t)[1] ** 3 + 1e-12)
    assert np.max(abs(v.imag)) < 1e-12
    np.testing.assert_allclose(np.exp(1j * sites @ r.g.T) @ r.p, labels, atol=1e-13)
    # A rare atom outside the assigned cube can have large polynomial error.
    # Check the allowance with adversarial complex errors at either endpoint.
    rare = 0.00001
    truth = (1 - rare) * labels[draws].mean() - rare
    data = (1 - rare) * f.mean(0) + rare * np.exp(1j * np.pi * r.g.sum(1))
    for sign in (-1, 1):
        row = r.p + sign * r.v
        d = np.divide(row.conj(), abs(row), out=np.zeros_like(row), where=abs(row) > 0)
        d[~r.g.any(1)] = 0
        lo, hi = r.interval(data + 1e-6 * d, error=1e-6, leakage=outside_budget(r, rare))
        assert lo <= truth <= hi


def test_local_prior_really_matters():
    r = local()
    at_empty = np.exp(1j * np.pi * r.g.sum(1))
    assert np.sign(fields(np.full((1, 3), np.pi))[0][0]) == -1
    assert abs(r.p @ at_empty + 1) < 1e-12
    assert (r.v @ at_empty).real > 1
    assert outside_budget(r, 0) == 0
    with pytest.raises(ValueError):
        outside_budget(r, -0.1)
    with pytest.raises(ValueError):
        local("unknown")
