import numpy as np
import pytest

from richelieu_dic.synthetic import (
    Affine,
    Sinusoidal,
    Translation,
    deformation_from_dict,
    strain_tensors,
)

RNG = np.random.default_rng(0)
X = RNG.uniform(0, 300, size=(50, 40))
Y = RNG.uniform(0, 300, size=(50, 40))

CASES = [
    Translation(1.37, -0.42),
    Affine.from_strain(0.02, -0.006, 0.003, rotation_deg=5.0, center=(150, 150), t=(0.3, 0.1)),
    Sinusoidal(0.8, 35.0, component="x", along="y"),
    Sinusoidal(0.5, 60.0, component="y", along="y", phase=0.3) + Translation(0.25, 0.0),
]


@pytest.mark.parametrize("d", CASES, ids=lambda d: d.describe()["type"])
def test_inverse_is_exact(d):
    x, y = d.forward(X, Y)
    Xi, Yi = d.inverse(x, y)
    assert np.max(np.abs(Xi - X)) < 1e-9
    assert np.max(np.abs(Yi - Y)) < 1e-9


@pytest.mark.parametrize("d", CASES, ids=lambda d: d.describe()["type"])
def test_gradient_matches_finite_differences(d):
    h = 1e-5
    H = d.grad(X, Y)
    uxp, uyp = d.displacement(X + h, Y)
    uxm, uym = d.displacement(X - h, Y)
    vxp, vyp = d.displacement(X, Y + h)
    vxm, vym = d.displacement(X, Y - h)
    num = np.empty_like(H)
    num[..., 0, 0] = (uxp - uxm) / (2 * h)
    num[..., 1, 0] = (uyp - uym) / (2 * h)
    num[..., 0, 1] = (vxp - vxm) / (2 * h)
    num[..., 1, 1] = (vyp - vym) / (2 * h)
    assert np.max(np.abs(H - num)) < 1e-7


@pytest.mark.parametrize("d", CASES, ids=lambda d: d.describe()["type"])
def test_describe_roundtrip(d):
    d2 = deformation_from_dict(d.describe())
    a = d.displacement(X, Y)
    b = d2.displacement(X, Y)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


def test_strain_tensors_uniaxial():
    e = 0.05
    H = Affine.from_strain(exx=e).grad(np.zeros(1), np.zeros(1))[0]
    t = strain_tensors(H)
    assert t["engineering"][0, 0] == pytest.approx(e)
    assert t["green_lagrange"][0, 0] == pytest.approx(e + e * e / 2)
    assert t["hencky"][0, 0] == pytest.approx(np.log1p(e))
    assert t["hencky"][1, 1] == pytest.approx(0.0, abs=1e-15)


def test_rigid_rotation_has_zero_finite_strain():
    H = Affine.rotation(20.0).grad(np.zeros(1), np.zeros(1))[0]
    t = strain_tensors(H)
    assert np.max(np.abs(t["green_lagrange"])) < 1e-14
    assert np.max(np.abs(t["hencky"])) < 1e-14
    # la deformación ingenieril NO es objetiva: no es nula bajo rotación
    assert abs(t["engineering"][0, 0]) > 0.05


def test_non_invertible_affine_rejected():
    with pytest.raises(ValueError):
        Affine(F=[[1.0, 0.0], [0.0, -1.0]])
