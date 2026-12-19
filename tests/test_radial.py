from pybhpt.radial import renormalized_angular_momentum, RadialTeukolsky, InterpolatedRadialTeukolsky
import pybhpt.radial
import warnings
import pytest
import subprocess
import sys
import numpy as np

test_data_renormalized_angular_momentum = [
    ([-2, 5, 2, 0.99, 2.1], -2.45191080799969j),
    ([-2, 15, 2, 0.99, 2.1], 14.855326709178254),
    ([-2, 20, 2, 0.99, 6.5], -5.953247813925858j),
    ([-2, 30, 2, 0.99, 6.5], 29.78319684515244)
]

@pytest.mark.parametrize("params, expected", test_data_renormalized_angular_momentum)
def test_renormalized_angular_momentum(params, expected):
    nu = renormalized_angular_momentum(*params)
    assert np.isclose(np.cos(2.*np.pi*nu), np.cos(2.*np.pi*expected), rtol=1e-9, atol = 0), f"Expected {expected}, got {nu} for parameters {params}"

def test_radial_teukolsky_init():
    with pytest.raises(ValueError):
        RadialTeukolsky(0, 10, 2, 1.1, 0.1, [5.])  # invalid a
    with pytest.raises(ValueError):
        RadialTeukolsky(-1, 1, 2, 0.5, 0.1, [5.])  # invalid j
    with pytest.raises(ValueError):
        RadialTeukolsky(2, 2, 2, 0.5, 0.1, [1.])  # invalid r
    with pytest.raises(AttributeError):
        RadialTeukolsky(0.5, 2, 2, 0.5, 0.1, 10.) # invalid r type

def test_radial_teukolsky_solve():
    with pytest.raises(ValueError):
        Rt = RadialTeukolsky(0, 10, 2, 0.5, 0.1, [5.])
        Rt.solve("HYPERBOLIC", "None")  # invalid method
    with pytest.raises(ValueError):
        Rt = RadialTeukolsky(0.5, 2, 2, 0.5, 0.1, [5.])
        Rt.solve("AUTO", "Down") # invalid boundary condition

@pytest.mark.parametrize("s", [0, 1, -1])
def test_radial_teukolsky_gsn_unsupported_spin(s):
    Rt = RadialTeukolsky(s, 2, 2, 0.5, 2.0, np.linspace(3, 30, 8))
    with pytest.raises(ValueError):
        Rt.solve("GSN", "Up")

# s = +2 Up is excluded: GSN obtains it by an ill-conditioned Teukolsky-Starobinsky flip of
# the s = -2 solution (see test_radial_teukolsky_gsn_spin_plus_2_up_warns).
@pytest.mark.parametrize("s, j, m, a, omega, bc", [
    (2, 2, 2, 0.99, 2.0, "In"),
    (2, 3, 3, 0.99, 2.0, "In"),
    (2, 2, 2, 0.9, 2.0, "In"),
    (2, 2, 0, 0.5, 2.0, "In"),
    (-2, 2, 2, 0.99, 2.0, "In"),
    (-2, 2, 2, 0.99, 2.0, "Up"),
    (-2, 3, 3, 0.99, 2.0, "Up"),
    (-2, 2, 0, 0.5, 2.0, "Up"),
])
def test_radial_teukolsky_gsn_matches_auto(s, j, m, a, omega, bc):
    r = np.linspace(3, 30, 8)
    ref = RadialTeukolsky(s, j, m, a, omega, r)
    ref.solve("AUTO", bc)
    gsn = RadialTeukolsky(s, j, m, a, omega, r)
    gsn.solve("GSN", bc)
    np.testing.assert_allclose(gsn.radialsolutions(bc), ref.radialsolutions(bc), rtol=1e-7, atol=0)
    np.testing.assert_allclose(gsn.radialderivatives(bc), ref.radialderivatives(bc), rtol=1e-7, atol=0)

@pytest.mark.parametrize("s, bc, warns", [
    (2, "Up", True),
    (2, None, True),
    (2, "In", False),
    (-2, "Up", False),
])
def test_radial_teukolsky_gsn_spin_plus_2_up_warns(s, bc, warns):
    import warnings
    Rt = RadialTeukolsky(s, 2, 2, 0.9, 2.0, np.linspace(3, 30, 8))
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter("always")
        Rt.solve("GSN", bc)
    assert any(issubclass(w.category, RuntimeWarning) for w in record) == warns

@pytest.mark.parametrize("method", ["AUTO", "MST", "ASYMP", "HBL", "GSN", "TEUK"])
def test_radial_teukolsky_solve_auto(method):
    r = np.linspace(2.1, 100, 100)
    Rt = RadialTeukolsky(-2, 2, 2, 0.5, 0.1, r)
    if method == "MST":
        with pytest.warns(FutureWarning, match="deprecated"):
            Rt.solve(method, "None")
    else:
        Rt.solve(method, "None")
    assert Rt.radialsolutions('Up').shape == r.shape, f"Radial Up solutions shape mismatch for {method} method"
    assert Rt.radialsolutions('In').shape == r.shape, f"Radial In solutions shape mismatch for {method} method"

# Reference boundary values for a = 0, s = -2, l = 2, m = 2, omega = 0.3, computed with mpmath
# (60 digits) by optimally truncating the same series. The Up asymptotic series has c_5 = 0
# exactly for this mode, which previously stopped the summation early and pushed the Up
# boundary from r = 20/omega out to r = 533.
test_data_asymptotic_boundary = [
    ("Up", 20./0.3, -289930.7941591196-57469.09621284917j, 4617.701325123715-91814.33438341816j),
    ("In", 2.2, 0.11404129915797666+0.14104370771576444j, 1.556981634585168+1.2136522927301545j),
]

@pytest.mark.parametrize("bc, rb, R_ref, Rp_ref", test_data_asymptotic_boundary)
def test_radial_teukolsky_asymptotic_boundary(bc, rb, R_ref, Rp_ref):
    Rt = RadialTeukolsky(-2, 2, 2, 0., 0.3, np.array([4., 10.]))
    Rt.solveboundarycondition("ASYMP")
    assert np.isclose(Rt.boundarypoint(bc), rb, rtol=1e-14, atol=0), f"{bc} boundary moved to {Rt.boundarypoint(bc)}"
    assert np.isclose(Rt.boundarysolution(bc), R_ref, rtol=1e-12, atol=0)
    assert np.isclose(Rt.boundaryderivative(bc), Rp_ref, rtol=1e-12, atol=0)

def test_radial_teukolsky_auto_far_zone():
    # For omega*r > 100 AUTO tries the asymptotic series for both solutions. The horizon (In)
    # series diverges this far out, so AUTO must reject it and fall back to integration
    # rather than return a truncated divergent sum.
    r = np.linspace(500., 5000., 50)
    Rt = RadialTeukolsky(-2, 2, 2, 0.9, 0.3, r)
    Rt.solve("AUTO", "None")
    Rhbl = RadialTeukolsky(-2, 2, 2, 0.9, 0.3, r)
    Rhbl.solve("HBL", "None")
    for bc in ["In", "Up"]:
        assert np.allclose(Rt.radialsolutions(bc), Rhbl.radialsolutions(bc), rtol=1e-8, atol=0), f"AUTO {bc} solution disagrees with HBL"
        assert np.allclose(Rt.radialderivatives(bc), Rhbl.radialderivatives(bc), rtol=1e-8, atol=0), f"AUTO {bc} derivative disagrees with HBL"

def test_radial_teukolsky_asymptotic_boundary_failure_reported():
    # For a = 1 the asymptotic series give NaN boundary data at every retry. Once the retries
    # run out the failure must still be reported; it used to be dropped silently. The report
    # is printed by C++ and only flushed at exit, so run the solve in a separate process.
    code = (
        "import numpy as np\n"
        "from pybhpt.radial import RadialTeukolsky\n"
        "Rt = RadialTeukolsky(-2, 2, 2, 1., 0.1, np.array([3., 10.]))\n"
        "Rt.solveboundarycondition('ASYMP')\n"
    )
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr
    assert "(RADIALSOLVER) ERROR: Calculation of horizon side boundary value failed" in result.stdout
    assert "(RADIALSOLVER) ERROR: Calculation of infinity side boundary value failed" in result.stdout

def test_radial_teukolsky_near_extremal_horizon_boundary():
    # For a = 0.999 the default In boundary 1.1 r_+ lies outside the horizon series' radius of
    # convergence, |r - r_+| < 2 kappa. The series must reject it so the boundary moves inward.
    # Reference solutions were computed on main, where the boundary stayed at 1.1 r_+ and the
    # truncated sum happened to be accurate, and agree with TEUK integration to ~1e-13.
    a = 0.999
    kappa = np.sqrt(1. - a*a)
    rplus = 1. + kappa
    r = np.array([3., 10.])
    Rt = RadialTeukolsky(-2, 5, 2, a, 0.02, r)
    Rt.solve("AUTO", "In")
    assert rplus < Rt.boundarypoint("In") < rplus + 2.*kappa
    R_ref = np.array([-1591.3774212456742+503.99857568443264j, -59998484.632392526-2851215.822590392j])
    Rp_ref = np.array([-5610.473993908352+1414.5623325168212j, -46577097.17367911-3197014.1241712696j])
    assert np.allclose(Rt.radialsolutions("In"), R_ref, rtol=1e-10, atol=0)
    assert np.allclose(Rt.radialderivatives("In"), Rp_ref, rtol=1e-10, atol=0)

def test_radial_teukolsky_mst_deprecation_warning():
    r = np.array([10., 20.])
    Rt = RadialTeukolsky(-2, 2, 2, 0.5, 0.1, r)
    with pytest.warns(FutureWarning, match='"MST" solution method is deprecated') as record:
        Rt.solveboundarycondition("MST")
    # the warning should point at the caller, not at pybhpt internals
    assert record[0].filename == __file__

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Rt = RadialTeukolsky(-2, 2, 2, 0.5, 0.1, r)
        Rt.solveboundarycondition("AUTO")
        Rt.solve("AUTO")

def test_interpolated_radial_teukolsky_mst_deprecation_warning(monkeypatch):
    # stub out the Cython build; only the warning is under test
    monkeypatch.setattr(pybhpt.radial, "_InterpolatedRadialTeukolskyCython", lambda *args: None)
    with pytest.warns(FutureWarning, match='"MST" solution method is deprecated') as record:
        InterpolatedRadialTeukolsky(-2, 2, 2, 0.5, 0.1, 3., 10., method="MST")
    assert record[0].filename == __file__

def test_hypergeo_2F1_large_parameter_series():
    # For large a and b, every stability test in hypergeo_2F1 rejected the convergent
    # direct series (the term ratio sampled at n = 20 still exceeds 1), and the fallback
    # returned 0 with a machine-epsilon accuracy. Reference from the direct series
    # summed with 120-digit decimals.
    assert np.isclose(pybhpt.radial.hypergeo_2F1(57, 59, 113, 0.5), 171318209.16249038638707, rtol=1e-13, atol=0)

# Static (omega = 0) Up solutions for a = 0, s = -2, m = 0 at r = 4, from the closed form
# (r - 2)^2 r^(-l-1) 2F1(l + 1, l + 3; 2l + 2; 2/r) and its analytic derivative, summed with
# 120-digit decimals. The derivative calls 2F1(l + 2, l + 4; 2l + 3; 1/2), which returned 0
# for l >= 51 and made dR/dr wrong by ~30%. That broke the m = 0 Hertz modes, and with them
# the even-l redshift modes, for circular orbits with p < 6 at l >~ 50.
test_data_static_up = [
    (50, 1.65938292965792907e-23, -2.86966271570336858e-22),
    (55, 7.89323369534927442e-26, -1.50454334051041780e-24),
]

@pytest.mark.parametrize("l, R_ref, Rp_ref", test_data_static_up)
def test_radial_teukolsky_static_up_high_l(l, R_ref, Rp_ref):
    Rt = RadialTeukolsky(-2, l, 0, 0., 0., np.array([4.]))
    Rt.solve()
    assert np.isclose(Rt.radialsolutions('Up')[0], R_ref, rtol=1e-12, atol=0)
    assert np.isclose(Rt.radialderivatives('Up')[0], Rp_ref, rtol=1e-12, atol=0)
