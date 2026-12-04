"""Necessary conditions of Maillard--Garel type (src/project/necessary_conditions.py)."""
import pytest
import sympy as sp

from project import necessary_conditions as nc


def test_gauges():
    assert nc.check_q_only()
    assert nc.check_inversion_and_corner_gauges()
    assert nc.check_conjugation_through_inversion()


def test_invariants_of_n2_and_n3():
    assert nc.check_invariant(2, nc.delta1)
    assert nc.check_invariant(3, nc.delta2)
    # the comparison is not vacuous: the invariants of N = 2 and N = 3 are not exchanged
    assert not nc.check_invariant(2, nc.delta2)
    assert not nc.check_invariant(3, nc.delta1)


def test_no_gcd_invariant_at_n4():
    assert not nc.entry_gcd(nc.symmetric_commutator_entries(4)).free_symbols


def test_general_gauge():
    assert nc.check_t2_structure()
    assert nc.check_conjugation_on_invariants()
    assert nc.check_general_gauge(2, nc.delta1)
    assert nc.check_general_gauge(3, nc.delta2)
    assert not nc.check_general_gauge(2, nc.delta2)


def test_inversions_in_the_symmetric_gauge():
    assert nc.check_symmetric_inversion("bc")
    assert nc.check_symmetric_inversion("ad")
    assert nc.check_rho_of_inversions()


def test_stability_and_baxter_surface():
    assert nc.check_stability()
    assert nc.check_F_from_invariants()
    assert nc.check_hard_squares()


def test_companion_in_the_symmetric_gauge():
    assert nc.companion_basis(1, "bc", (2,)) == [1]
    assert nc.companion_basis(1, "ad", (2,)) == [1]
    assert nc.check_trivial_companion()
    # without the inversion, N = 2 and 3 leave a curve of companions
    Wp = nc.companion(1)
    eqs = nc.numerators(nc.commutator(nc.HS, Wp, 2)) + nc.numerators(nc.commutator(nc.HS, Wp, 3))
    assert nc.saturated(eqs, [nc.q, nc.sp_, nc.Xp, nc.Yp], [nc.sp_, nc.Xp, nc.Yp, nc.q]) != [1]


def test_general_gauge_reduction():
    assert nc.check_hard_squares_gauge_reduction()
    assert nc.check_companion_reduction()
    assert nc.check_sign_conjugation()
    # both signs eps = +-1 occur: w5 - w1 is not forced
    w = nc.W
    basis = nc.saturated([w[1] * w[2] - w[3] * w[5], w[2] * w[5] - w[1] * w[3]], [w[1], w[2], w[3], w[5]],
                         [w[5], w[3], w[1], w[2]])
    assert sp.groebner(basis, w[5], w[3], w[1], w[2], order="lex").reduce(w[5] - w[1])[1] != 0


def test_minus_branch_with_n2():
    assert nc.check_minus_branch_n2()
    assert nc.minus_branch_witness(2)
    assert nc.companion_basis(-1, "bc", (2,), (4,)) == [1]
    assert nc.companion_basis(-1, "ad", (2,), (4,)) == [1]


@pytest.mark.slow
def test_minus_branch_with_n2_and_n3():
    assert nc.same_ideal(nc.companion_basis(-1, "bc", (2, 3)), nc.MINUS_I1_N23, [nc.sp_, nc.Xp, nc.Yp, nc.q])
    assert nc.same_ideal(nc.companion_basis(-1, "ad", (2, 3)), nc.MINUS_I2_N23, [nc.sp_, nc.Xp, nc.Yp, nc.q])


def test_baxter_family():
    assert nc.check_family_points()
    assert nc.check_lemma_in_family(range(2, 6))
    assert nc.check_lemma_depends_on_representative()


def test_family_check_is_not_vacuous():
    """A point off F = 0 with the same Delta_1 commutes at N = 2 but not at N = 3."""
    q0, X0, Y0 = nc.parse_point(nc.BAXTER_FAMILIES["4/15"][0])
    q1, X1 = sp.Rational(2), sp.Rational(3)
    Y1 = sp.solve(nc.delta1(q1, X1, nc.Y) - nc.delta1(q0, X0, Y0), nc.Y)[0]
    assert nc.baxter_F(q1 ** 2, X1, Y1) != 0
    left, right = nc.rational_face(q0, X0, Y0), nc.rational_face(q1, X1, Y1)
    assert all(sp.expand(e) == 0 for e in nc.commutator(left, right, 2))
    assert any(sp.expand(e) != 0 for e in nc.commutator(left, right, 3))


def test_level_set():
    assert nc.check_level_set()
    assert nc.check_level_set_size(4, with_mirror=True)


@pytest.mark.slow
def test_level_set_n5():
    assert nc.check_level_set_size(5, with_mirror=False)


@pytest.mark.slow
def test_module_runs_clean():
    assert nc.main() == 0
