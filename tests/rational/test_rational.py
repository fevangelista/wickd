import wickd as w
import pytest


def test_rational():
    """Test the rational number class"""
    import math

    assert w.make_rational("1/2") == w.rational(1, 2)
    assert w.make_rational("+1/2") == w.rational(1, 2)
    assert w.make_rational("+") == w.rational(1, 1)
    assert w.make_rational("") == w.rational(1, 1)
    assert w.make_rational("-") == w.rational(-1, 1)

    assert w.rational(1, 2) + w.rational(1, 2) == w.rational(1, 1)
    assert w.rational(3, 5) - w.rational(1, 2) == w.rational(1, 10)
    assert w.rational(3, 5) * w.rational(1, 2) == w.rational(3, 10)
    assert w.rational(3, 5) / w.rational(1, 2) == w.rational(6, 5)

    assert repr(w.make_rational("1/2")) == "rational(1,2)"
    assert repr(w.make_rational("-12")) == "rational(-12,1)"
    assert repr(w.make_rational("12")) == "rational(12,1)"
    assert repr(w.make_rational("-1/2")) == "rational(-1,2)"
    assert repr(w.make_rational("-0/2")) == "rational(0,1)"
    assert w.make_rational("10/1").str(False) == "10"
    assert w.rational(-1, -1) == w.rational(1, 1)
    assert w.rational(-12, -4) == w.rational(3, 1)
    assert w.rational(4, 24) == w.rational(1, 6)
    # test to_double
    assert math.isclose(float(w.rational(1, 6)), 0.1666666667)
    assert w.rational(1, 1).latex(True) == "+"
    assert w.rational(-1, 1).latex(True) == "-"
    assert w.rational(3, 1).latex(True) == "3"

    # test failure to convert
    with pytest.raises(Exception):
        w.make_rational("1a/1")
    with pytest.raises(Exception):
        w.make_rational("1/1/1")
    with pytest.raises(Exception):
        w.make_rational("/")
    with pytest.raises(Exception):
        w.make_rational("+/2")
    with pytest.raises(Exception):
        assert w.make_rational("-/2")


def test_rational_new_operators():
    """Test __ne__ and __neg__ added to the Python API"""
    assert w.rational(1, 2) != w.rational(1, 3)
    assert not (w.rational(1, 2) != w.rational(1, 2))

    neg = -w.rational(3, 4)
    assert neg == w.rational(-3, 4)
    assert -neg == w.rational(3, 4)
    assert -w.rational(0, 1) == w.rational(0, 1)


def test_rational_division():
    """The denominator is always positive, and cannot be zero"""
    assert w.rational(1) / w.rational(-2) == w.rational(-1, 2)
    assert repr(w.rational(-3) / w.rational(-6)) == "rational(1,2)"

    with pytest.raises(RuntimeError, match="division by zero"):
        w.rational(1) / w.rational(0)
    with pytest.raises(RuntimeError, match="division by zero"):
        w.rational(1, 0)
    with pytest.raises(RuntimeError, match="division by zero"):
        w.make_rational("1/0")


def test_rational_large_integers():
    """Results that are too large are never silently wrong"""
    n = 2**31 - 1
    r = w.rational(1, n)
    assert repr(r * r) == f"rational(1,{n**2})"
    # common factors are cancelled before multiplying
    assert (r * r) * w.make_rational(str(n**2)) == w.rational(1)
    assert r * r + r * r - r * r == r * r

    # numbers with more than 32 bits, up to the largest one with 64 bits
    for m in [2**31, 1 - 2**63, 2**63 - 1]:
        assert w.rational(m).numerator() == m
        assert w.rational(1, abs(m)).denominator() == abs(m)

    if w.use_boost_1024_int():
        assert repr(r * r * r) == f"rational(1,{n**3})"
        assert (r * r * r).denominator() == n**3
        assert w.make_rational(str(n**3)) == n**3
        assert w.make_rational("007") == w.rational(7)
    else:
        with pytest.raises(OverflowError):
            r * r * r
        with pytest.raises(OverflowError):
            r * r + w.rational(1, 2**31 - 2)
        with pytest.raises(OverflowError):
            w.make_rational("99999999999999999999")
        # the opposite of this number does not fit in 64 bits
        with pytest.raises(OverflowError):
            w.rational(-(2**63))


def test_rational_comparison():
    assert w.rational(4, 2) == 2
    assert not w.rational(4, 2) != 2
    assert w.rational(1, 2) != 1
    assert w.rational(1) != None
    assert w.rational(1) != "1"
    # equal numbers have the same hash
    assert len({w.rational(1, 2), w.rational(2, 4), w.rational(3), 3}) == 2


def test_rational_output():
    # the sign is shown if this is not the first term
    assert w.rational(2).latex(True) == "2"
    assert w.rational(2).latex(False) == "+2"
    assert w.rational(-2).latex(False) == "-2"
    assert w.rational(3, 2).latex(False) == "+\\frac{3}{2}"
    assert w.rational(2).str() == "2"


def test_rational_in_expression():
    """The terms after the first one always have a sign"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b"])
    expr = w.string_to_expr("2 f^{o0}_{v0}\n3 t^{o0}_{v0}")
    assert expr.latex(" ") == "2 {f}^{i}_{a} +3 {t}^{i}_{a}"
    with pytest.raises(RuntimeError, match="division by zero"):
        w.expression("1/0 t^{v0}_{o0}")
