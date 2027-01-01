import pytest
import wickd as w


def test_opexpr1():
    """Test the definition of an operator expression"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l", "m", "n"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d", "e", "f"])

    T1 = w.op("t", ["v+ o"])
    T2 = w.op("t", ["v+ v+ o o"])
    T3 = T1 + T2
    T = w.op("t", ["v+ o", "v+ v+ o o"])
    assert T == T3


def test_opexpr2():
    """Test the canonicalization of an operator expression"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l", "m", "n"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d", "e", "f"])

    A = w.op("a", ["v+ v"])
    B = w.op("b", ["o+ o"])
    C = w.op("c", ["o+ o"])

    prod = C @ B @ A
    assert str(prod) == "+ c { o+ o } b { o+ o } a { v+ v }"
    # if we canonicalize, we get a different ordering but preserve
    # the order of operators that do not commute
    prod.canonicalize()
    assert str(prod) == "+ a { v+ v } c { o+ o } b { o+ o }"


def test_opexpr3():
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l", "m", "n"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d", "e", "f"])

    op1 = w.op("a", ["v+ o+ o v", "o+ v+ v o"], unique=True)
    op2 = w.op("a", ["v+ o+ v o"])
    assert op1 == op2


def initialize():
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l", "m", "n"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d", "e", "f"])


def test_op_strings():
    """op and operator_expr read the components in the same way"""
    initialize()
    for text in ["v+ o", "v+,o", " v^ o ", "v+o"]:
        assert str(w.op("t", [text])) == "+ t { v+ o }"
        expr = w.operator_expr("t", [text], False)
        assert str(expr) == "t^{o0}_{v0} a+(v0) a-(o0)"
    assert str(w.operator_expr("E", [""], False)) == "E^{}_{}"

    for text in ["v + o", "v+ 3 o", "v++ o", "v+ x", "v+ * o"]:
        with pytest.raises(RuntimeError):
            w.op("t", [text])
        with pytest.raises(RuntimeError):
            w.operator_expr("t", [text], False)


def test_operator_expr_coefficient():
    initialize()
    expr = w.operator_expr(
        "t", ["v+ o", "v+ v+ o o"], True, coefficient=w.rational(-1, 4)
    )
    assert len(expr) == 2
    assert all(c == w.rational(-1, 4) for _, c in expr)


def test_gen_op_diagonal():
    """Diagonal components have the same creation and annihilation spaces"""
    w.reset_space()
    w.add_space("c", "fermion", "occupied", ["m", "n"])
    w.add_space("a", "fermion", "general", ["u", "v"])
    w.add_space("b", "fermion", "general", ["x", "y"])
    w.add_space("v", "fermion", "unoccupied", ["e", "f"])

    all_components = w.gen_op("t", 2, "abv", "cab")
    diagonal = w.op("t", ["a+ a+ a a", "a+ b+ b a", "b+ b+ b b"])
    components = w.gen_op("t", 2, "abv", "cab", diagonal=False)
    assert components == all_components - diagonal


def test_opexpr_terms():
    initialize()
    T = w.op("t", ["v+ o", "v+ v+ o o"])
    terms = T.terms()
    assert len(terms) == 2
    # the products can be contracted one at a time
    wt = w.WickTheorem()
    F = w.op("f", ["o+ v"])
    total = w.Expression()
    for product, coefficient in (F @ T).terms():
        total = total + wt.contract(coefficient, product, 0, 4)
    assert total == wt.contract(F @ T, 0, 4)


def test_opexpr_zero():
    """Terms that are equal to zero are not stored"""
    initialize()
    T = w.op("t", ["v+ o", "v+ v+ o o", "v+ v+ v+ o o o"])
    assert len(w.rational(0) * T) == 0

    expr = w.expression("t^{o0}_{v0}")
    assert expr * w.rational(0) == w.Expression()

    T.add2(T, w.rational(1))
    assert T == w.rational(2) * w.op("t", ["v+ o", "v+ v+ o o", "v+ v+ v+ o o o"])
    T.add2(T, w.rational(-1))
    assert len(T) == 0
