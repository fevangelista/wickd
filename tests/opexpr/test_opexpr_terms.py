import wickd as w


def initialize():
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l", "m", "n"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d", "e", "f"])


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
