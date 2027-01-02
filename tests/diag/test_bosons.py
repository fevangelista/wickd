from math import prod

import pytest
import wickd as w


def commutator(A, B):
    return w.WickTheorem().contract(w.commutator(A, B), 0, 4)


def test_boson_commutators():
    """Bosons commute with each other, unless they are contracted, and commute
    with fermions"""
    w.reset_space()
    w.add_space("v", "fermion", "unoccupied", ["a", "b"])
    w.add_space("p", "boson", "unoccupied", ["x", "y"])
    empty = w.Expression()

    assert commutator(w.op("A", ["p+"]), w.op("B", ["p+"])) == empty
    assert commutator(w.op("A", ["p"]), w.op("B", ["p"])) == empty
    assert commutator(w.op("A", ["p"]), w.op("B", ["p+"])) == w.expression(
        "A^{p0}_{} B^{}_{p0}"
    )
    assert commutator(w.op("A", ["p+"]), w.op("B", ["v+"])) == empty
    assert commutator(w.op("A", ["p+"]), w.op("B", ["v"])) == empty
    # fermions anticommute
    assert commutator(w.op("A", ["v+"]), w.op("B", ["v+"])) == w.expression(
        "2 A^{}_{v0} B^{}_{v1} a+(v0) a+(v1)"
    )


@pytest.mark.parametrize("n", range(4))
def test_boson_general_space(n):
    """Expectation values for one orbital that contains n bosons"""
    w.reset_space()
    w.add_space("q", "boson", "general", ["x", "y", "z"])

    # the tensors of a space with one orbital are numbers
    values = {
        "gamma1": n,
        "eta1": n + 1,
        # <b+ b+ b b> = n (n - 1) = 2 gamma1^2 + lambda2
        "lambda2": n * (n - 1) - 2 * n**2,
    }

    def expectation_value(*components):
        product = w.op("A", [components[0]])
        for component in components[1:]:
            product = product @ w.op("A", [component])
        expr = w.WickTheorem().contract(product, 0, 0)
        return sum(
            float(c) * prod(values.get(t.label(), 1) for t in term.tensors())
            for term, c in expr
        )

    assert expectation_value("q", "q+") == n + 1
    assert expectation_value("q+", "q") == n
    assert expectation_value("q", "q", "q+", "q+") == (n + 1) * (n + 2)
    assert expectation_value("q+", "q+", "q", "q") == n * (n - 1)
    assert expectation_value("q", "q+", "q", "q+") == (n + 1) ** 2
    # op() divides an operator like b+ b+ by two
    assert expectation_value("q", "q", "q+ q+") == (n + 1) * (n + 2) / 2
    assert expectation_value("q+ q+", "q q") == n * (n - 1) / 4
    # {b+ b} = b+ b - n, which is zero for this state
    assert expectation_value("q+ q", "q+ q") == 0


def canonicalize(text):
    return str(w.expression(text).canonicalize())


def test_canonicalize_bosons():
    """Only the permutations of fermions change the sign"""
    w.reset_space()
    w.add_space("v", "fermion", "unoccupied", ["a", "b"])
    w.add_space("p", "boson", "unoccupied", ["x", "y"])
    assert canonicalize("b+(p1) b+(p0)") == "b+(p0) b+(p1)"
    assert canonicalize("a+(v1) a+(v0)") == "-a+(v0) a+(v1)"
    assert canonicalize("b+(p0) a+(v0)") == "a+(v0) b+(p0)"
    # the same is true for the indices of a tensor
    assert w.canonicalize_indices(w.indices("p1,p0"), False)[0] == w.rational(1)
    assert w.canonicalize_indices(w.indices("v1,v0"), False)[0] == w.rational(-1)
    assert w.canonicalize_indices(w.indices("p0,v1,v0"), False)[0] == w.rational(-1)


def test_latex_bosons():
    w.reset_space()
    w.add_space("v", "fermion", "unoccupied", ["a", "b"])
    w.add_space("p", "boson", "unoccupied", ["x", "y"])
    assert w.expression("b+(p0) b-(p1)").latex() == r"+ \hat{b}^{x}_{y}"
    assert w.expression("a+(v0) b-(p1)").latex() == r"+ \hat{a}^{a} \hat{b}_{y}"
