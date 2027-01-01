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
