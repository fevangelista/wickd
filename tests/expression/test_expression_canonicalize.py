import pytest
import wickd as w


@pytest.fixture(autouse=True)
def spaces():
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d"])


def canonicalize(text):
    return str(w.expression(text).canonicalize())


def test_canonicalize_plain_product():
    """Operators are not swapped if this generates a contraction"""
    # a-(o0) a+(o0) = 1 - a+(o0) a-(o0)
    assert canonicalize("a-(o0) a+(o0)") == "a-(o0) a+(o0)"
    assert canonicalize("T^{o1}_{o0} a-(o0) a+(o1)") == "T^{o1}_{o0} a-(o0) a+(o1)"
    # operators that act on different spaces anticommute
    assert canonicalize("a-(o0) a+(v0)") == "-a+(v0) a-(o0)"
    # the operators of a normal ordered product always anticommute
    assert canonicalize("{ a-(o0) a+(o1) }") == "-{ a+(o1) a-(o0) }"


def test_canonicalize_free_indices():
    """The index of an operator that is not on a tensor does not change, and is
    not assigned to other operators"""
    assert canonicalize("T^{o1}_{} a+(o1) a-(o0)") == "T^{o1}_{} a+(o1) a-(o0)"
    assert canonicalize("T^{o3}_{} a+(o3) a-(o0)") == "T^{o1}_{} a+(o1) a-(o0)"
    assert canonicalize("T^{o3}_{} a+(o3) a-(o5)") == "T^{o0}_{} a+(o0) a-(o5)"
    # indices that are only on tensors are also different from the free indices
    assert canonicalize("T^{o3}_{o3} a-(o1)") == "T^{o2}_{o2} a-(o1)"
