import wickd as w
import pytest


def test_orbital_space():
    w.reset_space()
    w.add_space("c", "fermion", "occupied", ["m", "n"])
    w.add_space("a", "fermion", "general", ["u", "v", "w", "x", "y", "z"])
    w.add_space("v", "fermion", "unoccupied", ["e", "f"])
    assert w.num_spaces() == 3
    osi = w.osi()
    osi_dict = w.osi().to_dict()
    assert set(osi_dict.keys()) == set(["c", "a", "v"])
    assert set(osi_dict["c"]) == set(["m", "n"])
    assert set(osi_dict["a"]) == set(["u", "v", "w", "x", "y", "z"])
    assert set(osi_dict["v"]) == set(["e", "f"])


def test_orbital_space_exceptions():
    w.reset_space()
    w.add_space("c", "fermion", "occupied", ["m", "n"])
    with pytest.raises(Exception):
        w.add_space("c", "fermion", "occupied", ["m", "n"])
    with pytest.raises(Exception):
        w.add_space("v", "fermion", "occupied", ["m", "n"])


def test_orbital_space_limit():
    w.reset_space()
    for n, label in enumerate("abcdefgh"):
        w.add_space(label, "fermion", "general", [f"p{n}"])

    with pytest.raises(RuntimeError, match="at most 8 orbital spaces"):
        w.add_space("i", "fermion", "general", ["p8"])

    assert w.num_spaces() == 8


def test_add_space_failure():
    """A space that cannot be added does not modify the other spaces"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j"])
    for args in [
        ("v", "fermion", "unoccupied", ["a", "i"]),
        ("v", "fermion", "unoccupied", ["a", "a"]),
        ("v", "fermion", "unoccupied", ["a"], ["x"]),
        ("v", "boson", "occupied", ["a"]),
    ]:
        with pytest.raises(RuntimeError):
            w.add_space(*args)
        assert w.num_spaces() == 1
        with pytest.raises(RuntimeError, match="Could not find label"):
            w.op("t", ["v+ o"])

    w.add_space("v", "fermion", "unoccupied", ["a", "b"])
    assert str(w.op("t", ["v+ o"])) == "+ t { v+ o }"


def test_undefined_space():
    """Using a space that does not exist raises an exception"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b"])

    for space in [-1, 2, 1000000]:
        with pytest.raises(IndexError):
            w.osi().label(space)
        with pytest.raises(IndexError):
            w.osi().indices(space)
        with pytest.raises(IndexError):
            str(w.Index(space, 0))
        with pytest.raises(IndexError):
            w.Operator("t", [0, 1], [1, 0]).cre(space)
    with pytest.raises(RuntimeError):
        w.Operator("t", [1], [0, 1])


def test_reset_space():
    """Objects that use spaces that were removed cannot be used"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b"])
    expr = w.expression("t^{o0}_{v0} a+(v0) a-(o0)")
    operators = w.expression("a+(v0) a-(o0)")
    tensor = w.tensor("t^{o0}_{v0}", w.sym.anti)

    w.reset_space()
    for function in [
        expr.__str__,
        expr.latex,
        expr.canonicalize,
        operators.canonicalize,
        lambda: expr.to_manybody_equation("r"),
        tensor.signature,
        tensor.symmetry_factor,
    ]:
        with pytest.raises(IndexError, match="reset_space"):
            function()

    w.add_space("o", "fermion", "occupied", ["i", "j"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b"])
    assert str(expr) == "t^{o0}_{v0} a+(v0) a-(o0)"
