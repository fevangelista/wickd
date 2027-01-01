import pytest
import wickd as w


@pytest.fixture(autouse=True)
def spaces():
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d"])
    w.add_space("p", "boson", "unoccupied", ["x", "y"])


@pytest.mark.parametrize(
    "text, result",
    [
        # factors
        ("t^{v0}_{o0}", "t^{v0}_{o0}"),
        ("+t^{v0}_{o0}", "t^{v0}_{o0}"),
        ("- 1/2 t^{v0}_{o0}", "-1/2 t^{v0}_{o0}"),
        ("  +  3   t^{v0}_{o0}  ", "3 t^{v0}_{o0}"),
        ("2t^{v0}_{o0}", "2 t^{v0}_{o0}"),
        ("2 * t^{v0}_{o0}", "2 t^{v0}_{o0}"),
        ("0 t^{v0}_{o0}", ""),
        ("-7/3", "-7/3"),
        # white space is allowed anywhere except inside a name
        ("t^{v0, v1}_{ o0 ,o1 }", "t^{v0,v1}_{o0,o1}"),
        ("t^{v_0}_{}\n  a+(o_0)a-(v_0)", "t^{v0}_{} a+(o0) a-(v0)"),
        # labels
        ("E_0^{}_{} T_2a^{v0}_{o0}", "E_0^{}_{} T_2a^{v0}_{o0}"),
        # normal ordered operators
        ("1/2 {a+(v0)a-(o0)}", "1/2 { a+(v0) a-(o0) }"),
        ("{ b+(p0) b-(p1) } t^{p1}_{p0}", "t^{p1}_{p0} { b+(p0) b-(p1) }"),
        # no terms
        ("", ""),
        (" \n\t ", ""),
    ],
)
def test_parse_term(text, result):
    assert str(w.expression(text)) == result


def test_parse_normal_ordered():
    """The braces set the normal_ordered flag for fermions and bosons"""
    for text in ["{ a+(v0) a-(o0) }", "{ b+(p0) b-(p1) }"]:
        ((term, _),) = w.expression(text)
        assert term.normal_ordered()


def test_parse_sum():
    """A sign starts a new term"""
    expr = w.expression("f^{v0}_{o0} - 1/2 t^{v0}_{o0} a-(v0)-a+(v0) + 1")
    terms = ["f^{v0}_{o0}", "-1/2 t^{v0}_{o0} a-(v0)", "-a+(v0)", "1"]
    assert len(expr) == 4
    assert expr == w.string_to_expr("\n".join(terms))
    # the text representation of an expression can be converted back
    assert w.expression(str(expr)) == expr


@pytest.mark.parametrize(
    "text",
    [
        "hello",
        "0.5 t^{v0}_{o0}",
        "1/2 1/2 t^{v0}_{o0}",
        "1/0 t^{v0}_{o0}",
        "f^{v0}_{o0} 2 t^{v0}_{o0}",
        "t^{v0}_{o0} -",
        "- - t^{v0}_{o0}",
        "t{v0}_{o0}",
        "t^{v0}_{o0}[Q]",
        't^{v0}_{o0}"',
        "T'^{v0}_{o0}",
        "t^{v0}_{x0}",
        "a+(v0",
        "{ a+(v0) a-(o0)",
        "a+(v0) a-(o0) }",
        "{ a+(v0) } a-(o0)",
        "{ t^{v0}_{o0} a+(v0) }",
        "{ }",
    ],
)
def test_parse_errors(text):
    """Text that cannot be converted is not ignored"""
    with pytest.raises(RuntimeError):
        w.expression(text)


def test_string_to_expr_indented():
    """Lines that contain only white space are not terms"""
    expr = w.string_to_expr(
        """
        t^{v0}_{o0}

        -1/2 f^{v0}_{o0}
        """
    )
    assert str(expr) == "-1/2 f^{v0}_{o0}\n+t^{v0}_{o0}"


def test_contraction_roundtrip():
    """The result of a contraction can be converted to text and back"""
    wt = w.WickTheorem()
    expr = wt.contract(w.op("E_0", [""]) @ w.op("T_1", ["v+ o"]), 2, 2)
    assert str(expr) == "E_0^{}_{} T_1^{o0}_{v0} a+(v0) a-(o0)"
    assert w.string_to_expr(str(expr)) == expr
