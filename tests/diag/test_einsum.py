import pytest
import wickd as w


def print_comparison(val, val2):
    print(f"Result: {val}")
    print(f"Test:   {val2}")


def initialize():
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l", "m", "n"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d", "e", "f"])


def test_energy():
    """CCSD energy"""
    initialize()
    T1 = w.op("T1", ["v+ o"])
    T2 = w.op("T2", ["v+ v+ o o"])
    F = w.op("f", ["o+ o", "o+ v", "v+ o", "v+ v"])
    V = w.op(
        "v",
        [
            "o+ o+ o o",
            "o+ o+ v o",
            "o+ o+ v v",
            "o+ v+ o o",
            "o+ v+ v o",
            "o+ v+ v v",
            "v+ v+ o o",
            "v+ v+ v o",
            "v+ v+ v v",
        ],
    )

    wt = w.WickTheorem()

    expr = wt.contract(w.rational(1), F @ T1, 0, 2)
    mbeq = expr.to_manybody_equation("R")

    assert len(mbeq["|"]) == 1
    comp = mbeq["|"][0].compile("einsum")
    print(comp)
    assert (
        comp
        == 'R += 1.000000000 * np.einsum("ia,ai->",T1["ov"],f["vo"],optimize="optimal")'
    )

    assert len(mbeq["o|v"]) == 2
    comp = mbeq["o|v"][1].compile("einsum")
    print(comp)
    assert (
        comp
        == 'Rov += 1.000000000 * np.einsum("ib,ba->ia",T1["ov"],f["vv"],optimize="optimal")'
    )

    comp = mbeq["o|v"][0].compile("einsum")
    print(comp)
    assert (
        comp
        == 'Rov += -1.000000000 * np.einsum("ja,ij->ia",T1["ov"],f["oo"],optimize="optimal")'
    )

    assert len(mbeq["o|o"]) == 1
    comp = mbeq["o|o"][0].compile("einsum")
    print(comp)
    assert (
        comp
        == 'Roo += 1.000000000 * np.einsum("ia,aj->ij",T1["ov"],f["vo"],optimize="optimal")'
    )

    assert len(mbeq["v|v"]) == 1
    comp = mbeq["v|v"][0].compile("einsum")
    print(comp)
    assert (
        comp
        == 'Rvv += -1.000000000 * np.einsum("ia,bi->ba",T1["ov"],f["vo"],optimize="optimal")'
    )

    expr = wt.contract(w.rational(1), V @ T2, 0, 2)
    mbeq = expr.to_manybody_equation("R")

    assert len(mbeq["|"]) == 1
    comp = mbeq["|"][0].compile("einsum")
    print(comp)
    assert (
        comp
        == 'R += 0.250000000 * np.einsum("ijab,abij->",T2["oovv"],v["vvoo"],optimize="optimal")'
    )


def test_einsum_factor():
    """The factors are not rounded"""
    initialize()
    for n in [36, 3628800]:
        expr = w.expression(f"1/{n} f^{{o0}}_{{v0}} t^{{v0}}_{{o0}}")
        (eq,) = expr.to_manybody_equation("E")["|"]
        for code in [eq.compile("einsum"), w.compile_einsum(eq)]:
            assert repr(1 / n) in code


def test_compile_einsum():
    """Equations with and without indices on the left-hand side"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b"])
    wt = w.WickTheorem()
    eqs = wt.contract(w.op("f", ["o+ v", "v+ v"]) @ w.op("t", ["v+ o"]), 0, 2)
    eqs = eqs.to_manybody_equation("r")
    assert (
        w.compile_einsum(eqs["|"][0])
        == """r += +1.00000000 * np.einsum('ai,ia->', f["vo"],t["ov"],optimize='optimal')"""
    )
    assert (
        w.compile_einsum(eqs["o|v"][0])
        == """rov += +1.00000000 * np.einsum('ab,ia->ib', f["vv"],t["ov"],optimize='optimal')"""
    )


def test_compile_einsum_letters():
    """Indices are single letters, even if the labels are longer or missing"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "o1"])
    w.add_space("v", "fermion", "unoccupied", ["ab", "c"])
    (eq,) = w.expression("v^{o0,o1}_{v0,v1} t^{v0,v1}_{o0,o1}").to_manybody_equation(
        "E"
    )["|"]
    # i and c are labels, and a and b are the first letters that are not labels
    assert "np.einsum('iacb,cbia->'" in w.compile_einsum(eq)

    upper, lower = [",".join(f"{s}{n}" for n in range(27)) for s in "ov"]
    (eq,) = w.expression(f"t^{{{upper}}}_{{{lower}}}").to_manybody_equation("E")["|"]
    with pytest.raises(ValueError, match="52"):
        w.compile_einsum(eq)
    with pytest.raises(RuntimeError, match="52"):
        eq.compile("einsum")


def test_equation_latex():
    initialize()
    expr = w.expression("-1/2 f^{v1}_{v0} t^{o0}_{v1} a+(v0) a-(o0)")
    (eq,) = expr.to_manybody_equation("r")["o|v"]
    assert eq.latex() == r"{r}^{i}_{a} += -\frac{1}{2} {f}^{b}_{a} {t}^{i}_{b}"
    (eq,) = (expr * w.rational(-2)).to_manybody_equation("r")["o|v"]
    assert eq.latex() == r"{r}^{i}_{a} += {f}^{b}_{a} {t}^{i}_{b}"


def test_compile_errors():
    """Equations that cannot be compiled raise an exception"""
    initialize()
    ((term, _),) = w.expression("t^{o0}_{v0} a+(v0) a-(o0)")
    with pytest.raises(RuntimeError, match="second quantized"):
        w.Equation(w.SymbolicTerm(), term, w.rational(1)).compile("einsum")
    # einsum is the only format
    (eq,) = w.expression("t^{o0}_{v0} a+(v0) a-(o0)").to_manybody_equation("r")["o|v"]
    with pytest.raises(RuntimeError, match="not valid"):
        eq.compile("ambit")
