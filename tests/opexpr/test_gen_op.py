import wickd as w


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
