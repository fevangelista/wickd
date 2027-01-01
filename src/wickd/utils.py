import string

import wickd

__all__ = ["string_to_expr", "gen_op", "compile_einsum"]


def string_to_expr(s):
    """
    This function takes a string, splits it, and converts
    it into an Expression object
    """
    expr = wickd.Expression()
    expr.add_from_strings([l for l in s.split("\n")])
    return expr


def split(word):
    return [char for char in word]


def gen_op(label, rank, cre_spaces, ann_spaces, diagonal=True):
    """
    This function automates the creation of operators that span multiple spaces.

    For example, instead of specifying all the components of an operator via
    wickd.op('T',['a+ c','v+ c','v+ a'])
    one can directly specify the
    wickd.op('T',1,'av','ca')
    """
    import itertools

    cre_spaces = split(cre_spaces)
    ann_spaces = split(ann_spaces)

    osi = wickd.osi()
    m = {osi.label(n): n for n in range(osi.num_spaces())}

    c = [cre_spaces for n in range(rank)]
    a = [ann_spaces for n in range(rank)]
    terms = []
    for le in itertools.product(*c):
        is_le_sorted = all(m[le[i]] <= m[le[i + 1]] for i in range(len(le) - 1))
        if is_le_sorted:
            for re in itertools.product(*a):
                is_re_sorted = all(m[re[i]] >= m[re[i + 1]] for i in range(len(re) - 1))
                if is_re_sorted:
                    if not diagonal:
                        # re is sorted in the opposite order of le
                        if le != re[::-1]:
                            terms.append(
                                " ".join([s + "+" for s in le]) + " " + " ".join(re)
                            )
                    else:
                        terms.append(
                            " ".join([s + "+" for s in le]) + " " + " ".join(re)
                        )
    return wickd.op(label, terms, unique=False)


def compile_einsum(equation):
    """
    Compile an equation into a valid einsum expression.
    Turns a Wick&d equation (wickd._wickd.Equation) like H^{c0,a0}_{a1,a2} += 1/4 T2^{c0,a0}_{a3,a4} V^{a5,a6}_{a1,a2} eta1^{a4}_{a6} eta1^{a3}_{a5}
    into the einsum code string "Hcaaa += +0.25000000 * np.einsum('iuvw,xyzr,wy,vx->iuzr', T2["caaa"],V["aaaa"],eta1["aa"],eta1["aa"],optimize='optimal')"
    """
    osi = wickd.osi()
    index_labels = osi.to_dict()
    all_labels = sum(index_labels.values(), [])
    # einsum indices are single letters. Use the labels of the space of an index
    # first, and then the letters that are not labels of other spaces
    all_letters = list(string.ascii_letters)
    other_letters = [l for l in all_letters if l not in all_labels]
    letters = {}

    def get_letter(index):
        if index not in letters:
            labels = index_labels[osi.label(index.space())]
            used = letters.values()
            free = [
                l
                for l in labels + other_letters + all_letters
                if l in all_letters and l not in used
            ]
            if not free:
                raise ValueError("einsum supports at most 52 different indices")
            letters[index] = free[0]
        return letters[index]

    def get_letters(tensor):
        return "".join(get_letter(i) for i in tensor.upper() + tensor.lower())

    def get_spaces(tensor):
        return "".join(osi.label(i.space()) for i in tensor.upper() + tensor.lower())

    # use 8 decimals, or all the digits if these are not enough
    factor = float(equation.rhs_factor())
    factor_str = f"{factor:+.8f}"
    if float(factor_str) != factor:
        factor_str = f"{factor:+}"

    lhs = equation.lhs().tensors()[0]
    tensors = equation.rhs().tensors()

    rhs_letters = ",".join(get_letters(t) for t in tensors)
    lhs_letters = get_letters(lhs)
    operands = "".join(f'{t.label()}["{get_spaces(t)}"],' for t in tensors)

    return (
        f"{lhs.label()}{get_spaces(lhs)} += {factor_str} * "
        f"np.einsum('{rhs_letters}->{lhs_letters}', {operands}optimize='optimal')"
    )
