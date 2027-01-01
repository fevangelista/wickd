import platform
import subprocess
import sys

import pytest

import wickd as w

SETUP = """
import wickd as w

w.reset_space()
w.add_space("g", "fermion", "general", [f"g{i}" for i in range(40)])


def nbody(label, n):
    return w.op(label, [" ".join(["g+"] * n + ["g"] * n)])


def contract(expr, rank, single_threaded=False):
    wt = w.WickTheorem()
    wt.set_max_cumulant(3)
    wt.set_single_threaded(single_threaded)
    return wt.contract(w.rational(1), expr, 2 * rank, 2 * rank)
"""

# A crash in the extension kills the interpreter, so these run in subprocesses.

# The race was on the first use of a WickTheorem object, so create many of them.
STRESS = (
    SETUP
    + """
expr = w.commutator(nbody("A", 1), nbody("B", 1))
ref = contract(expr, 1, single_threaded=True)
for _ in range(8000):
    assert contract(expr, 1) == ref
"""
)

# Leave too little address space for the stack of a new thread, so that creating
# one fails with EAGAIN ("Resource temporarily unavailable"). The stack size of
# new threads is read from RLIMIT_STACK when the process starts.
STACK_SIZE = 64 * 1024 * 1024
NO_THREADS = (
    SETUP
    + """
import resource
import threading

expr = w.commutator(nbody("A", 2), nbody("B", 2))
ref = contract(expr, 2, single_threaded=True)

with open("/proc/self/statm") as f:
    size = int(f.read().split()[0]) * resource.getpagesize()
limit = size + 16 * 1024 * 1024
resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

try:
    threading.Thread(target=print).start()
except RuntimeError:
    pass
else:
    raise SystemExit("the limit did not prevent the creation of threads")

assert contract(expr, 2) == ref
"""
)


def start(code, **kwargs):
    return subprocess.Popen(
        [sys.executable, "-c", code], stderr=subprocess.PIPE, text=True, **kwargs
    )


def test_threads_stress():
    """Contract with many new WickTheorem objects in concurrent processes"""
    processes = [start(STRESS) for _ in range(4)]
    results = [(p.communicate()[1], p.returncode) for p in processes]
    assert results == [("", 0)] * len(processes)


@pytest.mark.skipif(
    platform.libc_ver()[0] != "glibc" or platform.python_implementation() != "CPython",
    reason="relies on /proc, and on glibc for the stack size of new threads",
)
def test_threads_cannot_be_created():
    """Contract when the system refuses to create threads"""
    import resource

    _, hard = resource.getrlimit(resource.RLIMIT_STACK)
    if hard != resource.RLIM_INFINITY and hard < STACK_SIZE:
        pytest.skip("cannot raise the stack limit")

    def set_stack_size():
        resource.setrlimit(resource.RLIMIT_STACK, (STACK_SIZE, hard))

    process = start(NO_THREADS, preexec_fn=set_stack_size)
    stderr = process.communicate()[1]
    assert (stderr, process.returncode) == ("", 0)


def test_threads_match_single_threaded():
    """Test that the threaded and single-threaded results are identical"""
    w.reset_space()
    w.add_space("o", "fermion", "occupied", ["i", "j", "k", "l", "m", "n"])
    w.add_space("v", "fermion", "unoccupied", ["a", "b", "c", "d", "e", "f"])
    w.add_space("a", "fermion", "general", ["u", "v", "w", "x", "y", "z"])
    V = w.utils.gen_op("v", 2, "oav", "oav")
    T = w.op("t", ["v+ v+ o o", "a+ v+ o a"])
    expr = w.commutator(V, T)

    results = []
    for single_threaded in (True, False):
        wt = w.WickTheorem()
        wt.set_single_threaded(single_threaded)
        results.append(wt.contract(w.rational(1), expr, 0, 4))
    assert results[0] == results[1]
