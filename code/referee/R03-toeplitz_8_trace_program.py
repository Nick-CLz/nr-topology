#!/usr/bin/env python3
"""R03-toeplitz, part 8: are the intervals of `code/check_proof.py shifts` literally the ones of my
re-implementation (part 5)?

The function shifts() of the program is executed unchanged under sys.settrace; the tracer only reads
the local variables `a` (left end, in units of 2^-24) and `steps` after every accepted interval.
The recorded end points are compared with those of cover_program_rule() of part 5.
Nothing is written; the program file is imported read-only (no byte code is written).

Usage:  python3 R03-toeplitz_8_trace_program.py [n ...]      (default: 5 12 20 29)
"""
import importlib.util
import io
import os
import sys
import contextlib

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


prog = load("check_proof_under_trace", os.path.join(HERE, os.pardir, "check_proof.py"))
mine = load("r03_part5", os.path.join(HERE, "R03-toeplitz_5_centered.py"))

ns = [int(x) for x in sys.argv[1:]] or [5, 12, 20, 29]
ok = True
for n in ns:
    rec = []

    def local_tracer(frame, event, arg):
        if event == "line":
            loc = frame.f_locals
            st = loc.get("steps")
            if st is not None and st == len(rec) + 1:
                rec.append(loc.get("a"))
        return local_tracer

    def global_tracer(frame, event, arg):
        if event == "call" and frame.f_code.co_name == "shifts":
            return local_tracer
        return None

    old_argv = sys.argv
    sys.argv = ["check_proof.py", "shifts", str(n)]
    buf = io.StringIO()
    sys.settrace(global_tracer)
    try:
        with contextlib.redirect_stdout(buf):
            prog.shifts()
    finally:
        sys.settrace(None)
        sys.argv = old_argv
    printed = [ln for ln in buf.getvalue().splitlines() if "numbers of intervals" in ln]
    ends = []
    s1, t1 = mine.cover_program_rule(n, ends)
    same = (rec == ends[1:])
    ok = ok and same and len(rec) == s1
    print("n = %2d: program: %d accepted intervals, last end point %s/2^24; part 5: %d intervals; end points identical: %s" % (
        n, len(rec), rec[-1] if rec else None, s1, same))
    if printed:
        print("        program output:", printed[0].strip())
print("RESULT:", "the covers are identical" if ok else "DIFFERENT COVERS")
sys.exit(0 if ok else 1)
