"""Bookkeeping: every program ends with one line RESULT PASS or RESULT FAIL; exit code 0 only if every check passed and every control was detected.
Numbers that are quoted in the paper are printed in lines RESULT value."""
import sys
class Report:
    def __init__(s): s.bad = []; s.n = 0; s.k = 0
    def check(s, name, ok):
        s.n += 1; print('  check   %-62s %s' % (name, 'ok' if ok else 'FAILED'), flush=True)
        if not ok: s.bad.append(name)
    def control(s, name, detected):
        """a wrong variant of the computation; it has to be recognised as wrong"""
        s.k += 1; print('  control %-62s %s' % (name, 'detected' if detected else 'NOT DETECTED'), flush=True)
        if not detected: s.bad.append('control: '+name)
    def value(s, name, text): print('RESULT value  %s = %s' % (name, text), flush=True)
    def end(s):
        ok = not s.bad and s.n > 0 and s.k > 0
        print('RESULT', 'PASS' if ok else 'FAIL', '%d checks, %d controls' % (s.n, s.k), '' if ok else 'failed: '+'; '.join(s.bad), flush=True); sys.exit(0 if ok else 1)
