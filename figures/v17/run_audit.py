#!/usr/bin/env python3
"""Run a figure script with its save() wrapped so that every figure is audited for layout collisions."""
import importlib.util, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layout_audit

script, outfile = sys.argv[1], sys.argv[2]
args = sys.argv[3:]
spec = importlib.util.spec_from_file_location('figmod', script)
mod = importlib.util.module_from_spec(spec)
sys.argv = [script] + args
spec.loader.exec_module(mod)
orig = mod.save
report = []
ALLOW = {}
def save(fig, out, name):
    orig(fig, out, name)                  # draws, fixes sizes, checks A1, writes the files
    probs, acc = layout_audit.audit(fig, ALLOW.get(name, ()))
    report.append((name, probs, acc))
mod.save = save
try:
    rc = mod.main()
finally:
    with open(outfile, 'w') as f:
        for name, probs, acc in report:
            f.write(f'== {name}: {len(probs)} problems\n')
            for p in probs:
                f.write('   ' + p + '\n')
            for p in acc:
                f.write('   (accepted) ' + p + '\n')
print('exit', rc)

sys.exit(rc)
