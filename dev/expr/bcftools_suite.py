#!/usr/bin/env python3
"""Run the filter-expression cases of bcftools' own test suite through
mmvt and bcftools 1.25, and compare.

Takes every `test_vcf_query` and `test_vcf_view` case of test/test.pl
whose arguments have `-i`/`-e` (or `--include`/`--exclude`), `%N_PASS(` or
an expression function in the format, and runs it on the case's VCF and
on the BCF bcftools makes of it, through `bcftools query`/`view
--no-version` and `mmvt query`/`view --no-provenance`. A case is the same
when both succeed with the same stdout, or both fail. A case mmvt refuses
for an option other than the expression (its message says "not
supported", e.g. view -H) is counted apart, as is one mmvt refuses where
bcftools 1.25 reads memory it has not set (its message says "bcftools
1.25").

usage: bcftools_suite.py BCFTOOLS_SRC BCFTOOLS MMVT
  BCFTOOLS_SRC is the unpacked bcftools-1.25 release (test/test.pl and
  test/*.vcf are read there). Prints a line per case that differs, then
  "N cases, ..."; exit 1 if any differs. Writes only to $TMPDIR.
"""

import os
import re
import subprocess
import sys
import shutil
import tempfile

FUNCS = re.compile(r"%(N_PASS|SUM|MAX|MIN|AVG|MEAN|MEDIAN|STDEV|ABS|COUNT|STRLEN|BINOM|PHRED|SMPL_\w+|s(MAX|MIN|AVG|MEAN|MEDIAN|STDEV|SUM|COUNT))\(", re.I)
CASE = re.compile(r"run_test\(\\&test_vcf_(query|view),\$opts,(.*)\);\s*$")


def field(spec, name):
    m = re.search(name + r"=>'([^']*)'", spec)
    return m.group(1) if m else None


def args_of(spec):
    m = re.search(r"args=>q\[(.*)\]", spec)
    if not m:
        return None
    # Perl's q[]: \\ is one backslash
    return m.group(1).replace("\\\\", "\\")


def run(cmd, cwd):
    p = subprocess.run(["bash", "-c", cmd], cwd=cwd, capture_output=True, timeout=120)
    return p.returncode, p.stdout, p.stderr.decode(errors="replace")


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    src, bcftools, mmvt = sys.argv[1:]
    test = os.path.join(src, "test")
    cases = []
    with open(os.path.join(test, "test.pl")) as f:
        for line in f:
            if line.lstrip().startswith("#"):
                continue
            m = CASE.search(line)
            if not m:
                continue
            cmd, spec = m.group(1), m.group(2)
            a = args_of(spec)
            inp = field(spec, "in")
            if a is None or inp is None or "reg=>" in spec or "tgts=>" in spec:
                continue
            if not (re.search(r"(^|\s)(-i|-e|--include|--exclude)", a) or FUNCS.search(a)):
                continue
            cases.append((cmd, inp, a.replace("{PATH}", test)))
    w = tempfile.mkdtemp(dir=os.environ.get("TMPDIR"))
    n = same = both = other = refused = bad = 0
    for cmd, inp, a in cases:
        vcf = os.path.join(test, inp + ".vcf")
        if not os.path.exists(vcf):
            continue
        bcf = os.path.join(w, inp + ".bcf")
        if not os.path.exists(bcf):
            run(f"'{bcftools}' view --no-version -Ob -o '{bcf}' '{vcf}'", w)
        for f in (vcf, bcf):
            if not os.path.exists(f):
                continue
            n += 1
            if cmd == "query":
                b = run(f"'{bcftools}' query {a} '{f}'", w)
                m = run(f"'{mmvt}' query --quiet {a} '{f}'", w)
            else:
                b = run(f"'{bcftools}' view --no-version {a} '{f}'", w)
                m = run(f"'{mmvt}' view --quiet --no-provenance {a} '{f}'", w)
            what = f"{cmd} {os.path.basename(f)} {a}"
            if b[0] == 0 and m[0] == 0:
                if b[1] == m[1]:
                    same += 1
                else:
                    bad += 1
                    print(f"DIFF output: {what}")
            elif b[0] != 0 and m[0] != 0:
                both += 1
            elif m[0] != 0 and "not supported" in m[2] and "bcftools 1.25" not in m[2]:
                other += 1
                print(f"unsupported option: {what}: {m[2].strip().splitlines()[-1]}")
            elif m[0] != 0 and "bcftools 1.25" in m[2]:
                refused += 1
                print(f"refused: {what}: {m[2].strip().splitlines()[-1]}")
            else:
                bad += 1
                last = (m[2].strip().splitlines() or [""])[-1]
                blast = (b[2].strip().splitlines() or [""])[-1]
                print(f"DIFF exit bcftools {b[0]}, mmvt {m[0]}: {what}: b: {blast} | m: {last}")
    shutil.rmtree(w, ignore_errors=True)
    print(f"{n} cases ({len(cases)} in test.pl, VCF and BCF), {same} same, {both} both failed, "
          f"{other} other option not supported, {refused} refused (bcftools reads unset memory), {bad} differ")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
