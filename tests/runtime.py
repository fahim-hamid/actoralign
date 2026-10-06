"""Check pipeline ordering and all serializers; optionally compare a pre-refactor binary."""
import argparse
from pathlib import Path
import random
import shutil
import subprocess
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('executable', type=Path)
parser.add_argument('--baseline', type=Path)
parser.add_argument('--workdir', type=Path, required=True)
args = parser.parse_args()
args.workdir.mkdir(parents=True, exist_ok=True)
root = Path(tempfile.mkdtemp(prefix='pipeline-', dir=args.workdir))
exe = args.executable.resolve()
reference = (args.baseline or args.executable).resolve()
rng = random.Random(1943)
formats = ['sam', 'paf', 'psl', 'blast-tabular', 'blast-pairwise', 'blast-xml',
           'blast-json', 'exonerate-cigar', 'exonerate-vulgar', 'emboss-pair']
query = root/'query.fa'
target = root/'target.fa'
comparisons = 0

def run(binary, output, fmt, extra=(), succeeds=True):
    cmd = [str(binary), '--query', str(query), '--target', str(target),
           '--output', str(output), '--output-format', fmt, *extra]
    r = subprocess.run(cmd, capture_output=True, timeout=30)
    if succeeds is not None and (r.returncode == 0) != succeeds:
        raise RuntimeError(f'{cmd}: exit {r.returncode}\n{r.stderr.decode()}')
    return r

for case in ['ordinary', 'empty-query', 'empty-target', 'empty-records', 'no-hits']:
    query.write_text(''.join(f'>q{i} description\n' + ''.join(rng.choice('ACGTRYSWKMBDHVN')
        for _ in range(i * 9)) + '\n' for i in range(6)))
    target.write_text(''.join(f'>t{i}\n' + ''.join(rng.choice('ACGTRYSWKMBDHVN')
        for _ in range(i * 5 + 1)) + '\n' for i in range(37)))
    if case == 'empty-query': query.write_text('')
    if case == 'empty-target': target.write_text('')
    if case == 'empty-records': query.write_text('>q0\n>q1\n'); target.write_text('>t0\n')
    extra = ['--score-threshold', '100000'] if case == 'no-hits' else []
    for fmt in formats:
        expected = root/'expected'
        actual = root/'actual'
        ref = run(reference, expected, fmt, ['--kernel', 'scalar', '--threads', '1', *extra], succeeds=None)
        for limit in [0, 1, 7]:
            run(exe, actual, fmt, ['--threads', '4', '--max-batch-size', str(limit), *extra],
                succeeds=ref.returncode == 0)
            if ref.returncode == 0 and expected.read_bytes() != actual.read_bytes():
                raise AssertionError((case, fmt, limit, root))
            comparisons += 1
    for fmt in ['bam', 'cram']:
        ref = run(reference, root/f'{case}-reference.{fmt}', fmt, extra, succeeds=None)
        run(exe, root/f'{case}.{fmt}', fmt, ['--threads', '4', *extra], succeeds=ref.returncode == 0)

# Invalid data must fail before opening output, with the input path in the error.
query.write_bytes(b'>invalid\nAC\x00GT\n')
target.write_text('>target\nACGT\n')
output = root/'must-not-exist.paf'
r = run(exe, output, 'paf', succeeds=False)
assert not output.exists() and str(query).encode() in r.stderr
query.write_text('>query\nACGT\n')
run(exe, root/'missing-directory/output.paf', 'paf', succeeds=False)
r = run(exe, '-', 'paf', ['--threads', '4'])
run(exe, root/'stdout.paf', 'paf', ['--threads', '4'])
assert r.stdout == (root/'stdout.paf').read_bytes()
print(f'{comparisons} output/status comparisons, 10 BAM/CRAM runs, input/output errors and stdout passed')
shutil.rmtree(root)
