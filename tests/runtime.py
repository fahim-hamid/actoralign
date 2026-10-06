"""End-to-end checks of every format and mode across kernels, threads and batch sizes."""
import argparse
from pathlib import Path
import random
import shutil
import subprocess
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('executable', type=Path)
parser.add_argument('--workdir', type=Path, required=True)
args = parser.parse_args()
args.workdir.mkdir(parents=True, exist_ok=True)
root = Path(tempfile.mkdtemp(prefix='runtime-', dir=args.workdir))
exe = args.executable.resolve()
rng = random.Random(1943)
formats = ['sam', 'paf', 'psl', 'blast-tabular', 'blast-pairwise', 'blast-xml',
           'blast-json', 'exonerate-cigar', 'exonerate-vulgar', 'emboss-pair']
modes = ['local', 'global', 'overlap', 'query-fixed', 'target-fixed']
kernels = ['automatic', 'interseq', 'antidiagonal', 'striped', 'scan']
query = root / 'query.fa'
target = root / 'target.fa'
comparisons = 0


def run(output, fmt, extra=(), expect_success=True):
    cmd = [str(exe), '--query', str(query), '--target', str(target),
           '--output', str(output), '--output-format', fmt, *extra]
    result = subprocess.run(cmd, capture_output=True, timeout=60)
    if (result.returncode == 0) != expect_success:
        raise RuntimeError(f'{cmd}: exit {result.returncode}\n{result.stderr.decode()}')
    return result


def random_fasta(prefix, count, length):
    return ''.join(f'>{prefix}{i} description\n' + ''.join(rng.choice('ACGTRYSWKMBDHVN')
                   for _ in range(length(i))) + '\n' for i in range(count))


def compare(label, mode, fmt, extra):
    global comparisons
    expected, actual = root / 'expected', root / 'actual'
    run(expected, fmt, ['--mode', mode, '--kernel', 'striped', '--threads', '1', *extra])
    for limit in [0, 1, 7]:
        run(actual, fmt, ['--mode', mode, '--threads', '4', '--max-batch-size', str(limit), *extra])
        assert expected.read_bytes() == actual.read_bytes(), (label, mode, fmt, limit)
        comparisons += 1


query.write_text(random_fasta('q', 6, lambda i: i * 9 + 1))
target.write_text(random_fasta('t', 37, lambda i: i * 5 + 1))
for mode in modes:
    for fmt in formats:
        compare('ordinary', mode, fmt, [])
    for kernel in kernels:
        expected, actual = root / 'expected', root / 'actual'
        reference = 'interseq' if kernel == 'striped' else 'striped'
        run(expected, 'paf', ['--mode', mode, '--kernel', reference, '--threads', '1'])
        run(actual, 'paf', ['--mode', mode, '--kernel', kernel, '--threads', '3'])
        assert expected.read_bytes() == actual.read_bytes(), (mode, kernel)
        comparisons += 1
    for fmt in ['bam', 'cram']:
        (root / 'target.fa.fai').write_text(''.join(
            f't{i}\t{i * 5 + 1}\t0\t60\t61\n' for i in range(37)))
        run(root / f'{mode}.{fmt}', fmt, ['--mode', mode, '--threads', '4'])
compare('no-hits', 'local', 'paf', ['--score-threshold', '100000'])
assert (root / 'actual').read_bytes() == b''

for text, label in [('', 'empty file'), ('>q0\n>q1\n', 'empty records'),
                    ('>q\nAC\x00GT\n', 'invalid base'), ('ACGT\n', 'missing header')]:
    query.write_bytes(text.encode())
    target.write_text('>target\nACGT\n')
    output = root / 'must-not-exist.paf'
    result = run(output, 'paf', expect_success=False)
    assert not output.exists() and str(query).encode() in result.stderr, label

query.write_text('>query\nACGT\n')
target.write_text('>target\nACGT\n')
for flags in [['--match', '0'], ['--mismatch', '1'], ['--gap-open', '-1', '--gap-extend', '-5'],
              ['--gap', '0'], ['--mode', 'semi']]:
    output = root / 'must-not-exist.paf'
    run(output, 'paf', flags, expect_success=False)
    assert not output.exists(), flags
run(root / 'missing-directory/output.paf', 'paf', expect_success=False)
result = run('-', 'paf', ['--threads', '4'])
run(root / 'stdout.paf', 'paf', ['--threads', '4'])
assert result.stdout == (root / 'stdout.paf').read_bytes()
print(f'{comparisons} output comparisons, BAM/CRAM runs, input and option errors, stdout passed')
shutil.rmtree(root)
