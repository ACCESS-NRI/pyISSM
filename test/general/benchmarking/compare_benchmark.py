"""
Compare the runtime of a benchmark script under two Python environments (pyISSM from main and from a PR).

Both environments run on the same machine, interleaved: after one discarded warm-up run each, every
round runs both, alternating which goes first, so that drifts in machine speed affect both equally.
The medians are compared; the script exits with status 1 if the PR is slower than main by more than
the threshold.

Usage
-----
python compare_benchmark.py --main-python venv-main/bin/python --pr-python venv-pr/bin/python \
    [--script run_test110_once.py] [--rounds 10] [--threshold 20] [--summary benchmark_summary.md]
"""

import argparse
import os
import re
import statistics
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def time_once(python, script):
    """Run the script with this Python and return the elapsed time it prints."""
    result = subprocess.run([python, script], capture_output = True, text = True)
    if result.returncode != 0:
        sys.stderr.write(result.stdout + result.stderr)
        raise RuntimeError(f'{python} {script} failed with status {result.returncode}')
    match = re.search(r'elapsed:\s*([0-9.eE+-]+)', result.stdout)
    if not match:
        raise RuntimeError(f'No "elapsed:" line in the output of {python} {script}:\n{result.stdout}')
    return float(match.group(1))


def run(main_python, pr_python, script, rounds):
    """Return {'main': [...], 'pr': [...]} timings: one warm-up each (discarded), then interleaved rounds."""
    pythons = {'main': main_python, 'pr': pr_python}
    for name in ('main', 'pr'):
        time_once(pythons[name], script)
    timings = {'main': [], 'pr': []}
    for i in range(rounds):
        order = ('main', 'pr') if i % 2 == 0 else ('pr', 'main')
        for name in order:
            timings[name].append(time_once(pythons[name], script))
            print(f'round {i + 1}/{rounds} {name}: {timings[name][-1]:.3f} s', flush = True)
    return timings


def compare(timings, threshold_percent):
    """Return (summary lines, regression?) comparing the medians."""
    main_median = statistics.median(timings['main'])
    pr_median = statistics.median(timings['pr'])
    slowdown = (pr_median - main_median) / main_median * 100.

    def spread(values):
        return f'{min(values):.3f}-{max(values):.3f} s'

    lines = [
        '# Benchmark summary',
        '',
        f'Same runner, {len(timings["main"])} interleaved rounds after one warm-up run each.',
        '',
        '| | median | range |',
        '|---|---|---|',
        f'| main | {main_median:.3f} s | {spread(timings["main"])} |',
        f'| PR | {pr_median:.3f} s | {spread(timings["pr"])} |',
        '',
        f'Relative slowdown (medians): **{slowdown:.2f}%** (failure threshold {threshold_percent:.2f}%)',
        '',
    ]
    return lines, slowdown > threshold_percent


def main(argv = None):
    parser = argparse.ArgumentParser(description = __doc__.split('\n\n')[0])
    parser.add_argument('--main-python', required = True)
    parser.add_argument('--pr-python', required = True)
    parser.add_argument('--script', default = os.path.join(HERE, 'run_test110_once.py'))
    parser.add_argument('--rounds', type = int, default = 10)
    parser.add_argument('--threshold', type = float, default = 20.)
    parser.add_argument('--summary', default = None, help = 'also write the summary (markdown) to this file')
    args = parser.parse_args(argv)

    timings = run(args.main_python, args.pr_python, os.path.abspath(args.script), args.rounds)
    lines, regression = compare(timings, args.threshold)
    text = '\n'.join(lines)
    print(text)
    for path in filter(None, (args.summary, os.environ.get('GITHUB_STEP_SUMMARY'))):
        with open(path, 'a') as f:
            f.write(text + '\n')

    if regression:
        print('Performance regression detected: the PR is slower than main by more than the threshold.', file = sys.stderr)
        return 1
    print('No significant performance regression detected.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
