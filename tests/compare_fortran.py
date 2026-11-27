"""Compare every output assigned by upstream helmeos, using its actual tables."""

import json
import math
from pathlib import Path
import random
import subprocess
import sys


def states():
    compositions = [(1.0, 1.0), (4.0, 2.0), (12.0, 6.0), (56.0, 26.0)]
    result = []
    for abar, zbar in compositions:
        ye = (1.0 / abar) * zbar
        for log_t in (3, 3.7, 5, 6.2, 7.5, 8, 8.9, 9.5, 10.3, 11.7, 13):
            for log_d in (-12, -10.7, -9, -7.3, -5, -3.2, -1, 0.3, 2, 3.7, 5, 6.8, 8, 10.1, 12, 13.3, 15):
                rho = 10.0**log_d / ye
                # Division/multiplication rounding must not move endpoints off-grid.
                if rho * ye < 1.0e-12:
                    rho = math.nextafter(rho, math.inf)
                if rho * ye > 1.0e15:
                    rho = math.nextafter(rho, 0.0)
                result.append((10.0**log_t, rho, abar, zbar))
    rng = random.Random(20261123)
    for _ in range(1500):
        abar, zbar = rng.choice(compositions)
        result.append((10**rng.uniform(3.001, 12.999),
                       10**rng.uniform(-11.999, 14.999) * abar / zbar, abar, zbar))
    # Both sides of grid nodes exercise cell selection and high-end basis signs.
    for log_t, log_d in ((5.0, -4.0), (7.0, 3.0), (9.0, 8.0), (11.0, 13.0)):
        t, rho = 10.0**log_t, 10.0**log_d
        for direction in (0.0, math.inf):
            result.append((math.nextafter(t, direction), math.nextafter(rho, direction), 1.0, 1.0))
    # Explicit gamma=1 transition and immediate neighbours.
    for abar, zbar in compositions:
        rho = 1.0e6
        gamma_t = zbar*zbar*(4.8032042712e-10)**2 / 1.380650424e-16
        gamma_t *= ((4.0/3.0)*math.pi*6.0221417930e23*rho/abar)**(1.0/3.0)
        for factor in (1.0 - 1.0e-8, 1.0 + 1.0e-8):
            result.append((gamma_t*factor, rho, abar, zbar))
    return result


def run(executable, arguments, payload, cwd):
    process = subprocess.run([executable, *arguments], input=payload, text=True,
                             capture_output=True, cwd=cwd, check=True)
    return [[float(v) for v in row.split()] for row in process.stdout.splitlines()]


def main():
    fortran, cpp, table = map(lambda p: str(Path(p).resolve()), sys.argv[1:])
    names = json.loads(Path(__file__).with_name('reference_columns.json').read_text())
    samples = states()
    payload = ''.join(' '.join(format(x, '.17g') for x in row) + '\n' for row in samples)
    reference = run(fortran, [], payload, str(Path(table).parent))
    actual = run(cpp, [], payload, str(Path(table).parent))
    loaded = run(cpp, [table], payload, str(Path(table).parent))
    assert actual == loaded, 'embedded and externally loaded tables differ'
    assert len(reference) == len(actual) == len(samples), 'wrong output row count'
    failures = []
    maximum = (0.0, '', None)
    nonfinite = 0
    weak = strong = suppressed = 0
    for state, expected, got in zip(samples, reference, actual):
        assert len(expected) == len(got) == len(names), 'wrong output column count'
        assert expected[0] == got[0] == 0.0, 'unexpected EOS failure'
        row = dict(zip(names, expected))
        strong += row['plasg_row'] >= 1.0
        weak += row['plasg_row'] < 1.0
        suppressed += row['pcou_row'] == 0.0
        for index, (name, a, b) in enumerate(zip(names, expected, got)):
            if not math.isfinite(a) or not math.isfinite(b):
                # Some inherited response functions are undefined in unphysical
                # corners. Their classification must agree, never silently skip.
                assert (math.isnan(a) and math.isnan(b)) or a == b, (state, name, a, b)
                nonfinite += 1
                continue
            scale = max(abs(a), abs(b), 1.0e-100)
            if name in ('dse_row', 'dpe_row', 'dsp_row'):
                scale = max(1.0, scale)
            # Derivatives can cancel to zero. Use the local thermodynamic value
            # over the differentiated input as an additional physical scale.
            # Blocks use [value, dT, drho, dA, dZ]; positron placeholders interrupt
            # the electron blocks and are handled explicitly below.
            blocks = ((1, 15), (16, 30), (31, 45), (46, 60), (94, 108))
            for first, last in blocks:
                if first <= index <= last:
                    offset = (index-first) % 5
                    if offset:
                        scale = max(scale, abs(expected[index-offset] / state[offset-1]))
            if name.startswith(('dpep', 'deep', 'dsep')):
                value_name = {'dpep': 'pele_row', 'deep': 'eele_row', 'dsep': 'sele_row'}[name[:4]]
                axis = {'t': 0, 'd': 1, 'a': 2, 'z': 3}[name[4]]
                scale = max(scale, abs(row[value_name] / state[axis]))
            error = abs(a-b)/scale
            if error > maximum[0]:
                maximum = (error, name, state)
            if error > 5.0e-11:
                failures.append((state, name, a, b, error))
    assert weak and strong and suppressed, 'missing Coulomb branch coverage'
    print(f'{len(samples)} states x {len(names)-1} upstream outputs; '
          f'weak={weak}, strong={strong}, suppressed={suppressed}, '
          f'matched nonfinite outputs={nonfinite}')
    print(f'Maximum scaled difference: {maximum[0]:.6g}, field={maximum[1]}, state={maximum[2]}')
    if failures:
        for failure in failures[:20]:
            print('FAIL', failure)
        raise AssertionError(f'{len(failures)} comparisons exceed 5e-11')


if __name__ == '__main__':
    main()
