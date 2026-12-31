"""Short, real-world check of both CPU clocks, atomic restart and CSV accounting."""
import csv
import filecmp
import hashlib
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def run(folder, *options, status=0):
    result = subprocess.run([sys.argv[1], str(folder), *options], stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, timeout=300)
    if result.returncode != status:
        raise RuntimeError(f'{options} returned {result.returncode}: {result.stdout!r} {result.stderr!r}')
    if not status and b'PARTIAL' not in result.stdout:
        raise RuntimeError('A short run must not claim a complete experiment')


def check(folder, minutes):
    with (folder / 'drift.csv').open(encoding='ascii', newline='') as stream:
        rows = list(csv.DictReader(stream))
    required = {'surface_mean_K', 'pressure_Pa', 'north_CO2_kg', 'south_CO2_kg',
                'north_H2O_kg', 'south_H2O_kg', 'regional_H2O_kg', 'cave_frost_kg',
                'cave_air_K', 'total_H2O_kg', 'total_CO2_kg', 'energy_W_m2'}
    assert {r['metric'] for r in rows if r['limit']} == required
    assert len({r['metric'] for r in rows}) == len(rows)
    assert len({r['tick'] for r in rows}) == 1
    for row in rows:
        assert row['stage'] == 'partial' and row['years'] == row['seasons'] == '0'
        assert int(row['reference_minutes']) == minutes
        ref, fast, error = (float(row[k]) for k in ('reference', 'calendar', 'error'))
        assert all(map(math.isfinite, (ref, fast, error))) and error >= 0
        if row['error_type'] == 'relative':
            assert math.isclose(error, abs(ref-fast) / max(1., abs(ref)))
        elif row['error_type'] == 'absolute':
            assert math.isclose(error, abs(ref-fast))
        if row['limit']:
            assert row['result'] == ('PASS' if error <= float(row['limit']) else 'FAIL')
        else:
            assert row['result'] == 'INFO'
        if row['metric'] in ('total_H2O_kg', 'total_CO2_kg', 'energy_W_m2'):
            assert row['result'] == 'PASS'
    if minutes == 60:
        assert all(r['reference'] == r['calendar'] for r in rows)
    else:
        assert any(r['reference'] != r['calendar'] for r in rows)
    tick = int(rows[0]['tick'])
    print(f'Partial sample at tick {tick}, reference {minutes} min, no completed season')
    print(', '.join(f"{r['metric']}.{r['error_type']}={float(r['error']):.7g} ({r['result']})"
                    for r in rows if r['limit']))
    return tick, {r['metric']: r['calendar'] for r in rows if not r['index']}


def digest(path):
    with path.open('rb') as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
        return h.digest()


with tempfile.TemporaryDirectory() as root:
    path = Path(root)
    game = path / 'profile'
    game.mkdir()
    for name in ('world.mars', 'auto.mars'):
        (game / name).write_bytes(b'keep')
    run(game, '--chunks', '1', status=2)
    run(game, '--resume', '--chunks', '1', status=2)
    assert sorted(p.name for p in game.iterdir()) == ['auto.mars', 'world.mars']
    assert all(p.read_bytes() == b'keep' for p in game.iterdir())

    direct, split = path / 'direct', path / 'split run'
    run(direct, '--years', '100', '--chunks', '2')
    run(split, '--chunks', '1')
    tick, first = check(split, 60)
    assert 0 < tick <= 2400 and tick % 600 == 0
    run(split, '--chunks', '1', status=2)
    # The binary pair is authoritative even after a crash during CSV publication.
    (split / 'drift.csv').write_text('incomplete', encoding='ascii')
    run(split, '--resume', '--years', '100', '--chunks', '1')
    next_tick, second = check(split, 60)
    assert tick < next_tick <= tick + 2400
    for name in ('pair.bin', 'drift.csv'):
        assert filecmp.cmp(split / name, direct / name, shallow=False), name

    half = path / 'half'
    run(half, '--chunks', '1', '--reference-minutes', '30')
    assert check(half, 30) == (tick, first)
    run(half, '--resume', '--chunks', '1', '--reference-minutes', '60', status=2)
    run(half, '--resume', '--chunks', '1', '--reference-minutes', '15', status=2)
    run(half, '--resume', '--chunks', '1')
    assert check(half, 30) == (next_tick, second)
    for folder, truncate in ((direct, False), (split, True)):
        state = folder / 'pair.bin'
        with state.open('r+b') as f:
            if truncate:
                f.truncate(1000)
            else:
                f.seek(state.stat().st_size // 2)
                value = f.read(1)[0]
                f.seek(-1, 1)
                f.write(bytes([value ^ 1]))
        files = [state, folder / 'drift.csv']
        previous = [digest(p) for p in files]
        run(folder, '--resume', '--chunks', '1', status=2)
        assert [digest(p) for p in files] == previous
    print('Longterm: partial runs only, 60/30 min, replay, mismatch, damage and profile isolation passed')
