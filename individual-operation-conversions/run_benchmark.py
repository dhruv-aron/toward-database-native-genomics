#!/usr/bin/env python3
"""Reviewable operation runner: loading and cache preparation precede timing.

Full invocation: fresh CLI process, complete output consumed, wall-clock time.
Native DuckDB: compile first, time execution and consumption of all native chunks.
Sirius uses the same native sink in run_sirius.py. No retained logs are required.
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from cache import resident
from sql_utils import operation_sql, split_sql, fixmate_tables

ROOT = Path(__file__).resolve().parent
SPEC = json.loads((ROOT / 'operations.json').read_text())
LOADERS = {
    'bedtools': ['read_bed', 'read_bed1', 'read_bed2', 'read_genome', 'read_shuffled'],
    'samtools': ['read_sam', 'read_sam1', 'read_sam2', 'read_shuffled'],
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('backend', choices=['cli', 'duckdb', 'genomicsqlite', 'duckdb-native'])
    p.add_argument('family', choices=['bedtools', 'samtools'])
    p.add_argument('operation', nargs='?', help='omit with --load; otherwise e.g. merge')
    p.add_argument('--data', type=Path, default=Path('../../data'))
    p.add_argument('--database', type=Path, default=Path('../../data/benchmark.duckdb'))
    p.add_argument('--load', action='store_true', help='prepare database only; no timing')
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--duckdb', default='duckdb')
    p.add_argument('--timeout', type=int, default=1800)
    p.add_argument('--no-lock', action='store_true', help='prewarm only; native timings always use this protocol')
    p.add_argument('--code-file', type=Path, action='append', default=[], help='additional shared libraries to lock')
    a = p.parse_args()
    a.data = a.data.resolve(); a.database = a.database.resolve()
    if a.load:
        if a.backend not in ('duckdb', 'genomicsqlite'):
            p.error('--load applies to duckdb or genomicsqlite')
        if a.database.exists():
            p.error('database already exists; loading refuses to overwrite it')
        a.database.parent.mkdir(parents=True, exist_ok=True)
        if a.backend == 'genomicsqlite':
            subprocess.run([sys.executable, str(ROOT/'run_genomicsqlite.py'), '--database', str(a.database),
                            '--data-dir', str(a.data), '--load', a.family], check=True)
        else:
            text = "SET threads=8; SET memory_limit='40GB';\n"
            text += '\n'.join((ROOT/'duckdb'/f'{a.family}_{name}.sql').read_text() for name in LOADERS[a.family])
            if a.family == 'samtools' and (a.data/'fixmate.sam').exists():
                text += '\n' + fixmate_tables((ROOT/'duckdb/samtools_read_sam.sql').read_text().replace('processed.sam','fixmate.sam'))
            subprocess.run([a.duckdb, str(a.database), '-bail'], input=text.encode(), cwd=a.data, check=True)
        return
    ops = {op['name']: op for op in SPEC[a.family]}
    if a.operation not in ops:
        p.error('choose one of: ' + ', '.join(ops))
    source = ROOT/'duckdb'/f'{a.family}_{a.operation}.sql'
    if a.backend == 'duckdb-native':
        from native_execution import Connection
        with resident([a.database], lock=False):
            c = Connection(a.database)
            try:
                c.execute(f'SET VARIABLE bedtools_seed={a.seed}; SET VARIABLE samtools_merge_seed={a.seed}')
                text = source.read_text()
                if a.operation == 'fixmate': text = fixmate_tables(text)
                records = [c.run(sql) for sql in split_sql(text)]
                print(json.dumps({'seconds':sum(r['seconds'] for r in records), 'rows':records[-1]['rows']}))
            finally: c.close()
        return
    with tempfile.TemporaryDirectory(prefix='operation-') as temp:
        text = None
        if a.backend == 'cli':
            args = [x.format(seed=a.seed, temp=temp) for x in ops[a.operation]['args']]
            command = [a.family, a.operation, *args]
            inputs = [a.data/x for x in args if (a.data/x).is_file()]
            inputs += [Path(str(f)+'.bai') for f in inputs if Path(str(f)+'.bai').is_file()]
        elif a.backend == 'duckdb':
            command = [a.duckdb, str(a.database), '-bail']
            text = f"SET threads=8; SET memory_limit='40GB'; SET temp_directory='{temp}';\n"
            text += f'SET VARIABLE bedtools_seed={a.seed}; SET VARIABLE samtools_merge_seed={a.seed};\n'
            text += operation_sql(a.family, a.operation, source.read_text())
            inputs = [a.database]
        else:
            source = ROOT/'genomicsqlite'/f'{a.family}_{a.operation}.sql'
            command = [sys.executable, str(ROOT/'run_genomicsqlite.py'), '--database', str(a.database),
                       '--data-dir', str(a.data), '--seed', str(a.seed), str(source)]
            inputs = [a.database]
        executable = shutil.which(command[0])
        code = ([Path(executable)] if executable else []) + a.code_file
        with resident(inputs + code, lock=not a.no_lock):
            started = time.perf_counter()
            try:
                # DuckDB COPY writes to a pipe. Drain it fully; do not contend on /dev/null's inode.
                proc = subprocess.Popen(['timeout','--kill-after=30',str(a.timeout),*command], cwd=a.data, stdin=subprocess.PIPE if text else None,
                                        stdout=subprocess.PIPE if text else subprocess.DEVNULL)
                if text:
                    try: proc.stdin.write(text.encode())
                    except BrokenPipeError: pass
                    finally: proc.stdin.close()
                    while proc.stdout.read(1024*1024): pass
                    proc.stdout.close()
                try: status = proc.wait(timeout=a.timeout)
                except subprocess.TimeoutExpired:
                    proc.kill(); proc.wait(); raise
            finally:
                seconds = time.perf_counter()-started
        print(json.dumps({'seconds':seconds, 'exit_status':status}))
        if status: raise SystemExit(status)


if __name__ == '__main__':
    main()
