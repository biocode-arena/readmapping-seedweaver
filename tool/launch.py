#!/usr/bin/env python3
"""Manifest and gzip input transport; all mapping is in the C++ executable."""
import csv
import gzip
import os
import pathlib
import struct
import subprocess
import sys


def main():
    reference, manifest, output, thread_arg = sys.argv[1:]
    threads = max(1, int(thread_arg))
    if hasattr(os, 'sched_getaffinity'):
        available = sorted(os.sched_getaffinity(0))
        threads = min(threads, len(available))
        if len(available) > threads:
            os.sched_setaffinity(0, available[:threads])
    with open(manifest, newline='') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    if len(rows) != 1:
        raise ValueError('manifest must contain one sample')
    row = rows[0]
    tech = row['tech'].strip().lower()
    if tech not in ('illumina', 'ont', 'hifi'):
        raise ValueError('unsupported sequencing technology: ' + tech)
    paths = [pathlib.Path(manifest).resolve().parent / p.strip()
             for p in row['files'].split(',')]
    if len(paths) != (2 if tech == 'illumina' else 1):
        raise ValueError('wrong number of read files')
    binary = pathlib.Path(__file__).resolve().parent / 'map'
    env = dict(os.environ)
    env['OMP_NUM_THREADS'] = str(max(1, threads - 1))
    env['OMP_DYNAMIC'] = 'FALSE'
    env['OMP_WAIT_POLICY'] = 'PASSIVE'
    env['GOMP_SPINCOUNT'] = '0'
    proc = subprocess.Popen([str(binary), reference, output, tech,
                             str(max(1, threads - 1))], stdin=subprocess.PIPE, env=env)
    files = []
    try:
        for path in paths:
            files.append(gzip.open(path, 'rb') if str(path).endswith('.gz') else open(path, 'rb'))
        pack = struct.Struct('<IIII').pack
        buf = bytearray()
        while True:
            reads = []
            for fh in files:
                name = fh.readline()
                if not name:
                    reads.append(None)
                    continue
                seq, plus, qual = fh.readline().rstrip().upper(), fh.readline(), fh.readline().rstrip()
                if not name.startswith(b'@') or not plus.startswith(b'+') or len(seq) != len(qual):
                    raise ValueError('malformed four-line FASTQ record')
                reads.append((name[1:].split()[0], seq, qual))
            if all(r is None for r in reads):
                break
            if any(r is None for r in reads):
                raise ValueError('paired read files have different lengths')
            n1, s1, q1 = reads[0]
            n2, s2, q2 = reads[1] if len(reads) == 2 else (b'', b'', b'')
            buf.extend(pack(len(n1), len(s1), len(n2), len(s2)))
            buf.extend(n1); buf.extend(s1)
            if tech == 'illumina':
                buf.extend(q1)
            buf.extend(n2); buf.extend(s2)
            if tech == 'illumina':
                buf.extend(q2)
            if len(buf) >= 1048576:
                proc.stdin.write(buf)
                buf.clear()
        if buf:
            proc.stdin.write(buf)
        proc.stdin.close()
        rc = proc.wait()
        if rc:
            raise RuntimeError('mapping process failed with status %d' % rc)
    except BaseException:
        if proc.poll() is None:
            proc.terminate()
            proc.wait()
        raise
    finally:
        for fh in files:
            fh.close()


if __name__ == '__main__':
    main()
