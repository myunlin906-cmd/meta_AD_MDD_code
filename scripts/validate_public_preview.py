"""Validate the allowlisted code preview and synthetic inputs using only stdlib."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
from urllib.parse import unquote


ROOT = Path(__file__).resolve().parents[1]
ALLOWLIST = 'PUBLIC_ALLOWLIST.json'
MANIFEST = 'FILE_MANIFEST.tsv'
DEMO_OUTPUTS = '03_Imaging_Transcriptomics/demo_outputs'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_table(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.reader(handle, delimiter=delimiter))


def payload_files():
    result = set()
    for folder, directories, files in os.walk(ROOT, followlinks=False):
        relative = Path(folder).relative_to(ROOT)
        directories[:] = [name for name in directories
                           if name not in ('.git', '__pycache__', '.venv', 'venv')
                           and (relative / name).as_posix() != DEMO_OUTPUTS]
        for name in files:
            if not name.endswith(('.pyc', '.pyo')):
                result.add((relative / name).as_posix())
    return result


def validate(write_manifest=False):
    errors = []
    approved = json.loads((ROOT / ALLOWLIST).read_text(encoding='utf-8'))['files']
    for name in approved:
        path = PurePosixPath(name)
        if path.is_absolute() or '..' in path.parts or '\\' in name or ':' in name:
            errors.append('Unsafe allowlist path: ' + name)
    if len(set(approved)) != len(approved):
        errors.append('Duplicate allowlist paths')
    actual = payload_files()
    if actual != set(approved):
        errors.append('Unapproved or missing payload files: ' + str(sorted(actual.symmetric_difference(approved))))
    for name in approved:
        path = ROOT / name
        if path.is_symlink() or not path.is_file():
            errors.append('Missing or linked payload file: ' + name)
        elif path.stat().st_size > 1024 * 1024:
            errors.append('Unexpected large file: ' + name)
        if path.suffix.lower() in ('.xlsx', '.xls', '.nii', '.gz', '.npy', '.rds', '.mat', '.zip'):
            errors.append('Research/binary file type is outside this preview: ' + name)
        if path.name == 'sdm_table.txt' or path.name.endswith(('.spm_mni.txt', '.no_peaks.txt')):
            errors.append('Study-specific SDM input is outside this preview: ' + name)
    if errors:
        return errors, approved
    if write_manifest:
        with (ROOT / MANIFEST).open('w', encoding='utf-8', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(['path', 'bytes', 'sha256'])
            for name in sorted(set(approved) - {MANIFEST}):
                path = ROOT / name
                writer.writerow([name, path.stat().st_size, digest(path)])
    if not (ROOT / MANIFEST).is_file():
        return ['Missing manifest'], approved
    manifest = read_table(ROOT / MANIFEST, '\t')
    names = [row[0] for row in manifest[1:]]
    if len(set(names)) != len(names) or set(names) != set(approved) - {MANIFEST}:
        errors.append('Manifest coverage does not match the export allowlist')
    for name, size, sha in manifest[1:]:
        if name not in set(approved) - {MANIFEST}:
            continue
        path = ROOT / name
        if path.stat().st_size != int(size) or digest(path) != sha:
            errors.append('Manifest mismatch: ' + name)

    template = read_table(ROOT / '01_Data_Extraction/extraction_template.tsv', '\t')
    if template[0] != ['Extraction Item', 'Extracted Information', 'Source Details']:
        errors.append('Unexpected extraction template columns')
    if any(len(row) != 3 or row[1] or row[2] for row in template[1:]):
        errors.append('Extraction template must contain no filled study values or locators')

    data = ROOT / '03_Imaging_Transcriptomics/example_data'
    meta = json.loads((data / 'SYNTHETIC_DATA.json').read_text(encoding='utf-8'))
    if meta.get('synthetic') is not True or meta.get('research_data_used') is not False:
        errors.append('Example provenance is not explicitly synthetic')
    for name, expected in meta['input_sha256'].items():
        if name not in ('expression.csv', 'regional_maps.csv', 'parcel_labels.csv'):
            errors.append('Unexpected synthetic input name: ' + name)
        elif digest(data / name) != expected:
            errors.append('Synthetic input provenance mismatch: ' + name)
    expression = read_table(data / 'expression.csv')
    maps = read_table(data / 'regional_maps.csv')
    labels = read_table(data / 'parcel_labels.csv')
    if expression[0][0] != 'parcel_id' or any(not gene.startswith('SYNTHETIC_GENE_') for gene in expression[0][1:]):
        errors.append('Example genes must use the fictional identifier prefix')
    if len(expression) - 1 != meta['n_parcels'] or len(expression[0]) - 1 != meta['n_genes']:
        errors.append('Synthetic matrix dimensions disagree with metadata')
    ids = [row[0] for row in expression[1:]]
    if len(set(ids)) != len(ids) or ids != [row[0] for row in maps[1:]] or set(ids) != {row[0] for row in labels[1:]}:
        errors.append('Synthetic parcel IDs are not aligned and unique')
    if maps[0] != ['parcel_id', *meta['groups']]:
        errors.append('Synthetic response groups do not match metadata')
    for table in (expression, maps):
        if any(len(row) != len(table[0]) or not all(math.isfinite(float(value)) for value in row[1:]) for row in table[1:]):
            errors.append('Synthetic numeric input is ragged or non-finite')
    if labels[0] != ['id', 'label', 'hemisphere', 'structure'] or any(
        not row[1].startswith(('L_SYNTH_', 'R_SYNTH_')) or row[2] != row[1][0]
        for row in labels[1:]
    ):
        errors.append('Parcel labels must be fictional and hemisphere-consistent')
    counts = Counter(row[1][2:] for row in labels[1:])
    if sum(size == 2 for size in counts.values()) != meta['n_paired_clusters'] or sum(size == 1 for size in counts.values()) != meta['n_singleton_clusters']:
        errors.append('Synthetic pairing structure disagrees with metadata')

    for name in approved:
        path = ROOT / name
        if path.suffix != '.md':
            continue
        text = path.read_text(encoding='utf-8')
        if sum(line.startswith('```') for line in text.splitlines()) % 2:
            errors.append('Unbalanced code fences: ' + name)
        for target in re.findall(r'\[[^\]]*\]\(([^)]+)\)', text):
            if target.startswith(('https:', 'http:', 'mailto:', '#')):
                continue
            target = unquote(target.split('#', 1)[0].strip('<>'))
            if target and not (path.parent / target).exists():
                errors.append('Broken local documentation link: ' + name + ' -> ' + target)
    return errors, approved


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-manifest', action='store_true',
                        help='Refresh hashes of allowlisted files only; never approve extra files')
    args = parser.parse_args()
    try:
        errors, approved = validate(args.write_manifest)
    except (OSError, ValueError, KeyError, IndexError) as exception:
        errors, approved = [str(exception)], []
    print(json.dumps({'status': 'passed' if not errors else 'failed',
                      'approved_files': len(approved), 'synthetic_inputs_only': not bool(errors),
                      'errors': errors}, indent=2))
    raise SystemExit(1 if errors else 0)
