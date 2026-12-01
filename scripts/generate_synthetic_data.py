"""Generate fictional paired-parcel inputs without reading research files."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import random


def generate(output: Path, seed: int = 1729):
    names = ('expression.csv', 'regional_maps.csv', 'parcel_labels.csv', 'SYNTHETIC_DATA.json')
    if any((output / name).exists() for name in names):
        raise FileExistsError('Use a new directory; generated inputs already exist')
    output.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    n_pairs, n_singletons, n_genes = 20, 2, 64
    loadings = [[rng.gauss(0, 1) for _ in range(3)] for _ in range(n_genes)]
    base_expression, base_maps = [], []
    for _ in range(n_pairs + n_singletons):
        latent = [rng.gauss(0, 1) for _ in range(3)]
        base_expression.append([
            sum(a * b for a, b in zip(latent, loading)) + rng.gauss(0, .35)
            for loading in loadings
        ])
        base_maps.append([latent[0] - .4 * latent[1] + rng.gauss(0, .25),
                          latent[1] + .3 * latent[2] + rng.gauss(0, .25)])
    rows = []
    for hemisphere in ('L', 'R'):
        for pair in range(n_pairs):
            rows.append((f'{hemisphere}_SYNTH_PAIR_{pair + 1:03d}', hemisphere,
                         base_expression[pair], base_maps[pair]))
    for offset, hemisphere in enumerate(('L', 'R')):
        position = n_pairs + offset
        rows.append((f'{hemisphere}_SYNTH_SINGLE_{offset + 1:03d}', hemisphere,
                     base_expression[position], base_maps[position]))

    def write_csv(name, header, values):
        with (output / name).open('w', encoding='utf-8', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(header)
            writer.writerows(values)

    genes = [f'SYNTHETIC_GENE_{i + 1:04d}' for i in range(n_genes)]
    write_csv('expression.csv', ['parcel_id', *genes], [
        [i + 1, *[format(value, '.12g') for value in row[2]]]
        for i, row in enumerate(rows)])
    write_csv('regional_maps.csv', ['parcel_id', 'SIM_A', 'SIM_B'], [
        [i + 1, *[format(value, '.12g') for value in row[3]]]
        for i, row in enumerate(rows)])
    write_csv('parcel_labels.csv', ['id', 'label', 'hemisphere', 'structure'], [
        [i + 1, row[0], row[1], 'fictional_cortex'] for i, row in enumerate(rows)])
    metadata = {
        'synthetic': True, 'purpose': 'Software demonstration only; no biological meaning',
        'generator': 'scripts/generate_synthetic_data.py', 'seed': seed,
        'research_data_used': False, 'n_parcels': len(rows), 'n_genes': n_genes,
        'n_paired_clusters': n_pairs, 'n_singleton_clusters': n_singletons,
        'groups': ['SIM_A', 'SIM_B'],
        'input_sha256': {name: hashlib.sha256((output / name).read_bytes()).hexdigest()
                         for name in names[:3]},
    }
    (output / 'SYNTHETIC_DATA.json').write_text(
        json.dumps(metadata, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'synthetic': True, 'parcels': len(rows), 'genes': n_genes,
                      'output_dir': str(output)}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--seed', type=int, default=1729)
    options = parser.parse_args()
    generate(options.output_dir, options.seed)
