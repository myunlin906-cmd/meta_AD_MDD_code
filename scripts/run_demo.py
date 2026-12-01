"""Run both public analysis scripts on the bundled synthetic inputs only."""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n-null', type=int, default=50)
    parser.add_argument('--n-bootstrap', type=int, default=100)
    args = parser.parse_args()
    if min(args.n_null, args.n_bootstrap) < 2:
        parser.error('At least two iterations are required for each step')
    subprocess.run([sys.executable, str(ROOT / 'scripts/validate_public_preview.py')], check=True)
    missing = [package for package in ('numpy', 'pandas', 'scipy', 'sklearn')
               if importlib.util.find_spec(package) is None]
    if missing:
        raise SystemExit('Install the pinned requirements first: python -m pip install -r '
                         '03_Imaging_Transcriptomics/01_code/requirements.txt')
    module = ROOT / '03_Imaging_Transcriptomics'
    data = module / 'example_data'
    output = module / 'demo_outputs'
    code = module / '01_code'
    common = ['--data-dir', str(data), '--groups', 'SIM_A', 'SIM_B', '--n-components', '3']
    subprocess.run([sys.executable, str(code / '01_run_mirrored_pls.py'), *common,
                    '--output-dir', str(output / 'pls'), '--n-null', str(args.n_null),
                    '--seed', '1729'], check=True)
    subprocess.run([sys.executable, str(code / '02_run_gene_weight_bsr.py'), *common,
                    '--weights-dir', str(output / 'pls'), '--output-dir', str(output / 'bsr'),
                    '--n-bootstrap', str(args.n_bootstrap), '--seed', '1730'], check=True)
    (output / 'SYNTHETIC_OUTPUTS_ONLY.txt').write_text(
        'All outputs in this directory use fictional generated inputs. '
        'They are not study results and have no biological interpretation.\n', encoding='utf-8')
    (output / 'demo_run.json').write_text(json.dumps({
        'synthetic_only': True, 'groups': ['SIM_A', 'SIM_B'], 'n_components': 3,
        'n_null': args.n_null, 'n_bootstrap': args.n_bootstrap,
        'exported_in_public_payload': False,
    }, indent=2) + '\n', encoding='utf-8')
    print('Synthetic demo completed. Outputs are excluded from publication exports.')


if __name__ == '__main__':
    main()
