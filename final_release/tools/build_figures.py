"""Compile the seven packaged drawings without the manuscript."""
from pathlib import Path
import argparse
import shutil
import subprocess
import tempfile

from manuscript_figures import verify_figures

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--engine', choices=['tectonic', 'pdflatex'])
    parser.add_argument('--output', type=Path, default=ROOT.parent/'reproduced'/'figures.pdf')
    args = parser.parse_args()
    verify_figures(ROOT)
    target = args.output.resolve()
    if target.is_relative_to(ROOT) or target.suffix != '.pdf':
        parser.error('Choose a PDF outside the release directory.')
    engine = args.engine or ('tectonic' if shutil.which('tectonic') else 'pdflatex')
    if not shutil.which(engine):
        parser.error('Install Tectonic or pdfLaTeX with TikZ, geometry, AMS and Latin Modern.')
    # Both engines resolve relative inputs from the temporary build directory.
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        shutil.copy(ROOT/'tools/figures.tex', tmp)
        shutil.copytree(ROOT/'manuscript_figures', tmp/'manuscript_figures')
        flags = [] if engine == 'tectonic' else ['-halt-on-error', '-interaction=nonstopmode']
        subprocess.run([engine, *flags, 'figures.tex'], cwd=tmp, check=True)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(tmp/'figures.pdf', target)
    print(f'Figures 1–6 and Remark 1 written to {target}')


if __name__ == '__main__':
    main()
