"""Shared checks for the archived TikZ sources and manuscript record."""
import json

FIGURES = (
    'fig1_overview.tex',
    'fig2_short_hops_crossing.tex',
    'fig_remark1_polygon.tex',
    'fig3_arc_support.tex',
    'fig4_rank_containment.tex',
    'fig5_triangle_boundaries.tex',
    'fig6_ellipse.tex',
)


# Track manuscript assets by name. The paper verifier compares TikZ sources directly.
MANUSCRIPT_FILES = {
    'manuscript_record.json',
    'manuscript_figures/arc_support_fan.png',
    *(f'manuscript_figures/{name}' for name in FIGURES),
}


def verify_figures(root):
    record = json.loads((root / 'manuscript_record.json').read_text())
    if record['pages'] != 31:
        raise AssertionError('expected the 31-page manuscript record')
    folder = root / 'manuscript_figures'
    if {p.name for p in folder.glob('*.tex')} != set(FIGURES):
        raise AssertionError('release TikZ inventory')
    for name in FIGURES:
        source = (folder / name).read_text()
        if source.count(r'\begin{tikzpicture}') != 1 or source.count(r'\end{tikzpicture}') != 1:
            raise AssertionError(f'expected one TikZ picture in {name}')
    return record
