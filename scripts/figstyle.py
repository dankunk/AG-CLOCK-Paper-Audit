"""Shared look for all audit figures (portrait, ~7.2 in wide, readable on a phone).

Type hierarchy (one step per level, so the eye reads title -> panel -> content):
  figure title    15 pt bold, near-black          (the one-sentence take-away)
  panel letter    14 pt bold, near-black          (A, B, C ...)
  panel subtitle  11.5 pt regular, dark grey      (what the panel asks / shows)
  row / axis text 10 pt; tick labels 9 pt; notes 8.5 pt, mid grey
Colour carries meaning only: red = the paper's proteins, green = the real CLOCK; domain colours
match across figures. Everything else is grey.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

FONT = 'Noto Sans' if any('Noto Sans' == f.name for f in font_manager.fontManager.ttflist) else 'DejaVu Sans'

INK = '#1A1A1A'
SUB = '#4A4A4A'
NOTE = '#7A7A7A'
RULE = '#BDBDBD'
PAPER = '#B03A2E'
TRUE = '#1E7B34'

TITLE_PT, LETTER_PT, SUBTITLE_PT = 15, 14, 11.5
BODY_PT, TICK_PT, NOTE_PT = 10, 9, 8.5
FIG_W = 7.2

DOMAIN_COLOURS = {
    'signal': '#4D4D4D', 'takeout': '#E8871E', 'bhlh': '#1F5FA8', 'pasa': '#2A9D8F', 'pasb': '#57B65A',
    'pac': '#A7D98B', 'tim_n': '#7B4FA0', 'tim_mid': '#C3AEDD', 'tim_c': '#C2408C', 'tipin': '#8C5A2B',
    'other': '#D0D0D0',
}


def setup():
    plt.rcParams.update({
        'font.family': FONT, 'font.size': BODY_PT, 'text.color': INK,
        'axes.labelcolor': SUB, 'axes.labelsize': BODY_PT, 'axes.edgecolor': RULE,
        'xtick.color': SUB, 'ytick.color': SUB, 'xtick.labelsize': TICK_PT, 'ytick.labelsize': TICK_PT,
        'legend.fontsize': TICK_PT + 0.5, 'legend.frameon': False,
        'svg.fonttype': 'none', 'pdf.fonttype': 42, 'svg.hashsalt': 'agclk-audit',
    })


def title(fig, text, y=0.985, x=0.03):
    fig.text(x, y, text, fontsize=TITLE_PT, fontweight='bold', color=INK, va='top')


def panel(fig, x, y, letter, subtitle=''):
    """Panel letter in bold with its subtitle on the same baseline (figure coordinates)."""
    t = fig.text(x, y, letter, fontsize=LETTER_PT, fontweight='bold', color=INK, va='baseline')
    if subtitle:
        fig.canvas.draw()
        bb = t.get_window_extent().transformed(fig.transFigure.inverted())
        fig.text(bb.x1 + 0.012, y, subtitle, fontsize=SUBTITLE_PT, color=SUB, va='baseline')
    return t


def note(fig, x, y, text, **kw):
    return fig.text(x, y, text, fontsize=NOTE_PT, color=NOTE, **kw)


def save(fig, stem, exts=('png', 'pdf', 'svg')):
    for ext in exts:
        # no creation dates / random ids, so a rerun gives byte-identical files (clean git diff)
        meta = {'pdf': {'CreationDate': None}, 'svg': {'Date': None}}.get(ext)
        fig.savefig(f'figures/{stem}.{ext}', dpi=300, bbox_inches='tight', pad_inches=0.18, metadata=meta)
