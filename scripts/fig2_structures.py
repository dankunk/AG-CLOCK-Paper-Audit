"""Figure 2: the structures the paper shows for "AgCLK-1" and "AgCLK-2" vs AlphaFold models of
AgCLK-1, AgCLK-2, fly (D. melanogaster) TAKEOUT, the real aphid (A. gossypii) CLOCK and fly CLOCK.

Layout (portrait, three rows):
  A  the paper's own pictures of "AgCLK-1" and "AgCLK-2" (its Fig. 3), cropped and resized by the
     same factor, so their relative size is as in the paper (but not to the scale of B and C);
  B  AlphaFold models of AgCLK-1, AgCLK-2 and fly TAKEOUT (Takeout fold); AgCLK-2 and TAKEOUT are
     superposed onto AgCLK-1, so all three share one orientation;
  C  AlphaFold models of the real aphid CLOCK and fly CLOCK (full length, disordered tails
     included), superposed on their PAS domains.
B and C are rendered orthoscopically from the same camera distance, so they share one scale
(scale bar shown). Confidence (pLDDT) and RMSD values are in Fig. 4
(scripts/fig4_structure_metrics.py). Legend: figures/FIGURE_LEGENDS.md.

Needs AlphaFold DB v6 models in data/alphafold/ named AF-<UniProt>-F1-model_v6.pdb:
  A0AAU8BD58 (AgCLK-1), A0AAU8BDF5 (AgCLK-2), Q9VBV3 (fly TAKEOUT), A0A9P0IXZ3 (aphid CLOCK),
  O61735 (fly CLOCK)

The paper PDF is copyrighted and not in the repository (the committed Fig. 2 includes the panel A
crops of the paper's Fig. 3 under fair use; see LICENSE-CC-BY-4.0). Put your own copy at
source/paper.pdf (needs poppler's pdfimages) to reproduce panel A; without it, rerunning this
script replaces the two pictures with empty placeholders and leaves everything else unchanged.
"""
import os, sys, math, shutil, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE + '/..')
import figstyle as S
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from PIL import Image
from pymol import cmd

AF = 'data/alphafold'
MODELS = {'clk1': 'A0AAU8BD58', 'clk2': 'A0AAU8BDF5', 'takeout': 'Q9VBV3', 'clock': 'A0A9P0IXZ3', 'dmclock': 'O61735'}
pdb = lambda a: f'{AF}/AF-{a}-F1-model_v6.pdb'
missing = [a for a in MODELS.values() if not os.path.exists(pdb(a)) or '\nATOM  ' not in open(pdb(a)).read()]
if missing:
    sys.exit(f'Missing AlphaFold models: {missing}. Download from https://alphafold.ebi.ac.uk/entry/<acc>')

C = S.DOMAIN_COLOURS
DOMS = {  # 3D colouring ranges. Mostly as in data/domain_table.tsv, except bHLH and PAS-A use the PROSITE
          # PS50888 / PS50112 bounds and PAS-B is stopped where PAC starts, so PAC is not painted over
    'clk1':    [('signal', 1, 24), ('takeout', 25, 268)],
    'clk2':    [('signal', 1, 21), ('takeout', 22, 247)],
    'takeout': [('signal', 1, 18), ('takeout', 19, 245)],
    'clock':   [('bhlh', 27, 77), ('pasa', 100, 171), ('pasb', 259, 320), ('pac', 321, 364)],
    'dmclock': [('bhlh', 15, 71), ('pasa', 88, 166), ('pasb', 265, 326), ('pac', 327, 370)],
}
SHOW = {'clk1': 'clk1', 'clk2': 'clk2', 'takeout': 'takeout',
        'clock': 'clock', 'dmclock': 'dmclock'}  # full-length chains, disordered tails included
RENDER_W, RENDER_H, FOV = 1500, 1300, 20.0


def load_all():
    cmd.delete('all')
    for obj, acc in MODELS.items():
        cmd.load(pdb(acc), obj)


# ---- 2) renders: shared orientation within pairs, one camera distance for all -------------
load_all()
cmd.cealign('clk1 and b>70 and name CA', 'takeout and b>70 and name CA')
cmd.cealign('clk1 and b>70 and name CA', 'clk2 and b>70 and name CA')
cmd.cealign('clock and resi 100-364 and name CA', 'dmclock and resi 88-370 and name CA')
for k, v in {'ray_opaque_background': 0, 'orthoscopic': 1, 'field_of_view': FOV, 'depth_cue': 0,
             'cartoon_fancy_helices': 1, 'ray_trace_mode': 1, 'antialias': 2, 'ray_shadows': 0}.items():
    cmd.set(k, v)
cmd.bg_color('white')

cmd.orient('clk1'); cmd.turn('z', -25); ROT_TAKEOUT = cmd.get_view()        # matches the paper's view
cmd.orient('clock and resi 100-364'); cmd.turn('x', -45); ROT_CLOCK = cmd.get_view()  # bHLH + both PAS visible
ROT = {'clk1': ROT_TAKEOUT, 'clk2': ROT_TAKEOUT, 'takeout': ROT_TAKEOUT, 'clock': ROT_CLOCK, 'dmclock': ROT_CLOCK}

# camera distance that fits the largest object; reused for every render => identical scale
dist = 0
for obj in MODELS:
    cmd.set_view(ROT[obj]); cmd.zoom(SHOW[obj], 3)
    dist = max(dist, -cmd.get_view()[11])


def render(obj, png):
    cmd.hide('everything'); cmd.disable('all'); cmd.enable(obj)
    cmd.show('cartoon', SHOW[obj])
    cmd.color(C['other'].replace('#', '0x'), obj)
    for name, s, e in DOMS[obj]:
        cmd.color(C[name].replace('#', '0x'), f'{obj} and resi {s}-{e}')
    cmd.set_view(ROT[obj]); cmd.zoom(SHOW[obj], 3)       # centres on the object
    v = list(cmd.get_view())
    v[9], v[10], v[11] = 0.0, 0.0, -dist                 # same distance for all
    v[15], v[16] = dist - 300, dist + 300                # generous clipping planes
    cmd.set_view(v)
    cmd.png(png, width=RENDER_W, height=RENDER_H, dpi=300, ray=1)


os.makedirs('figures/structures', exist_ok=True)
files = {'clk1': 'AgCLK1_paper_AF.png', 'clk2': 'AgCLK2_paper_AF.png', 'takeout': 'DmTAKEOUT_AF.png',
         'clock': 'AgCLOCK_true_AF.png', 'dmclock': 'DmCLOCK_AF.png'}
for obj, fn in files.items():
    render(obj, f'figures/structures/{fn}')
px_per_A = RENDER_H / (2 * dist * math.tan(math.radians(FOV / 2)))   # orthoscopic scale

PAPER_IMG = 'source/pdf_images/img-002.jpg'      # page 4-5 images of the paper; img-002 = its Fig. 3
if not os.path.exists(PAPER_IMG) and os.path.exists('source/paper.pdf') and shutil.which('pdfimages'):
    os.makedirs('source/pdf_images', exist_ok=True)
    subprocess.run(['pdfimages', '-j', '-f', '4', '-l', '5', 'source/paper.pdf', 'source/pdf_images/img'], check=True)
HAVE_PAPER = os.path.exists(PAPER_IMG)
PAPER_CROPS = {'clk1': (0, 0, 1040, 680), 'clk2': (1040, 0, 1973, 680)}   # top row of the paper's Fig. 3
PAPER_SIZE = {'clk1': (1016, 549), 'clk2': (816, 649)}   # trimmed crop sizes (px), for the placeholders
if HAVE_PAPER:
    for kk, box in PAPER_CROPS.items():
        Image.open(PAPER_IMG).crop(box).save(f'figures/structures/paper_Fig3_Ag{kk.upper()}_crop.png')
else:
    print('NOTE: source/paper.pdf not found; Fig. 2A drawn as placeholders (see script docstring).')


def crop_alpha(path):
    im = Image.open(path).convert('RGBA')
    return im.crop(im.getchannel('A').point(lambda a: 255 if a > 10 else 0).getbbox())


def crop_white(path):
    im = Image.open(path).convert('RGB')
    return im.crop(Image.eval(im.convert('L'), lambda v: 255 if v < 245 else 0).getbbox())


# ---- 3) figure --------------------------------------------------------------------------
S.setup()
FW, X0, GAP = S.FIG_W, 0.2, 0.1
WIDTH = FW - 2 * X0                      # usable width (inches)
cellB = (WIDTH - 2 * GAP) / 3            # three columns in row B
cellC = (WIDTH - GAP) / 2                # two columns in rows A and C

# B and C: one scale (inches per pixel), the largest that fits every model in its column
imgs = {k_: crop_alpha(f'figures/structures/{fn}') for k_, fn in files.items()}
k = min(cellB / max(imgs[o].width for o in ('clk1', 'clk2', 'takeout')),
        cellC / max(imgs[o].width for o in ('clock', 'dmclock')))

# A: the paper's two pictures resized by one common factor (they come from the same image), so they
# keep the size relation they have in the paper; the larger one fills 90% of its column
if HAVE_PAPER:
    pimg = {kk: crop_white(f'figures/structures/paper_Fig3_Ag{kk.upper()}_crop.png') for kk in PAPER_CROPS}
    psize = {kk: im.size for kk, im in pimg.items()}
else:
    pimg, psize = {}, PAPER_SIZE
kp = 0.9 * cellC / max(w for w, h in psize.values())
hA = max(h for w, h in psize.values()) * kp
hB = max(imgs[o].height for o in ('clk1', 'clk2', 'takeout')) * k
hC = max(imgs[o].height for o in ('clock', 'dmclock')) * k

CAP = 0.32                               # caption line above each image
yA = 0.95
y_credit = yA + 0.3 + CAP + hA + 0.2
yB = y_credit + 0.75
yC = yB + 0.3 + CAP + hB + 0.4
ybar = yC + 0.3 + CAP + hC + 0.3
FH = ybar + 0.3 + 0.75

fig = plt.figure(figsize=(FW, FH))
fx = lambda inch: inch / FW            # inches -> figure fraction
fy = lambda inch: 1 - inch / FH        # inches from top -> figure fraction


def place(im, x0, cell_w, ytop, row_h, scale, caption, placeholder=None):
    """Caption centred over a column, then the image centred in the column under it."""
    fig.text(fx(x0 + cell_w / 2), fy(ytop + 0.3 + CAP - 0.1), caption, ha='center', va='baseline',
             fontsize=S.BODY_PT, color=S.INK)
    w, h = (placeholder or im.size)[0] * scale, (placeholder or im.size)[1] * scale
    ax = fig.add_axes([fx(x0 + (cell_w - w) / 2), fy(ytop + 0.3 + CAP + (row_h - h) / 2 + h), fx(w), h / FH])
    if placeholder:
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_linestyle((0, (4, 3))); sp.set_color('0.6')
        ax.text(0.5, 0.5, 'Paper PDF not provided.\nPut your copy at source/paper.pdf\nand rerun to fill this panel.',
                ha='center', va='center', fontsize=8.5, color='0.4', transform=ax.transAxes)
    else:
        ax.imshow(im); ax.axis('off')


S.title(fig, '"AgCLK-1/-2" have a Takeout fold, not a CLOCK fold', y=fy(0.15), x=fx(X0))

# A: the paper's own pictures
S.panel(fig, fx(X0), fy(yA), 'A', 'Structures shown in the paper')
for c, kk in enumerate(('clk1', 'clk2')):
    place(pimg.get(kk), X0 + c * (cellC + GAP), cellC, yA, hA, kp,
          f'Paper’s “AgCLK-{kk[-1]}”', None if HAVE_PAPER else psize[kk])
if HAVE_PAPER:
    S.note(fig, fx(X0), fy(y_credit), 'Reproduced from Liu et al. 2024, Int. J. Biol. Macromol. 254:127777, Fig. 3 '
           '(doi:10.1016/j.ijbiomac.2023.127777);\nfair use for comment. Relative size as published; '
           'not to the scale of B and C.', va='top')

# B: Takeout-fold models
S.panel(fig, fx(X0), fy(yB), 'B', 'AlphaFold models: the Takeout fold')
for c, (obj, name) in enumerate([('clk1', 'Paper\u2019s \u201cAgCLK-1\u201d'), ('clk2', 'Paper\u2019s \u201cAgCLK-2\u201d'), ('takeout', 'Fly Takeout')]):
    place(imgs[obj], X0 + c * (cellB + GAP), cellB, yB, hB, k, name)

# C: CLOCK models
S.panel(fig, fx(X0), fy(yC), 'C', 'AlphaFold models: the CLOCK (bHLH-PAS) fold')
for c, (obj, name) in enumerate([('clock', 'Aphid CLOCK (real)'), ('dmclock', 'Fly CLOCK')]):
    place(imgs[obj], X0 + c * (cellC + GAP), cellC, yC, hC, k, name)

bar_in = 20 * px_per_A * k                       # 20 Angstrom in inches
fig.add_artist(plt.Line2D([fx(X0 + 0.1), fx(X0 + 0.1 + bar_in)], [fy(ybar)] * 2, color=S.INK, lw=2.2))
S.note(fig, fx(X0 + 0.1 + bar_in + 0.08), fy(ybar), '20 Å  (B and C drawn to the same scale)', va='center')

# colour key (one strip for B and C)
ykey = ybar + 0.3
fig.legend(handles=[Patch(fc=C[k_], ec='none', label=l) for k_, l in
                    [('signal', 'Signal peptide'), ('takeout', 'Takeout domain'), ('bhlh', 'bHLH'),
                     ('pasa', 'PAS-A'), ('pasb', 'PAS-B'), ('pac', 'PAC'), ('other', 'Other')]],
           loc='upper left', bbox_to_anchor=(fx(X0), fy(ykey)), ncol=4, handlelength=1.3,
           columnspacing=1.4, labelspacing=0.5, borderaxespad=0)

S.save(fig, 'Fig2_structure_comparison')  # png, pdf and svg; text stays live text (see figstyle)
print('wrote figures/Fig2_structure_comparison.*; px/A =', round(px_per_A, 2))
