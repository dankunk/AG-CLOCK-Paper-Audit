"""Figure 3: independent evidence (portrait, blog/mobile friendly; details in figures/FIGURE_LEGENDS.md).
A) Which signature domains each protein contains: HMMER (pyhmmer hmmscan) with Pfam gathering
   thresholds. Filled dot = domain found; grey dot = not found. PAS / PAS_3 / PAS_11 are pooled
   as "PAS"; TIMELESS / TIMELESS_C are pooled as "TIMELESS".
B) Where the dsAgCLK-1 RNAi trigger lands: exact 21-mer matches per A. gossypii transcript.
Inputs come from scripts/hmmer_analysis.py and scripts/primer_dsrna_check.py.
"""
import csv, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import figstyle as S
import matplotlib.pyplot as plt

os.chdir(HERE + '/..')
rows = list(csv.DictReader(open('data/hmmscan_selected_pfam.tsv'), delimiter='\t'))
prots = ['AgCLK-1_paper', 'AgCLK-2_paper', 'DmTAKEOUT', 'AgCLOCK_true', 'DmCLOCK',
         'AgTIM-1_paper', 'MmTIPIN', 'AgTIM-2_paper', 'DmTIMEOUT', 'MmTIMELESS', 'AgTIM_true', 'DmTIM']
labels = {'AgCLK-1_paper': 'AgCLK-1 (paper)', 'AgCLK-2_paper': 'AgCLK-2 (paper)', 'DmTAKEOUT': 'Fly Takeout',
          'AgCLOCK_true': 'Aphid CLOCK (real)', 'DmCLOCK': 'Fly CLOCK', 'AgTIM-1_paper': 'AgTIM-1 (paper)',
          'MmTIPIN': 'Mouse TIPIN', 'AgTIM-2_paper': 'AgTIM-2 (paper)', 'DmTIMEOUT': 'Fly TIMEOUT',
          'MmTIMELESS': 'Mouse TIMELESS', 'AgTIM_true': 'Aphid TIMELESS (real)', 'DmTIM': 'Fly TIMELESS (clock)'}
# column -> (Pfam models pooled into it, colour as in Fig. 1)
COLS = [('bHLH', ['HLH'], '#1F5FA8'), ('PAS', ['PAS', 'PAS_3', 'PAS_11'], '#2A9D8F'),
        ('Takeout', ['JHBP'], '#E8871E'), ('TIPIN', ['Swi3'], '#8C5A2B'),
        ('TIMELESS', ['TIMELESS', 'TIMELESS_C'], '#7B4FA0')]
found = {(r['query'], c[0]) for r in rows for c in COLS if r['pfam_name'] in c[1]}

hits, clock_hits = [], None
for line in open('logs/primer_dsrna_check.log'):
    c = re.match(r'Hits on true Clock transcripts: (\d+)', line)
    if c:
        clock_hits = int(c.group(1))
    m = re.match(r'\s+(\d+) (XM_\S+|NM_\S+|XR_\S+)\s+(.*)', line)
    if m:
        hits.append((int(m.group(1)), m.group(2), m.group(3)))

S.setup()
fig = plt.figure(figsize=(S.FIG_W, 9.8))
S.title(fig, '"AgCLK-1" is a Takeout gene, not CLOCK')

# A: presence / absence dot matrix
S.panel(fig, 0.03, 0.915, 'A', 'Which domains does each protein have?')
ax = fig.add_axes([0.36, 0.415, 0.60, 0.43])
n = len(prots)
for i, p in enumerate(prots):
    for j, (name, _, col) in enumerate(COLS):
        if (p, name) in found:
            ax.scatter(j, i, s=250, color=col, zorder=3, linewidths=0)
        else:
            ax.scatter(j, i, s=18, color='#CFCFCF', zorder=2, linewidths=0)
ax.set_xlim(-0.6, len(COLS) - 0.4); ax.set_ylim(n - 0.5, -0.6)
ax.set_xticks(range(len(COLS)), [c[0] for c in COLS], fontsize=S.BODY_PT, color=S.INK)
ax.xaxis.tick_top(); ax.tick_params(length=0)
ax.set_yticks(range(n), [labels[p] for p in prots], fontsize=S.BODY_PT)
for t, p in zip(ax.get_yticklabels(), prots):
    t.set_color(S.INK)
    if p.endswith('_paper'):
        t.set_color(S.PAPER); t.set_fontweight('bold')
    elif p.endswith('_true'):
        t.set_color(S.TRUE); t.set_fontweight('bold')
for s in ax.spines.values():
    s.set_visible(False)
ax.axhline(4.5, color=S.RULE, lw=0.9)
for i in range(n):
    ax.axhline(i, color='#F0F0F0', lw=0.6, zorder=1)
# key
kx = fig.add_axes([0.36, 0.375, 0.6, 0.02]); kx.axis('off'); kx.set_xlim(-0.4, 10); kx.set_ylim(-1, 1)
kx.scatter([0.15], [0], s=110, color=S.SUB, linewidths=0); kx.text(0.45, 0, 'found', va='center', fontsize=S.TICK_PT, color=S.SUB)
kx.scatter([2.0], [0], s=18, color='#CFCFCF', linewidths=0); kx.text(2.3, 0, 'not found', va='center', fontsize=S.TICK_PT, color=S.SUB)

# B: RNAi trigger targets
S.panel(fig, 0.03, 0.285, 'B', 'What does the RNAi actually hit?')
ax2 = fig.add_axes([0.36, 0.075, 0.52, 0.165])
names = ['Takeout gene\n(= AgCLK-1)', 'Aphid Clock gene\n(real)']
vals = [hits[0][0], clock_hits]
ax2.barh(range(2), vals, color=['#E8871E', S.TRUE], height=0.55)
ax2.set_yticks(range(2), names, fontsize=S.BODY_PT)
for t, c in zip(ax2.get_yticklabels(), [S.INK, S.TRUE]):
    t.set_color(c)
ax2.get_yticklabels()[1].set_fontweight('bold')
for i, v in enumerate(vals):
    ax2.text(v + 10, i, str(v), va='center', fontsize=S.BODY_PT + 1, fontweight='bold', color=S.INK)
ax2.set_xlim(0, 560); ax2.set_ylim(1.6, -0.6)
ax2.set_xlabel('Matching 21-letter stretches')
ax2.tick_params(axis='y', length=0)
ax2.spines[['top', 'right']].set_visible(False)

S.save(fig, 'Fig3_hmmer_and_rnai_evidence')
print('wrote figures/Fig3_hmmer_and_rnai_evidence.*')
