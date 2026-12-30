"""Rebuild the two GitHub figures from the proof tables and static checks.

Adapted from Ravi Bajaj's Hodge Lab idea atlas (pinned in LEDGER.md).
Source bindings track changes. The rendering checks do not verify proofs.
"""
import argparse
import hashlib
import json
from math import exp
from pathlib import Path

from check_limits import bridge_signal
from su_checks import trace_moments, tail_bound

ROOT = Path(__file__).resolve().parent
INK, MUTED, PAPER = '#17323B', '#53666D', '#FAFAF5'
TEAL, PURPLE, GOLD, CORAL = '#166A70', '#7967AA', '#9B712A', '#B94D42'
RULE = '#D8E0DA'
ORDERS = ['SMR', 'SRM', 'MSR', 'MRS', 'RSM', 'RMS']
STARTS = {
    'Gibbs conditioned on $Q=0$': 'Gibbs, Q = 0',
    'Consistent bounded tilt, dyadic grids': 'Bounded tilt *',
    'All links identity, dyadic grids': 'Identity links *',
    r'Literal lattice $Q=1$, $N\ge3$': 'Gibbs, Q = 1  (N ≥ 3)',
}
NOTES = ['README.md', 'SU.md', 'SU-DYNAMICS.md', 'SU-DEFECT.md', 'TORUS.md', 'UNIFORM.md']
CHECKS = ['su_checks.py', 'su-results.txt', 'check_limits.py', 'results.txt']


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(name):
    return (ROOT / name).read_text(encoding='utf-8')


def table(text, heading):
    """Find one specific Markdown table. Preserve the original labels and order."""
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith('| ' + heading + ' |'))
    rows = []
    for line in lines[start:]:
        if not line.startswith('|'):
            break
        rows.append([item.strip() for item in line.strip('|').split('|')])
    return rows[0], rows[2:]


def su_rows(text):
    header, rows = table(text, 'Initial law')
    if header[1:] != ORDERS or [row[0] for row in rows] != list(STARTS):
        raise ValueError('Review the SU(N) order or start labels before publishing.')
    result = []
    for name, *marks in rows:
        if len(marks) != len(ORDERS) or not set(marks) <= {'✓', '—'}:
            raise ValueError(f'Unrecognized proof status for {name}')
        result.append({'start': name, 'covered': [mark == '✓' for mark in marks]})
    return result


def determinant_row():
    header, rows = table(read('README.md'), 'First → second → last')
    letters = {'equilibrium': 'S', 'refinement': 'M', 'rank': 'R'}
    codes = [''.join(letters[k.lower()] for k in row[0].split(' → ')) for row in rows]
    expected = ['$0$'] * 2 + [r'$e^{-3\tau/32}$'] * 4
    if (header[-1] != 'Torus, initial charge 1' or codes != ORDERS
            or [row[-1] for row in rows] != expected):
        raise ValueError('Review the U(N) determinant table before publishing.')
    signal = f'{bridge_signal(8).imag:.8f}'
    if signal != f'{exp(-3/4):.8f}' or ['Q=1', 'imaginary', '0.00000000', signal] not in [
            line.split() for line in read('results.txt').splitlines()]:
        raise ValueError('Bridge prediction disagrees with the reference output.')
    return [0.0 if cell == '$0$' else float(signal) for cell in expected]


def finite_checks():
    rows = []
    for n in (2, 3, 4, 6, 8):
        mean, moment = trace_moments(n)
        tilted = mean + (moment - mean**2) / 4
        rows.append([n, f'{mean:.8f}', f'{tilted:.8f}', f'{tail_bound(n):.2e}'])
    lines = read('su-results.txt').splitlines()
    if [line.split() for line in lines[2:7]] != [list(map(str, row)) for row in rows]:
        raise ValueError('Character sums disagree with su-results.txt.')
    return [dict(rank=n, gibbs=float(g), tilted=float(t), moment_tail=float(err))
            for n, g, t, err in rows]


def evidence():
    return {
        'tau': 8, 'fraction': 0.25, 'orders_first_to_last': ORDERS,
        'SU_normalized_trace': su_rows(read('SU.md')),
        'covered_value': round(exp(-1), 8),
        'U_imaginary_determinant_Q1': determinant_row(),
        'false_means': 'Unresolved in these notes. No alternative limit is asserted.',
        'outer_height': 14, 'SU_static_checks': finite_checks(),
        'source_lf_sha256': {name: digest(read(name).encode()) for name in
                             NOTES + CHECKS + ['plot_atlas.py']},
    }


def canvas(plt, height):
    width = 880
    fig = plt.figure(figsize=(width/72, height/72), facecolor=PAPER)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.axis('off')

    def text(x, y, s, size=19, color=INK, bold=False, align='left'):
        ax.text(x, y, s, fontsize=size, color=color, va='center', ha=align,
                weight='bold' if bold else 'normal')
    return fig, ax, text


def tile(ax, x, y, w, h, color, radius=7):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, linewidth=0, facecolor=color,
                               boxstyle=f'round,pad=0,rounding_size={radius}'))


def orders_figure(plt, data):
    fig, ax, text = canvas(plt, 697)
    text(34, 35, 'Quarter-area loop on the torus', 30, INK, True)
    text(846, 35, 'τ = 8', 24, TEAL, True, 'right')
    text(35, 79, 'Read each order from left to right.', 18, MUTED)
    for x, code, desc in [(35, 'S', 'Equilibrium'), (295, 'M', 'Mesh refinement'),
                          (627, 'R', 'Large rank')]:
        tile(ax, x, 109, 36, 36, INK)
        text(x+18, 127, code, 21, 'white', True, 'center')
        text(x+48, 127, desc, 19, INK, True)

    text(35, 192, 'SU(N)   Normalized trace', 23, INK, True)
    text(473, 192, '✓  ' + format(data['covered_value'], '.5f'), 19, TEAL, True)
    text(657, 192, '?  Unresolved', 19, CORAL, True)
    ax.plot([35, 845], [221, 221], color=RULE, lw=1.4)
    centers = [354, 438, 536, 620, 718, 802]
    text(35, 251, 'Initial law', 18, MUTED, True)
    for x, code in zip(centers, data['orders_first_to_last']):
        text(x, 251, code, 18, INK, True, 'center')
    for j, row in enumerate(data['SU_normalized_trace']):
        y = 297 + j*54
        text(35, y, STARTS[row['start']], 19, INK)
        for x, yes in zip(centers, row['covered']):
            tile(ax, x-39, y-23, 78, 46, '#D9ECE7' if yes else '#F8E5DC')
            text(x, y, '✓' if yes else '?', 24, TEAL if yes else CORAL, True, 'center')
    text(35, 511, '* Dyadic grids. The tilt is consistent across refinements.', 17, MUTED)
    ax.plot([35, 845], [542, 542], color=RULE, lw=1.4)
    text(35, 581, 'U(N)   Imaginary part of the determinant', 23, INK, True)
    text(35, 645, 'Gibbs, Q = 1', 19, INK, True)
    values = data['U_imaginary_determinant_Q1']
    for j, first in enumerate(('S', 'M', 'R')):
        x = (centers[2*j] + centers[2*j+1])/2
        v = values[2*j]
        tile(ax, x-81, 611, 162, 70, '#E6E1F1' if not v else '#F3E8CB')
        text(x, 630, first + ' first', 16, INK, False, 'center')
        text(x, 658, f'{v:.5f}' if v else '0', 22, INK, True, 'center')
    return fig


def rank_figure(plt, data):
    fig, ax, text = canvas(plt, 525)
    text(35, 36, 'How much does the tilt move the starting mean?', 26, INK, True)
    text(35, 78, 'SU(N)   ·   Mean normalized real trace   ·   Quarter-area square   ·   τ = 8', 18, MUTED)
    rows = data['SU_static_checks']
    chart = fig.add_axes([.117, .186, .825, .535], facecolor=PAPER)
    chart.set_xlim(1.7, 8.3)
    chart.set_ylim(.35, .535)
    chart.set_xticks([r['rank'] for r in rows])
    chart.set_yticks([.36, .40, .44, .48, .52])
    chart.tick_params(labelsize=16, length=0, colors=MUTED, pad=10)
    chart.grid(axis='y', color=RULE, linewidth=1)
    for side in chart.spines.values():
        side.set_visible(False)
    for x, field, label, color, marker in [(45, 'gibbs', 'Gibbs', TEAL, 'o'),
                                           (235, 'tilted', 'Tilted start', PURPLE, 'D')]:
        ax.plot(x, 123, marker=marker, ms=10, color=color)
        text(x+20, 123, label, 18, INK, True)
        chart.plot([r['rank'] for r in rows], [r[field] for r in rows],
                   color=color, marker=marker, lw=2, ms=9, mec=PAPER, mew=1.2)
    chart.axhline(data['covered_value'], color=GOLD, ls=(0, (4, 3)), lw=2)
    ax.plot([460, 505], [123, 123], color=GOLD, ls=(0, (4, 3)), lw=2)
    text(519, 123, f"Common limit   {data['covered_value']:.5f}", 18, INK, True)
    text(466, 480, 'Rank N', 18, INK, True, 'center')
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--svg', action='store_true', help='also export scalable figures')
    args = parser.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none',
                         'svg.hashsalt': 'yang-mills-atlas-v1'})
    data = evidence()
    images = {}
    for stem, draw in [('limit-atlas', orders_figure), ('finite-rank', rank_figure)]:
        fig = draw(plt, data)
        png = ROOT / (stem + '.png')
        fig.savefig(png, dpi=180, facecolor=PAPER)
        images[png.name] = digest(png.read_bytes())
        if args.svg:
            fig.savefig(ROOT / (stem + '.svg'), facecolor=PAPER, metadata={'Date': None})
        plt.close(fig)
    data['png_sha256'] = images
    (ROOT / 'plot-data.json').write_text(json.dumps(data, indent=2, ensure_ascii=False)
                                          + '\n', encoding='utf-8', newline='\n')


if __name__ == '__main__':
    main()
