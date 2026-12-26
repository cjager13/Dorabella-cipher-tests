#!/usr/bin/env python3
"""
Dorabella_map.py  -  the Dorabella drawn as a path, with a heat map of the squares it revisits.
Idea: Cooper W. Jager, 26 December 2026.

HOW TO RUN
  python Dorabella_map.py --selftest     # a few seconds
  python Dorabella_map.py                # about a minute; pictures, animation and report in map_out

NEEDS  Dorabella_transcription.csv, Dorabella_handtest.py (the notebook key and the river sentence),
Dorabella_three.py and the files it needs, english.txt, numpy, matplotlib and Pillow.

THE RULE  Each symbol is a move. It goes the way the symbol opens, one square for each loop, so three
loops opening up-left mean three squares up-left. A diagonal step counts as one square. A step "goes
back over old ground" when it joins two squares that an earlier step already joined, either way round.

WHAT IT SHOWS  A half-turn (a symbol followed by one opening the opposite way) sends the path back the
way it came, so the known surplus of half-turns becomes visible. This is a picture of that finding, made
after it was known. It is exploratory, has no pass line and is not a decipherment.
"""
import argparse
import datetime
import os
import random
import re
import time
from collections import Counter

import numpy as np

CONSENSUS = {23: 14, 32: 11, 34: 12, 85: 14, 86: 12}          # Hauer et al. 2025, where the CSV differs
MOVE = {1: (0, 1), 2: (1, 1), 3: (1, 0), 4: (1, -1), 5: (0, -1), 6: (-1, -1), 7: (-1, 0), 8: (-1, 1)}
PASSAGES, SEED = 5000, 11
INK, GREY, RED, BLUE = '#1A1A1A', '#6B6B6B', '#A50026', '#1F4E79'


def iso():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')


def load():
    import Dorabella_handtest as HT
    import Dorabella_three as Z
    seq = list(Z.load_seq()[0])
    for n, c in CONSENSUS.items():
        seq[n - 1] = c
    key = dict(HT.KEY)
    key.setdefault('J', key['I'])
    key.setdefault('V', key['U'])
    letters = [c for c in HT.MESSAGE if c != ' ']
    return seq, letters, key


def walk(symbols, start=(0, 0)):
    """Every square the path stands on, in order, the start included."""
    p = [start]
    for c in symbols:
        dx, dy = MOVE[c % 10]
        for _ in range(c // 10):
            p.append((p[-1][0] + dx, p[-1][1] + dy))
    return p


def back(p):
    """For each step, True if an earlier step already joined the same two squares."""
    seen, out = set(), []
    for a, b in zip(p, p[1:]):
        e = frozenset((a, b))
        out.append(e in seen)
        seen.add(e)
    return out


def facts(symbols):
    p = walk(symbols)
    b = back(p)
    return dict(steps=len(b), squares=len(set(p)), back=sum(b), share=100 * sum(b) / len(b), hot=max(Counter(p).values()))


# ============================================================== still pictures
def limits(p):
    a = np.array(p)
    return a.min(0) - 1, a.max(0) + 1


def heat(ax, p, lo, hi, vmax, size, ones=True):
    c = Counter(p)
    g = np.full((hi[1] - lo[1] + 1, hi[0] - lo[0] + 1), np.nan)
    for (x, y), v in c.items():
        g[y - lo[1], x - lo[0]] = v
    ax.imshow(g, origin='lower', extent=(lo[0] - .5, hi[0] + .5, lo[1] - .5, hi[1] + .5), cmap='YlOrRd', vmin=0, vmax=vmax)
    for (x, y), v in c.items():
        if v > 1 or ones:
            ax.text(x, y, str(v), ha='center', va='center', fontsize=size, color='white' if v >= .62 * vmax else 'black')
    frame(ax, lo, hi)


def frame(ax, lo, hi):
    ax.set_aspect('equal')
    ax.set_xlim(lo[0] - .5, hi[0] + .5)
    ax.set_ylim(lo[1] - .5, hi[1] + .5)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color('#DDDDDD')


def ends(ax, a, b, size):
    ax.plot(*a, 'o', ms=size, mfc='none', mec='black', mew=1.9, zorder=6)
    ax.plot(*b, 's', ms=size, mfc='none', mec='black', mew=1.9, zorder=6)


def arrows(ax, symbols, pos, colors, first=1):
    for k, c in enumerate(symbols):
        n, g = c // 10, np.array(MOVE[c % 10], float)
        u = g / np.hypot(*g)
        off = np.array([u[1], -u[0]]) * .13
        a, b = np.array(pos) + off + u * .1, np.array(pos) + n * g + off - u * .1
        ax.annotate('', xy=b, xytext=a, zorder=3, arrowprops=dict(arrowstyle='-|>', color=colors[k], lw=2.1, shrinkA=0, shrinkB=0, mutation_scale=12))
        if k == 0 or (k + first) % 5 == 0:
            ax.text(*(a + (b - a) * .45 + off * 2), str(k + first), ha='center', va='center', fontsize=10, zorder=5,
                    bbox=dict(boxstyle='round,pad=.05', fc='white', ec='none', alpha=.8))
        pos = (pos[0] + n * MOVE[c % 10][0], pos[1] + n * MOVE[c % 10][1])
    return pos


def pictures(seq, river, shares, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12, 'axes.titlelocation': 'left', 'axes.titlesize': 13})
    cm = plt.get_cmap('viridis')
    lines = [seq[:29], seq[29:60], seq[60:]]
    # the three lines
    paths = [walk(s) for s in lines]
    lims = [limits(p) for p in paths]
    wide = max(h[0] - l[0] for l, h in lims)
    tall = [int(h[1] - l[1]) for l, h in lims]
    fig, ax = plt.subplots(3, 2, figsize=(13, 13 * sum(tall) / (2 * wide) + 2), layout='constrained', gridspec_kw=dict(height_ratios=tall))
    for r, (s, p, (lo, hi)) in enumerate(zip(lines, paths, lims)):
        lo = np.array([lo[0] - (wide - hi[0] + lo[0]) // 2, lo[1]])
        hi = np.array([lo[0] + wide, hi[1]])
        frame(ax[r, 0], lo, hi)
        end = arrows(ax[r, 0], s, (0, 0), [cm(.85 * k / len(s)) for k in range(len(s))])
        heat(ax[r, 1], p, lo, hi, 7.3, 10)
        for a, z in zip(ax[r], (13, 18)):
            ends(a, (0, 0), end, z)
        f = facts(s)
        ax[r, 0].set_title(f"Line {r + 1}: the path of {len(s)} symbols, every 5th numbered")
        ax[r, 1].set_title(f"Line {r + 1}: visits to each square ({f['steps']} steps on {f['squares']} squares)")
    fig.supxlabel("Circle = start, square = finish. Each symbol moves the way it opens, one square per loop.", fontsize=12)
    fig.savefig(os.path.join(out, 'dorabella_three_lines.png'), dpi=130)
    plt.close(fig)
    # all three joined
    p = walk(seq)
    lo, hi = limits(p)
    fig, ax = plt.subplots(1, 2, figsize=(16, 8.2 * (hi[1] - lo[1]) / (hi[0] - lo[0]) + 1), layout='constrained')
    frame(ax[0], lo, hi)
    pos, first = (0, 0), 1
    for r, (s, c) in enumerate(zip(lines, ('#0072B2', '#D55E00', '#009E73'))):
        if r:
            ax[0].plot(*pos, 'D', ms=10, mfc='white', mec=c, mew=2.2, zorder=6)
        pos = arrows(ax[0], s, pos, [c] * len(s), first)
        ax[0].plot([], [], color=c, lw=3, label=f"Line {r + 1}, symbols {first}-{first + len(s) - 1}")
        first += len(s)
    ax[0].legend(frameon=False, loc='upper right')
    heat(ax[1], p, lo, hi, 8.3, 10)
    for a in ax:
        ends(a, (0, 0), pos, 15)
    f = facts(seq)
    ax[0].set_title("All three lines joined (diamond = new line)")
    ax[1].set_title(f"Visits to each square: {f['steps']} steps on {f['squares']} squares")
    fig.savefig(os.path.join(out, 'dorabella_joined_map.png'), dpi=120)
    plt.close(fig)
    # beside English
    both = [walk(seq), walk(river)]
    lims = [limits(q) for q in both]
    size = np.max([h - l for l, h in lims], axis=0)
    top = 14 * size[1] / (2 * size[0])
    fig = plt.figure(figsize=(14, top + 4.4), layout='constrained')
    gs = fig.add_gridspec(2, 2, height_ratios=[top, 3.4])
    for k, (q, (lo, hi), name) in enumerate(zip(both, lims, ("The Dorabella", "\u201cWe walked by the river\u2026\u201d in Elgar\u2019s notebook key"))):
        a = fig.add_subplot(gs[0, k])
        lo = (lo + hi - size) // 2
        heat(a, q, lo, lo + size, 8.3, 10, ones=False)
        ends(a, (0, 0), q[-1], 15)
        f = facts([seq, river][k])
        a.set_title(f"{name}\n{f['steps']} steps on {f['squares']} squares; {f['back']} steps ({f['share']:.0f}%) go back over old ground")
    a = fig.add_subplot(gs[1, :])
    a.hist(shares, bins=np.arange(0, 46, 1.5), color='#BFC9D1', edgecolor='white')
    t = a.get_ylim()[1]
    a.set_ylim(0, t * 1.18)
    for v, l, c, y in ((facts(seq)['share'], "The Dorabella", RED, .42), (facts(river)['share'], "The river sentence", BLUE, 1.07)):
        a.plot([v, v], [0, t * (y - .06)], color=c, lw=2.6)
        a.text(v, t * y, l, ha='center', va='center', color=c, fontsize=14)
    a.set_xlim(0, 45)
    a.spines[['top', 'right']].set_visible(False)
    a.set_xlabel("Steps that go back over old ground (% of all steps)")
    a.set_ylabel("English passages")
    a.set_title(f"Where both fall among {len(shares):,} passages of ordinary English, 87 letters each, same key")
    fig.savefig(os.path.join(out, 'dorabella_vs_english_heatmap.png'), dpi=130)
    plt.close(fig)


# ============================================================== the animation
def frames(seq, river, letters, average):
    """One picture per step, both paths together, then a closing picture."""
    import matplotlib
    from PIL import Image, ImageDraw, ImageFont
    folder = os.path.join(matplotlib.get_data_path(), 'fonts', 'ttf')

    def font(size, bold=False):
        return ImageFont.truetype(os.path.join(folder, 'DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf'), size)
    f16, f20, f24, f30, f34 = font(17), font(20), font(24, True), font(30, True), font(34, True)
    cmap = matplotlib.colormaps['YlOrRd']
    shade = [tuple(int(255 * v) for v in cmap(min(k, 8) / 8.3)[:3]) for k in range(20)]
    W, HI, CELL, PW, PH, TOP = 1280, 720, 14, 602, 392, 128

    def glyph(code, box=66):
        """The symbol itself, drawn large and shrunk for smooth edges."""
        n, d = divmod(code, 10)
        t = np.radians({1: 90, 2: 45, 3: 0, 4: -45, 5: -90, 6: -135, 7: 180, 8: 135}[d])
        u, k = np.array([np.cos(t), np.sin(t)]), 4
        v = np.array([-u[1], u[0]])
        a = np.linspace(0, np.pi, 20)
        q = np.concatenate([[v * (2 * (i - (n - 1) / 2) - np.cos(x)) - u * np.sin(x) + u * .5 for x in a] for i in range(n)])
        im = Image.new('L', (box * k, box * k), 255)
        pts = [(box * k / 2 + x * 9 * k, box * k / 2 - y * 9 * k) for x, y in q]
        ImageDraw.Draw(im).line(pts, fill=20, width=4 * k, joint='curve')
        return im.resize((box, box), Image.LANCZOS).convert('RGB')
    art = {c: glyph(c) for c in set(seq) | set(river)}
    sides = []
    for k, (s, name) in enumerate(((seq, "The Dorabella"), (river, "English: \u201cWe walked by the river\u2026\u201d"))):
        p = walk(s)
        lo, hi = limits(p)
        cols, rows = PW // CELL, PH // CELL
        lo = np.array([(lo[0] + hi[0] - cols + 1) // 2, (lo[1] + hi[1] - rows + 1) // 2])
        owner = [i for i, c in enumerate(s) for _ in range(c // 10)]
        sides.append(dict(s=s, p=p, back=back(p), lo=lo, rows=rows, owner=owner, name=name, x=25 + k * 628, color=(RED, BLUE)[k]))
    longest = max(len(d['p']) for d in sides) - 1
    for t in range(longest + 1):
        last = t == longest
        im = Image.new('RGB', (W, HI), 'white')
        d = ImageDraw.Draw(im)
        d.text((25, 18), "Each symbol is a move: the way it opens, one square per loop", font=f30, fill=INK)
        for z in sides:
            n = min(t, len(z['p']) - 1)
            x0, trail = z['x'], z['p'][:n + 1]
            d.text((x0, 84), z['name'], font=f24, fill=z['color'])
            d.rectangle((x0, TOP, x0 + PW, TOP + PH), outline='#D0D0D0')

            def corner(q):
                return x0 + (q[0] - z['lo'][0]) * CELL, TOP + PH - (q[1] - z['lo'][1] + 1) * CELL
            for q, v in Counter(trail).items():
                x, y = corner(q)
                d.rectangle((x, y, x + CELL - 1, y + CELL - 1), fill=shade[v])
            x, y = corner(trail[0])
            d.ellipse((x - 3, y - 3, x + CELL + 2, y + CELL + 2), outline='black', width=2)
            x, y = corner(trail[-1])
            d.rectangle((x - 3, y - 3, x + CELL + 2, y + CELL + 2), outline='black', width=3)
            i = z['owner'][min(n, len(z['owner']) - 1)]
            b = sum(z['back'][:n])
            y = TOP + PH + 14
            if not last:
                im.paste(art[z['s'][i]], (x0, y))
                d.rectangle((x0, y, x0 + 66, y + 66), outline='#D0D0D0')
                label = f"symbol {i + 1} of 87" + (f", letter {letters[i]}" if z['s'] is river else "")
                d.text((x0 + 80, y + 2), label, font=f20, fill=INK)
                d.text((x0 + 80, y + 34), f"{n} steps, {b} back over old ground", font=f20, fill=INK)
            else:
                share = 100 * b / n
                d.text((x0, y), f"{share:.0f}% back over old ground", font=f34, fill=z['color'])
                d.text((x0, y + 44), f"{b} of {n} steps; hottest square visited {max(Counter(trail).values())} times", font=f20, fill=INK)
            d.rectangle((x0, y + 86, x0 + PW, y + 104), fill='#EEEEEE')
            d.rectangle((x0, y + 86, x0 + PW * b / 70, y + 104), fill=z['color'])
        note = "Bars: steps back over old ground so far. Darker squares have been visited more often." if not last else \
            f"{PASSAGES:,} English passages in the same key go back over {average:.0f}% of their steps on average."
        d.text((25, HI - 42), note, font=f20 if last else f16, fill=INK if last else GREY)
        yield im, last


def animation(seq, river, letters, average, out):
    from PIL import Image
    pics = [im for im, _ in frames(seq, river, letters, average)]
    import matplotlib
    heatmap = matplotlib.colormaps['YlOrRd']                               # one exact palette for the whole film
    flat = [(255, 255, 255), (208, 208, 208), (238, 238, 238), (0, 0, 0)]
    flat += [tuple(int(255 * v) for v in heatmap(k / 8.3)[:3]) for k in range(1, 9)]
    for c in (INK, GREY, RED, BLUE):
        rgb = [int(c[i:i + 2], 16) for i in (1, 3, 5)]
        flat += [tuple(round(255 + (v - 255) * k / 16) for v in rgb) for k in range(1, 17)]
    pal = Image.new('P', (1, 1))
    pal.putpalette([v for c in flat for v in c] + [255] * (768 - 3 * len(flat)))
    small = [p.quantize(palette=pal, dither=Image.Dither.NONE) for p in pics]
    wait = [900] + [120] * (len(small) - 2) + [6000]
    small[0].save(os.path.join(out, 'dorabella_vs_english.gif'), save_all=True, append_images=small[1:], duration=wait, loop=0, optimize=False)
    return len(pics), sum(wait) / 1000


# ============================================================== main
def selftest():
    assert walk([13, 17]) == [(0, 0), (1, 0), (0, 0)] and back(walk([13, 17])) == [False, True]
    assert walk([32])[-1] == (3, 3) and back(walk([32, 26])) == [False] * 3 + [True] * 2
    assert facts([13, 11, 17, 15]) == dict(steps=4, squares=4, back=0, share=0.0, hot=2)
    print("  moves, doubling back and counts: ok")
    seq, letters, key = load()
    assert len(seq) == 87 and len(letters) == 87 and seq[31] == 11 and seq[22] == 14
    assert sum(abs(a % 10 - b % 10) == 4 for a, b in zip(seq, seq[1:])) == 27
    print("  the Dorabella: 87 symbols, consensus reading, 27 half-turns: ok")
    river = [key[c] for c in letters]
    assert len(walk(river)) == 1 + sum(c // 10 for c in river)
    print("  the river sentence: 87 letters: ok")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--out', default='map_out')
    ap.add_argument('--corpus', default='english.txt')
    args = ap.parse_args()
    begin, t0 = iso(), time.time()
    print(f"START {begin}")
    if args.selftest:
        selftest()
    else:
        seq, letters, key = load()
        river = [key[c] for c in letters]
        with open(args.corpus, encoding='utf-8', errors='ignore') as fh:
            text = [key[c] for c in re.sub('[^A-Z]', '', fh.read().upper())]
        rng = random.Random(SEED)
        eng = [facts(text[i:i + 87]) for i in (rng.randrange(len(text) - 87) for _ in range(PASSAGES))]
        shares = np.array([e['share'] for e in eng])
        os.makedirs(args.out, exist_ok=True)
        L = ["DORABELLA MAP REPORT (exploratory; no pass line)", f"started {begin}", "",
             "                       steps  squares  back over old ground   hottest square"]
        for name, f in (("The Dorabella", facts(seq)), ("  line 1", facts(seq[:29])), ("  line 2", facts(seq[29:60])),
                        ("  line 3", facts(seq[60:])), ("The river sentence", facts(river))):
            L.append(f"{name:<22}{f['steps']:>6}{f['squares']:>9}{f['back']:>9} ({f['share']:4.1f}%){f['hot']:>17}")
        L.append(f"{'English, average':<22}{np.mean([e['steps'] for e in eng]):>6.0f}{np.mean([e['squares'] for e in eng]):>9.0f}"
                 f"{np.mean([e['back'] for e in eng]):>9.0f} ({shares.mean():4.1f}%){np.mean([e['hot'] for e in eng]):>17.1f}")
        d = facts(seq)['share']
        L += ["", f"English = {PASSAGES:,} passages of 87 letters from {args.corpus} in Elgar's notebook key.",
              f"Passages that go back over as large a share as the Dorabella: {(shares >= d - 1e-9).sum()} of {PASSAGES:,}."]
        pictures(seq, river, shares, args.out)
        n, secs = animation(seq, river, letters, shares.mean(), args.out)
        L += [f"Animation: {n} pictures, {secs:.0f} seconds, repeats.", "", f"finished {iso()}"]
        report = '\n'.join(L) + '\n'
        with open(os.path.join(args.out, 'report.txt'), 'w', encoding='utf-8') as fh:
            fh.write(report)
        with open(os.path.join(args.out, 'log.txt'), 'a', encoding='utf-8') as fh:
            fh.write(f"START {begin}\npictures and animation written\nEND   {iso()}\n")
        print(report + f"files in {args.out}")
    print(f"START {begin}\nEND   {iso()}   ({time.time() - t0:.1f}s)")


if __name__ == '__main__':
    main()
