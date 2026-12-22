#!/usr/bin/env python3
"""
Dorabella FLAG tests: the eight spokes of the Union Flag, and the colour cycle
red, white, blue, white (, red) as a rule of the cipher.

Needs Dorabella_keywords.py (for the English model, reading orders and pair-preserving copies),
numpy, english.txt and Dorabella_transcription.csv, all in the same folder.

  python Dorabella_flag.py --selftest
  python Dorabella_flag.py                     # all five families, results in flag_out/
  python Dorabella_flag.py --only F2B F3B      # some families
  python Dorabella_flag.py --report-only

Ctrl+C any time; the same command resumes from flag_out/state.json.

WHY (Cooper's idea, 20 Dec 2026)
  The Union Flag has eight spokes: the red cross of St George on the four arms (up, right, down,
  left) and the counterchanged red-and-white saltire on the four diagonals, on a blue field. Its
  only symmetry is the half-turn: turned 180 degrees it is unchanged, mirrored it is upside
  down. The Dorabella's one firm oddity is half-turned neighbours. Read along a spoke and the
  colours go red, white, blue, white, red, and repeat. Three readings of that idea:
    1. colour belongs to the DIRECTION: the key is laid out by the flag (cross arms, then
       diagonals) instead of round the clock as in Elgar's notebook;
    2. colour belongs to the LOOPS: the loop count runs through a red-white-blue-white cycle
       that has to be taken off before the key is applied;
    3. colour is a CYCLE ALONG THE MESSAGE: each symbol's colour (red, white, blue, white, ...)
       says how that symbol was turned or mirrored.
  Readings 2 and 3 leave the directions' neighbour structure largely in place, so unlike
  Vigenere-type ciphers they can coexist with the half-turn habit (reading 3 can create it).

PRE-REGISTERED (frozen 20 Dec 2026, before any run on the cipher; five families, so the line is
p < 0.05/5 = 0.01)
  Colour cycles: RWBW (period 4) and RWBWR (period 5), every starting phase, running through
  the text or restarting at each line, in each of the 5 reading orders (written order of the
  reading, as in all earlier tests).
  F1  FLAG LAYOUT KEYS, no search. Elgar's eight letter-triples (ABC ... XYZ) laid onto the
      spokes in flag order: four triples on the cross arms, four on the diagonals (either set
      first), each set starting at any of its four spokes, clockwise or anticlockwise, loops 1-2-3
      or 3-2-1 within a triple (256 layouts). Alphabets: plain, and the keyword alphabets of
      FLAG_WORDS (keyword first, rest from A). Statistic: best quadgram score.
  F2A LOOP CYCLE, notebook key, no search. Each colour adds 0, 1 or 2 to the loop count (mod 3,
      all 6 assignments); the cycle is taken off, then the notebook key read. Best score.
  F2B LOOP CYCLE, any key. As F2A with any one-symbol-one-letter key (loop shifts up to a
      constant, which the key absorbs): every configuration gets a quick climb, the best --keep
      a full one (16 restarts x 20 kicks of steepest-ascent letter swaps).
  F3A COLOUR = TURN, notebook key, no search. Each colour is one of 16 symbol transforms (8 turns
      x mirrored or not; 16^3 = 4,096 settings per cycle configuration). Best score.
  F3B COLOUR = TURN, any key. As F3A with any key (red left as drawn, since the key absorbs it:
      256 settings per configuration): ranked without a key (index of coincidence and repeats),
      the top 60 get a quick climb, the best --keep a full one.
  Every family: compared with pair-preserving copies (main) and plain shuffles put through the
  identical search; power from planted English (last 15% of Dracula) written the family's way
  with a random setting (0 or 2 misread symbols). F2B and F3B: real = median of 3 seeds.
  Transcription: the consensus reading. A pass also needs a decrypt that reads as English.
  DESCRIPTIVE (not tests): neighbours on the same kind of spoke; loop counts against the cycle.
"""
import argparse
import atexit
import json
import multiprocessing as mp
import os
import random
import signal
import sys
import time
import zlib

import numpy as np

import Dorabella_keywords as KW

ALPHA, AIDX, ORDERS = KW.ALPHA, KW.AIDX, KW.ORDERS
FAMILIES = ['F1', 'F2A', 'F2B', 'F3A', 'F3B']
BONF = 0.05 / 5
DESC = {'F1': 'flag layout keys: letter-triples on cross arms and diagonals (no search)',
        'F2A': 'loop count cycles red-white-blue-white, notebook key (no search)',
        'F2B': 'loop count cycles red-white-blue-white, any key (screened, annealed)',
        'F3A': 'each colour turns or mirrors its symbols, notebook key (no search)',
        'F3B': 'each colour turns or mirrors its symbols, any key (screened, annealed)'}
FLAG_WORDS = ['UNIONJACK', 'UNIONFLAG', 'BRITANNIA', 'RULEBRITANNIA', 'ENGLAND', 'GEORGE',
              'SAINTGEORGE', 'ANDREW', 'PATRICK', 'REDWHITEBLUE', 'VICTORIA', 'QUEENVICTORIA',
              'JUBILEE', 'DIAMONDJUBILEE', 'IMPERIALMARCH']
CYCLES = {'RWBW': [0, 1, 2, 1], 'RWBWR': [0, 1, 2, 1, 0]}       # colour index per step: R0 W1 B2
PERMS3 = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
CROSS, DIAG = [0, 2, 4, 6], [1, 3, 5, 7]                         # 0-based direction (0 = up)


# ---------------------------------------------------------------- symbol transforms
def transform(slot, t):
    """t in 0..15: turn t%8 eighths clockwise, mirrored (left-right) first if t >= 8."""
    loop, d = divmod(slot, 8)
    if t >= 8:
        d = (-d) % 8
    return loop * 8 + (d + t % 8) % 8


def inv_t(t):
    for u in range(16):
        if all(transform(transform(s, t), u) == s for s in range(24)):
            return u


TR = np.array([[transform(s, t) for s in range(24)] for t in range(16)])      # TR[t, slot]
TINV = np.array([TR[inv_t(t)] for t in range(16)])                            # undo t


# ---------------------------------------------------------------- cycle configurations
def cycle_configs():
    """(cycle name, phase, restart, order) -> colour index per READ position."""
    out = []
    for o, (idx, pil, line) in enumerate(ORDERS):
        for name, cyc in CYCLES.items():
            for ph in range(len(cyc)):
                for restart in (False, True):
                    pos = pil if restart else np.arange(87)
                    col = np.array([cyc[(p + ph) % len(cyc)] for p in pos])
                    out.append(dict(order=o, cycle=name, phase=ph, restart=restart, col=col))
    return out


CONFIGS = cycle_configs()


def cfg_text(c):
    return f"{c['cycle']} phase {c['phase']}, {'restart each line' if c['restart'] else 'running'}, {KW.ORDER_NAMES[c['order']]}"


# ---------------------------------------------------------------- F1 layouts
def flag_layouts():
    lays = []
    for first in ('cross', 'diag'):
        A, B = (CROSS, DIAG) if first == 'cross' else (DIAG, CROSS)
        for sa in range(4):
            for da in (1, -1):
                for sb in range(4):
                    for db in (1, -1):
                        spokes = [A[(sa + da * k) % 4] for k in range(4)] + [B[(sb + db * k) % 4] for k in range(4)]
                        for lo in ((0, 1, 2), (2, 1, 0)):
                            lays.append((first, sa, da, sb, db, lo, spokes))
    return lays


def f1_keys():
    alphas = [('plain', ALPHA)] + [(w, KW.keyword_alphabet(KW.fold(w), 'fromA')) for w in FLAG_WORDS]
    keys = []
    for name, al in alphas:
        for lay in flag_layouts():
            spokes, lo = lay[6], lay[5]
            inv = np.zeros(24, dtype=np.int64)                  # slot -> letter
            for k, ch in enumerate(al):
                g, j = divmod(k, 3)
                inv[lo[j] * 8 + spokes[g]] = AIDX[ch]
            keys.append((name, lay[:6], inv))
    return keys


F1KEYS = None


# ---------------------------------------------------------------- scoring helpers
QG = None


def scores(L):
    q = ((L[..., :-3] * 24 + L[..., 1:-2]) * 24 + L[..., 2:-1]) * 24 + L[..., 3:]
    return QG[q].mean(axis=-1)


def read_slots(slots, o):
    return np.asarray(slots)[ORDERS[o][0]]


def undo_loops(s, col, perm):
    sh = np.array(perm)[col]
    loop, d = s // 8, s % 8
    return ((loop - sh) % 3) * 8 + d


def undo_colours(s, col, trio):
    """trio: transform per colour (R, W, B); returns slots with the turn taken off."""
    t = np.array(trio)[col]
    return TINV[t, s]


# ---------------------------------------------------------------- annealing (any key)
PAIRS = np.array([(i, j) for i in range(24) for j in range(i + 1, 24)])
ENG_ORDER = None


def climb(c, rng, restarts=16, kicks=20):
    """Best substitution for symbol indices c (0..23, read order). Steepest-ascent swaps with kicks."""
    c = np.asarray(c)
    present = np.unique(c)
    freq = np.bincount(c, minlength=24)
    best_s, best_k = -1e9, None
    P = PAIRS[np.isin(PAIRS[:, 0], present) | np.isin(PAIRS[:, 1], present)]
    for r in range(restarts):
        order = np.argsort(-freq + rng.random(24) * 0.9)
        k = np.empty(24, dtype=np.int64)
        k[order] = ENG_ORDER
        if r % 2:
            k = np.array(rng.permutation(24))
        cur = float(scores(k[c][None, :])[0])
        loc_s, loc_k = cur, k.copy()
        for kick in range(kicks + 1):
            while True:
                K = np.repeat(k[None, :], len(P), axis=0)
                a, b = P[:, 0], P[:, 1]
                rows = np.arange(len(P))
                K[rows, a], K[rows, b] = k[b], k[a]
                sc = scores(K[:, c])
                j = int(np.argmax(sc))
                if sc[j] <= cur + 1e-9:
                    break
                cur, k = float(sc[j]), K[j].copy()
            if cur > loc_s:
                loc_s, loc_k = cur, k.copy()
            k = loc_k.copy()
            for _ in range(3):
                i, j = rng.choice(present, 2, replace=False) if len(present) > 1 else (0, 1)
                k[[i, j]] = k[[j, i]]
            cur = float(scores(k[c][None, :])[0])
        if loc_s > best_s:
            best_s, best_k = loc_s, loc_k
    return best_s, best_k


def screen_stat(S):
    """S: (n, 87) symbol arrays. Higher = more like one simple substitution (IC + repeats)."""
    n = S.shape[1]
    cnt = np.zeros((S.shape[0], 24))
    np.add.at(cnt, (np.repeat(np.arange(S.shape[0]), n), S.ravel()), 1)
    ic = (cnt * (cnt - 1)).sum(axis=1) / (n * (n - 1))
    bg = S[:, :-1] * 24 + S[:, 1:]
    bs = np.sort(bg, axis=1)
    rep = (bs[:, 1:] == bs[:, :-1]).sum(axis=1)
    tg = (S[:, :-2] * 24 + S[:, 1:-1]) * 24 + S[:, 2:]
    ts = np.sort(tg, axis=1)
    rep3 = (ts[:, 1:] == ts[:, :-1]).sum(axis=1)
    return ic * 100 + 0.3 * rep + 0.6 * rep3


# ---------------------------------------------------------------- the five searches
def search(fam, slots, keep=6, seed=0, want_text=False):
    slots = np.asarray(slots)
    rng = np.random.default_rng(seed)
    if fam == 'F1':
        best = (-1e9, None)
        invs = np.stack([k[2] for k in F1KEYS])                 # (K, 24)
        for o in range(5):
            s = read_slots(slots, o)
            sc = scores(invs[:, s])
            j = int(np.argmax(sc))
            if sc[j] > best[0]:
                best = (float(sc[j]), (o, j), invs[j, s])
        s, (o, j), L = best
        name, lay = F1KEYS[j][0], F1KEYS[j][1]
        return s, f"alphabet {name}, {'cross arms' if lay[0] == 'cross' else 'diagonals'} first, layout {lay[1:]} ; {KW.ORDER_NAMES[o]}", KW.text_of(L)
    if fam in ('F2A', 'F3A'):
        best = (-1e9, None, None)
        trios = PERMS3 if fam == 'F2A' else [(a, b, c) for a in range(16) for b in range(16) for c in range(16)]
        T = np.array(trios)
        for ci, cf in enumerate(CONFIGS):
            s = read_slots(slots, cf['order'])
            if fam == 'F2A':
                sh = T[:, cf['col']]                               # (n, 87)
                u = ((s // 8)[None, :] - sh) % 3 * 8 + (s % 8)[None, :]
            else:
                u = TINV[T[:, cf['col']], s[None, :]]
            L = KW.NB_INV[u]
            sc = scores(L)
            j = int(np.argmax(sc))
            if sc[j] > best[0]:
                best = (float(sc[j]), (ci, trios[j]), L[j])
        s, (ci, trio), L = best
        what = f"loop shifts R,W,B = {trio}" if fam == 'F2A' else f"transforms R,W,B = {trio}"
        return s, f"{what}; {cfg_text(CONFIGS[ci])}", KW.text_of(L)
    # any-key families: build every candidate, screen, anneal the top `keep`
    cands, meta = [], []
    for ci, cf in enumerate(CONFIGS):
        s = read_slots(slots, cf['order'])
        if fam == 'F2B':
            for p in [(0, 1, 2), (0, 2, 1)]:                       # shifts up to a constant (key absorbs)
                cands.append(undo_loops(s, cf['col'], p))
                meta.append((ci, p))
        else:
            W = np.arange(16)
            Bt = np.arange(16)
            tw, tb = np.meshgrid(W, Bt, indexing='ij')
            tw, tb = tw.ravel(), tb.ravel()
            t = np.where(cf['col'][None, :] == 0, 0, np.where(cf['col'][None, :] == 1, tw[:, None], tb[:, None]))
            U = TINV[t, s[None, :]]
            cands.extend(list(U))
            meta.extend([(ci, (0, int(a), int(b))) for a, b in zip(tw, tb)])
    C = np.array(cands)
    if len(C) > 200:                                    # stage 1: key-free screen (F3B)
        pool = np.argsort(-screen_stat(C))[:60]
    else:
        pool = np.arange(len(C))
    quick = [(climb(C[j], rng, 2, 4)[0], j) for j in pool]   # stage 2: a quick climb each
    top = [j for _, j in sorted(quick, reverse=True)[:keep]]
    best = (-1e9, None, None)
    for j in top:                                       # stage 3: full climb on the best few
        sc, k = climb(C[j], rng)
        if sc > best[0]:
            best = (sc, meta[j], k[C[j]])
    s, (ci, trio), L = best
    what = f"loop shifts R,W,B = {trio}" if fam == 'F2B' else f"transforms R,W,B = {trio}"
    return s, f"{what}; {cfg_text(CONFIGS[ci])}", KW.text_of(L)


# ---------------------------------------------------------------- planted controls
def plant(fam, rng, hold):
    start = rng.randrange(len(hold) - 200)
    plain = [AIDX[c] for c in hold[start:start + 87]]
    if fam == 'F1':
        j = rng.randrange(len(F1KEYS))
        inv = F1KEYS[j][2]
        fwd = {int(l): s for s, l in enumerate(inv)}
        o = rng.randrange(5)
        read = [fwd[x] for x in plain]
    else:
        cf = CONFIGS[rng.randrange(len(CONFIGS))]
        o = cf['order']
        if fam in ('F2B', 'F3B'):
            key = list(range(24))
            rng.shuffle(key)
            base = [KW.NOTEBOOK[key[x]] for x in plain]          # any key
        else:
            base = [KW.NOTEBOOK[x] for x in plain]
        if fam in ('F2A', 'F2B'):
            p = rng.choice(PERMS3)
            read = [((b // 8 + p[cc]) % 3) * 8 + b % 8 for b, cc in zip(base, cf['col'])]
        else:
            trio = [rng.randrange(16) for _ in range(3)]
            if fam == 'F3B':
                trio[0] = 0
            read = [int(TR[trio[cc], b]) for b, cc in zip(base, cf['col'])]
    slots = [0] * 87
    for j, w in enumerate(ORDERS[o][0]):
        slots[w] = read[j]
    return slots, plain


# ---------------------------------------------------------------- workers
HOLD = None
ARGS = None


def init_worker(eng, keep):
    global QG, HOLD, F1KEYS, ENG_ORDER, ARGS
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    train, HOLD = KW.load_english(eng)
    QG = KW.build_qg(train)
    KW.QG = QG
    F1KEYS = f1_keys()
    cnt = np.bincount([AIDX[c] for c in train], minlength=24)
    ENG_ORDER = np.argsort(-cnt)
    ARGS = dict(keep=keep)


def job(a):
    fam, kind, n, seed, base = a
    rng = random.Random(seed)
    if kind == 'real':
        s, how, txt = search(fam, [KW.code_to_slot(c) for c in base], ARGS['keep'], seed)
        return dict(stat=round(s, 5), how=how, text=txt)
    if kind in ('shuffle', 'doublet'):
        if kind == 'shuffle':
            q = list(base)
            rng.shuffle(q)
        else:
            q = KW.doublet_shuffle(list(base), rng)
        s, _, _ = search(fam, [KW.code_to_slot(c) for c in q], ARGS['keep'], seed)
        return dict(stat=round(s, 5))
    slots, plain = plant(fam, rng, HOLD)
    noise = 0 if n % 2 == 0 else 2
    for qi in rng.sample(range(87), noise):
        s = slots[qi]
        slots[qi] = (s // 8) * 8 + (s % 8 + rng.choice((-1, 1))) % 8
    s, how, txt = search(fam, slots, ARGS['keep'], seed)
    pt = ''.join(ALPHA[x] for x in plain)                    # share of the planted 4-letter groups recovered
    qp = {pt[i:i + 4] for i in range(84)}                     # (line order of the reading may differ)
    acc = len(qp & {txt[i:i + 4] for i in range(84)}) / len(qp)
    return dict(stat=round(s, 5), noise=noise, acc=round(acc, 3))


# ---------------------------------------------------------------- descriptive
def descriptive(base):
    d = [c % 10 - 1 for c in base]
    lp = [c // 10 for c in base]
    cross = [x % 2 == 0 for x in d]
    same = sum(a == b for a, b in zip(cross, cross[1:]))
    out = [f"  symbols on the cross arms: {sum(cross)} of 87; neighbours on the same kind of spoke: {same} of 86"]
    for name, cyc in CYCLES.items():
        for perm in PERMS3:
            m = max(sum(lp[i] - 1 == perm[cyc[(i + ph) % len(cyc)]] for i in range(87)) for ph in range(len(cyc)))
            out.append(f"  loops follow {name} with R,W,B = {perm[0] + 1},{perm[1] + 1},{perm[2] + 1} loops: best phase matches {m} of 87")
    return out


# ---------------------------------------------------------------- report and main
def pval(x, null):
    return (1 + sum(v >= x for v in null)) / (1 + len(null))


def build_report(state, base):
    L = []
    w = L.append
    w('DORABELLA FLAG TESTS (F1, F2A, F2B, F3A, F3B): the Union Flag\'s spokes and the red-white-blue-white cycle')
    w(f"written {time.strftime('%Y-%m-%d %H:%M:%S')}   five pre-registered families: the line is p < {BONF:.3f}")
    w('TRANSCRIPTION: consensus reading (Hauer et al. 2025): symbols 23, 32, 34, 85, 86 read 14, 11, 12, 14, 12')
    w('statistic: best mean quadgram log10-probability (English, Dracula); real = median over seeds')
    w('')
    w('=' * 100)
    w(f"{'family':<6}{'real':>9}{'n_pair':>8}{'p_pair':>9}{'n_shuf':>8}{'p_shuf':>9}{'power':>7}  verdict")
    for f in FAMILIES:
        st = state['fam'][f]
        if not st['real']:
            continue
        r = float(np.median([x['stat'] for x in st['real']]))
        dn = [x['stat'] for x in st['doublet']]
        sn = [x['stat'] for x in st['shuffle']]
        if not dn:
            continue
        pp, ps = pval(r, dn), pval(r, sn) if sn else float('nan')
        p95 = np.percentile(dn, 95)
        pw = np.mean([c['stat'] > p95 for c in st['controls']]) if st['controls'] else float('nan')
        v = 'PAST THE LINE: check whether it reads' if pp < BONF else ('below 0.05, not past the line' if pp < 0.05 else 'chance level')
        w(f"{f:<6}{r:>9.3f}{len(dn):>8}{pp:>9.4f}{len(sn):>8}{ps:>9.4f}{pw:>7.0%}  {v}")
    w('')
    w('A family matters only if the real cipher beats the PAIR-PRESERVING copies past the line, its controls')
    w('show it can find a message, and the decrypt reads as English.')
    for f in FAMILIES:
        st = state['fam'][f]
        if not st['real']:
            continue
        dn = [x['stat'] for x in st['doublet']]
        sn = [x['stat'] for x in st['shuffle']]
        w('')
        w('-' * 100)
        w(f"{f}: {DESC[f]}")
        w('-' * 100)
        w(f"  real per seed: {', '.join(str(x['stat']) for x in st['real'])}")
        if dn:
            w(f"  vs pair-preserving  n={len(dn)}, mean {np.mean(dn):.3f}, 95th pct {np.percentile(dn, 95):.3f}, max {max(dn):.3f}")
        if sn:
            w(f"  vs plain shuffle    n={len(sn)}, mean {np.mean(sn):.3f}, 95th pct {np.percentile(sn, 95):.3f}, max {max(sn):.3f}")
        bestr = max(st['real'], key=lambda x: x['stat'])
        t = bestr['text']
        w(f"  best real decrypt [{bestr['stat']}] {bestr['how']}")
        w(f"      {t[:29]}  {t[29:60]}  {t[60:]}")
        for nz in (0, 2):
            c = [x for x in st['controls'] if x['noise'] == nz]
            if c and dn:
                w(f"  controls, {nz} misread symbols: n={len(c)}, median letters right {np.median([x['acc'] for x in c]):.0%}, "
                  f"above null 95th pct {sum(x['stat'] > np.percentile(dn, 95) for x in c)}/{len(c)}")
    w('')
    w('=' * 100)
    w('DESCRIPTIVE (not tests; looked at on 20 Dec 2026 while planning)')
    L.extend(descriptive(base))
    return '\n'.join(L)


TARGETS = {'F1': dict(real=1, controls=60, doublet=10000, shuffle=2000),
           'F2A': dict(real=1, controls=60, doublet=10000, shuffle=2000),
           'F3A': dict(real=1, controls=60, doublet=2000, shuffle=1000),
           'F2B': dict(real=3, controls=40, doublet=1000, shuffle=500),
           'F3B': dict(real=3, controls=40, doublet=1000, shuffle=500)}


def stamp(out, what):
    """ISO start and end times, in the terminal and in log.txt."""
    s = f"{what} {time.strftime('%Y-%m-%dT%H:%M:%S%z')}  {' '.join(sys.argv)}"
    print(s, flush=True)
    with open(os.path.join(out, 'log.txt'), 'a', encoding='utf-8') as fh:
        fh.write(s + '\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='flag_out')
    ap.add_argument('--english', default='english.txt')
    ap.add_argument('--cipher', default='Dorabella_transcription.csv')
    ap.add_argument('--only', nargs='*', default=FAMILIES)
    ap.add_argument('--keep', type=int, default=6)
    ap.add_argument('--scale', type=float, default=1.0, help='multiply the copy and control targets')
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--seed', type=int, default=20261220)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    stamp(a.out, 'started ')
    atexit.register(stamp, a.out, 'finished')
    sp = os.path.join(a.out, 'state.json')
    base = KW.load_cipher(a.cipher)
    init_worker(a.english, a.keep)
    signal.signal(signal.SIGINT, signal.default_int_handler)
    state = json.load(open(sp)) if os.path.exists(sp) else dict(fam={f: dict(real=[], doublet=[], shuffle=[], controls=[]) for f in FAMILIES})
    if a.selftest:
        print('F1 layouts x alphabets:', len(F1KEYS), ' cycle configurations:', len(CONFIGS))
        assert all(TINV[t][TR[t][s]] == s for t in range(16) for s in range(24))
        print('transforms invert: ok')
        rng = random.Random(3)
        for f in a.only:
            t0 = time.time()
            accs = []
            for n in range(4):
                accs.append(job((f, 'control', n * 2, rng.randrange(1 << 30), base))['acc'])
            dt = (time.time() - t0) / 4
            print(f"{f}: 4 controls, letters right {accs}, {dt:.1f} s per sequence")
        return
    if not a.report_only:
        tasks = []
        for f in a.only:
            st = state['fam'][f]
            for kind in ('real', 'controls', 'doublet', 'shuffle'):
                tgt = TARGETS[f][kind] if kind == 'real' else max(10, int(TARGETS[f][kind] * a.scale))
                for n in range(len(st[kind]), tgt):
                    k = 'control' if kind == 'controls' else kind
                    tasks.append((f, k, n, zlib.crc32(f'{a.seed}-{f}-{kind}-{n}'.encode()), base))
        print(f"{len(tasks)} sequences to search with {a.workers} workers")
        t0, done = time.time(), 0
        pool = mp.Pool(a.workers, initializer=init_worker, initargs=(a.english, a.keep))
        try:
            for (f, k, n, _, _), res in zip(tasks, pool.imap(job, tasks, chunksize=2)):
                state['fam'][f]['controls' if k == 'control' else k].append(res)
                done += 1
                if done % 50 == 0 or done == len(tasks):
                    json.dump(state, open(sp, 'w'))
                    el = time.time() - t0
                    print(f"  {done}/{len(tasks)}  {el / 60:.1f} min, about {el / done * (len(tasks) - done) / 60:.0f} min left", flush=True)
        except KeyboardInterrupt:
            print('stopped; saving')
        finally:
            pool.terminate()
            json.dump(state, open(sp, 'w'))
    rep = build_report(state, base)
    open(os.path.join(a.out, 'report.txt'), 'w').write(rep)
    print(rep)


if __name__ == '__main__':
    mp.freeze_support()
    main()
