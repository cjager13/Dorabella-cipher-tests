#!/usr/bin/env python3
"""
Dorabella KEYWORD KEYS: Elgar's circle, the Enigma Variations, Nimrod / Jaeger / hunter,
Beethoven and the Pathetique, and how keyword ciphers interact with the half-turn habit.

Self-contained: needs only numpy, english.txt (Dracula, Gutenberg #345) and
Dorabella_transcription.csv next to this script.

  python Dorabella_keywords.py --selftest            # checks + a time estimate
  python Dorabella_keywords.py                       # full run, results in keywords_out/
  python Dorabella_keywords.py --report-only

Ctrl+C any time; the same command resumes from keywords_out/state.json.

WHY
  Every earlier test either searched ANY key (annealing) or used Elgar's notebook key. A keyword
  key is one particular key. Searching one named key at a time has far more power than an
  any-key search, because there is no freedom to fit noise. Three ways a keyword can make a key:
    K1  a KEYWORD ALPHABET (keyword first, then the rest of the alphabet), laid onto the symbols
        the way Elgar's notebook lays ABC, DEF ... onto the eight directions;
    K2  a KEYWORD THAT TURNS THE SYMBOLS: the notebook key, with each symbol turned by an
        amount set by the next keyword letter (a Vigenere cipher on the eight directions; this
        is the keyword version of the earlier "every second symbol turned" test H1);
    K3  a VIGENERE KEYWORD on the letters (Vigenere, Beaufort, variant Beaufort), then the
        notebook key.
  K2 and K3 change the turn between neighbouring symbols, so they could manufacture extra
  half-turns. The descriptive section measures that for every keyword.

PRE-REGISTERED (frozen 19 Dec 2026, before any run on the cipher; three families, so the line
is p < 0.05/3 = 0.0167)
  Keywords: the list KEYWORDS below (people in Elgar's circle by 1897; the Variations' titles,
  initials and dedicatees, 1898-99; Nimrod, Jaeger, Jager, Hunter; Beethoven, Pathetique;
  Mozart / Cosi fan tutte; every single letter A..Z as a Caesar shift, which includes X for
  Variation X; and all fourteen variation titles run together as one long key). Letters are
  folded to Elgar's 24-letter alphabet (J->I, V->U).
  K1  keyword alphabet, two ways of continuing after the keyword (rest of the alphabet from A,
      or from the letter after the keyword's last letter), laid onto the 8 directions in groups
      of three with loops 1-2-3, starting at any of the 8 directions, clockwise or anticlockwise
      (16 layouts). Elgar's notebook key is the plain alphabet with start 3, clockwise.
  K2  notebook key; symbol i turned by r(keyword letter) eighths, r = the letter's notebook
      direction group (A,B,C -> 0; D,E,F -> 1; ...) or its alphabet position mod 8; turned
      clockwise or anticlockwise; keyword running through the text or restarting each line
      (8 variants).
  K3  notebook key, then Vigenere (p = c - k), Beaufort (p = k - c) or variant Beaufort
      (p = c + k) over the 24-letter alphabet; keyword running or restarting each line
      (6 variants).
  Every family: all keywords x all variants x the 5 reading orders (forward, fully reversed,
  each line reversed, boustrophedon A and B). Statistic: the best mean quadgram log-probability
  (English, Dracula first 85%). Compared with pair-preserving copies (main) and plain shuffles
  put through the identical search; power from planted English (last 15% of Dracula)
  enciphered with a random keyword and variant from the family's own list (0 or 2 misread
  symbols). Transcription: the consensus reading (Hauer et al. 2025: symbols 23, 32, 34, 85,
  86 read 14, 11, 12, 14, 12). A pass also needs a decrypt that reads as English.

  HALF-TURN INTERPLAY (descriptive, not a test): for every keyword and method, the number of
  half-turns English would show in 86 neighbour pairs (mean over 2,000 passages), against the
  Dorabella's 27 and about 15 for the plain notebook key; and, for K1, the most half-turns any
  24-letter alphabet could give English (hill-climbing).

HISTORICAL NOTE: the cipher is dated 14 July 1897. Jaeger met Elgar in late 1897 and the
Variations were begun in October 1898, so Nimrod, Jaeger, the variation titles and probably the
name Dorabella postdate the cipher. They are tested anyway because they cost nothing.
"""
import argparse
import atexit
import csv
import json
import multiprocessing as mp
import os
import random
import signal
import sys
import time
import unicodedata
import zlib

import numpy as np

VERSION = 1
ALPHA = 'ABCDEFGHIKLMNOPQRSTUWXYZ'                  # Elgar's 24 letters, notebook order
AIDX = {c: i for i, c in enumerate(ALPHA)}
LINES = [(0, 29), (29, 60), (60, 87)]
CONSENSUS = {23: 14, 32: 11, 34: 12, 85: 14, 86: 12}    # 1-based position -> code
BONF = 0.05 / 3
FAMILIES = ['K1', 'K2', 'K3']
FAMILY_DESC = {'K1': 'keyword alphabet laid onto the directions (2 continuations x 16 layouts)',
               'K2': 'notebook key, each symbol turned by the keyword (Vigenere on the 8 directions; 8 variants)',
               'K3': 'Vigenere / Beaufort / variant Beaufort on the letters, then the notebook key (6 variants)'}
ORDER_NAMES = ['forward', 'fully reversed', 'each line reversed', 'boustrophedon A', 'boustrophedon B']

# ---------------------------------------------------------------- keywords (frozen 19 Dec 2026)
KEYWORD_GROUPS = [
    ("Elgar's circle by July 1897", [
        'ELGAR', 'EDWARD', 'EDWARDELGAR', 'ALICE', 'CAROLINEALICE', 'CAROLINEALICEELGAR', 'CARICE',
        'EDU', 'EDOO', 'MALVERN', 'FORLI', 'DORA', 'PENNY', 'DORAPENNY', 'MISSPENNY', 'ALFREDPENNY',
        'WOLVERHAMPTON', 'RECTORY', 'DORABELLA']),
    ("Variations: titles and initials (1898-99)", [
        'ENIGMA', 'VARIATIONS', 'ENIGMAVARIATIONS', 'CAE', 'HDSP', 'RBT', 'WMB', 'RPA', 'YSOBEL', 'TROYTE',
        'WN', 'NIMROD', 'INTERMEZZO', 'GRS', 'BGN', 'ROMANZA', 'FINALE', 'TEN', 'TENTH']),
    ("Variations: the people", [
        'HEWDAVIDSTEUARTPOWELL', 'STEUARTPOWELL', 'RICHARDBAXTERTOWNSHEND', 'TOWNSHEND',
        'WILLIAMMEATHBAKER', 'MEATHBAKER', 'BAKER', 'RICHARDPENROSEARNOLD', 'ARNOLD', 'ISABEL',
        'ISABELFITTON', 'FITTON', 'ARTHURTROYTEGRIFFITH', 'GRIFFITH', 'WINIFRED', 'NORBURY',
        'WINIFREDNORBURY', 'AUGUSTJAEGER', 'AUGUSTUSJAEGER', 'GEORGEROBERTSONSINCLAIR', 'SINCLAIR',
        'DAN', 'BASILGEORGENEVINSON', 'NEVINSON', 'LYGON', 'MARYLYGON', 'LADYMARYLYGON']),
    ("Nimrod and the hunter", ['JAEGER', 'JAGER', 'HUNTER', 'MIGHTYHUNTER', 'NIMRODJAEGER']),
    ("Beethoven", ['BEETHOVEN', 'LUDWIGVANBEETHOVEN', 'PATHETIQUE', 'SONATAPATHETIQUE', 'ADAGIO',
                   'ADAGIOCANTABILE', 'GRANDESONATEPATHETIQUE']),
    ("Mozart", ['MOZART', 'COSIFANTUTTE', 'FIORDILIGI', 'FERRANDO']),
    ("All fourteen titles in order", ['CAEHDSPRBTWMBRPAYSOBELTROYTEWNNIMRODDORABELLAGRSBGNROMANZAEDU']),
    ("Single letters (Caesar shifts; X = Variation X)", list('ABCDEFGHIJKLMNOPQRSTUVWXYZ')),
]


def fold(s):
    s = unicodedata.normalize('NFKD', s.upper())
    return ''.join({'J': 'I', 'V': 'U'}.get(c, c) for c in s if 'A' <= c <= 'Z')


def keyword_list():
    seen, out = set(), []
    for g, ws in KEYWORD_GROUPS:
        for w in ws:
            f = fold(w)
            if f and f not in seen:
                seen.add(f)
                out.append((w, f, g))
    return out


KEYWORDS = keyword_list()


# ---------------------------------------------------------------- symbols and the notebook key
def code_to_slot(code):
    loop, d = divmod(code, 10)
    return (loop - 1) * 8 + (d - 1)


def slot_to_code(s):
    return (s // 8 + 1) * 10 + s % 8 + 1


def layout_map(alpha, start_dir, sense):
    """letter index (in ALPHA) -> slot, for an ordered 24-letter alphabet laid three to a direction."""
    m = [0] * 24
    for k, ch in enumerate(alpha):
        g, loop = divmod(k, 3)
        d = (start_dir - 1 + sense * g) % 8
        m[AIDX[ch]] = loop * 8 + d
    return m


NOTEBOOK = layout_map(ALPHA, 3, 1)                     # ABC on direction 3, DEF 4 ... XYZ 2
NB_INV = [0] * 24
for _l, _s in enumerate(NOTEBOOK):
    NB_INV[_s] = _l
NB_INV = np.array(NB_INV, dtype=np.int64)              # slot -> letter


def keyword_alphabet(kw, cont):
    out = []
    for c in kw:
        if c not in out:
            out.append(c)
    rest = [c for c in ALPHA if c not in out]
    if cont == 'after' and out:
        i = AIDX[out[-1]]
        rest = sorted(rest, key=lambda c: (AIDX[c] - i) % 24)
    return ''.join(out + rest)


def orders():
    """5 reading orders: list of (index array over written positions, line id per read position)."""
    res = []
    spans = [list(range(a, b)) for a, b in LINES]
    pats = [(False, False, False), None, (True, True, True), (False, True, False), (True, False, True)]
    for k, p in enumerate(pats):
        if p is None:
            idx = list(range(86, -1, -1))
            line = [2] * 27 + [1] * 31 + [0] * 29
        else:
            idx, line = [], []
            for li, (sp, rev) in enumerate(zip(spans, p)):
                idx += sp[::-1] if rev else sp
                line += [li] * len(sp)
        pos_in_line, cnt = [], {}
        for li in line:
            pos_in_line.append(cnt.get(li, 0))
            cnt[li] = cnt.get(li, 0) + 1
        res.append((np.array(idx), np.array(pos_in_line), np.array(line)))
    return res


ORDERS = orders()


# ---------------------------------------------------------------- key tables per family
def build_family(fam):
    """Returns (decrypt function input description, labels). Each key is a tuple usable by decrypt()."""
    keys = []
    for kw, f, g in KEYWORDS:
        if fam == 'K1':
            for cont in ('fromA', 'after'):
                a = keyword_alphabet(f, cont)
                for sd in range(1, 9):
                    for sense in (1, -1):
                        keys.append(dict(kw=kw, cont=cont, start=sd, sense=sense,
                                         map=layout_map(a, sd, sense)))
        elif fam == 'K2':
            for rmode in ('group', 'index'):
                r = [AIDX[c] // 3 if rmode == 'group' else AIDX[c] % 8 for c in f]
                for sense in (1, -1):
                    for restart in (False, True):
                        keys.append(dict(kw=kw, rmode=rmode, sense=sense, restart=restart, r=r))
        else:
            k = [AIDX[c] for c in f]
            for kind in ('vigenere', 'beaufort', 'variant'):
                for restart in (False, True):
                    keys.append(dict(kw=kw, kind=kind, restart=restart, k=k))
    return keys


class Family:
    """Precomputed arrays so one call decrypts a symbol sequence with every key in every order."""

    def __init__(self, fam):
        self.fam = fam
        self.keys = build_family(fam)
        K = len(self.keys)
        if fam == 'K1':
            inv = np.zeros((K, 24), dtype=np.int64)        # slot -> letter
            for i, kd in enumerate(self.keys):
                for letter, slot in enumerate(kd['map']):
                    inv[i, slot] = letter
            self.inv = inv
        else:
            # per key and order: a shift for every read position
            self.shift = np.zeros((len(ORDERS), K, 87), dtype=np.int64)
            for o, (idx, pil, line) in enumerate(ORDERS):
                run = np.arange(87)
                for i, kd in enumerate(self.keys):
                    pos = pil if kd['restart'] else run
                    if fam == 'K2':
                        r = np.array(kd['r'])
                        self.shift[o, i] = (kd['sense'] * r[pos % len(r)]) % 8
                    else:
                        k = np.array(kd['k'])
                        self.shift[o, i] = k[pos % len(k)]
            self.kind = np.array([{'vigenere': 0, 'beaufort': 1, 'variant': 2}[kd['kind']]
                                  for kd in self.keys]) if fam == 'K3' else None

    def decrypt_all(self, slots):
        """slots: written-order slots (87). Returns letters array (5*K, 87) in reading order."""
        slots = np.asarray(slots)
        outs = []
        for o, (idx, pil, line) in enumerate(ORDERS):
            s = slots[idx]
            if self.fam == 'K1':
                outs.append(self.inv[:, s])
            elif self.fam == 'K2':
                loop, d = s // 8, s % 8
                nd = (d[None, :] - self.shift[o]) % 8              # undo the turn
                outs.append(NB_INV[loop[None, :] * 8 + nd])
            else:
                c = NB_INV[s][None, :]
                k = self.shift[o]
                p = np.where(self.kind[:, None] == 0, c - k,
                             np.where(self.kind[:, None] == 1, k - c, c + k)) % 24
                outs.append(p)
        return np.concatenate(outs, axis=0)

    def label(self, j):
        K = len(self.keys)
        o, i = divmod(j, K)
        kd = self.keys[i]
        if self.fam == 'K1':
            v = f"alphabet {'from A' if kd['cont'] == 'fromA' else 'continuing'}, start dir {kd['start']}, " \
                f"{'clockwise' if kd['sense'] == 1 else 'anticlockwise'}"
        elif self.fam == 'K2':
            v = f"turn by {'direction group' if kd['rmode'] == 'group' else 'position mod 8'}, " \
                f"{'clockwise' if kd['sense'] == 1 else 'anticlockwise'}, {'restart each line' if kd['restart'] else 'running'}"
        else:
            v = f"{kd['kind']}, {'restart each line' if kd['restart'] else 'running'}"
        return kd['kw'], v, ORDER_NAMES[o]


# ---------------------------------------------------------------- English model
QG = None


def load_english(path):
    with open(path, encoding='utf-8', errors='ignore') as fh:
        raw = fh.read()
    a, b = raw.find('*** START'), raw.find('*** END')
    if a >= 0:
        raw = raw[raw.find('\n', a) + 1:b if b > 0 else None]
    t = fold(raw)
    cut = int(len(t) * 0.85)
    return t[:cut], t[cut:]


def build_qg(train):
    arr = np.array([AIDX[c] for c in train], dtype=np.int64)
    q = ((arr[:-3] * 24 + arr[1:-2]) * 24 + arr[2:-1]) * 24 + arr[3:]
    cnt = np.bincount(q, minlength=24 ** 4).astype(np.float64)
    n = cnt.sum()
    return np.where(cnt > 0, np.log10(np.maximum(cnt, 1) / n), np.log10(0.01 / n)).astype(np.float32)


def scores(L):
    q = ((L[:, :-3] * 24 + L[:, 1:-2]) * 24 + L[:, 2:-1]) * 24 + L[:, 3:]
    return QG[q].mean(axis=1)


def text_of(row):
    return ''.join(ALPHA[x] for x in row)


# ---------------------------------------------------------------- cipher and copies
def load_cipher(path):
    seq = []
    with open(path, encoding='utf-8-sig') as fh:
        for row in csv.DictReader(fh):
            if row.get('position', '').strip().isdigit():
                p, c = int(row['position']), int(row['code'])
                seq.append(CONSENSUS.get(p, c))
    assert len(seq) == 87, len(seq)
    return seq


def doublet_shuffle(seq, rng):
    """Uniform random sequence with the same first symbol and the same neighbour-pair counts
    (Kandel et al. 1996: random last-exit arborescence, then random edge order)."""
    n = len(seq)
    out_edges = {}
    for a, b in zip(seq, seq[1:]):
        out_edges.setdefault(a, []).append(b)
    last = seq[-1]
    verts = list(out_edges)
    while True:
        last_edge = {v: rng.choice(out_edges[v]) for v in verts if v != last}
        ok = True
        for v in last_edge:                      # every vertex must reach `last` via last-edges
            seen, u = set(), v
            while u != last:
                if u in seen:
                    ok = False
                    break
                seen.add(u)
                u = last_edge[u]
            if not ok:
                break
        if ok:
            break
    lists = {}
    for v, es in out_edges.items():
        es = list(es)
        if v != last:
            es.remove(last_edge[v])
            rng.shuffle(es)
            es.append(last_edge[v])
        else:
            rng.shuffle(es)
        lists[v] = es
    res, u, ptr = [seq[0]], seq[0], {v: 0 for v in lists}
    for _ in range(n - 1):
        nxt = lists[u][ptr[u]]
        ptr[u] += 1
        res.append(nxt)
        u = nxt
    return res


def turns(slots):
    d = [s % 8 for s in slots]
    return [min((a - b) % 8, (b - a) % 8) for a, b in zip(d, d[1:])]


# ---------------------------------------------------------------- encipher (controls, interplay)
def encipher(fam, kd, plain, order):
    """plain: letter indices in reading order (87). Returns written-order slots."""
    idx, pil, line = ORDERS[order]
    run = np.arange(87)
    pos = pil if kd.get('restart') else run
    if fam == 'K1':
        s_read = [kd['map'][x] for x in plain]
    elif fam == 'K2':
        r = np.array(kd['r'])
        sh = (kd['sense'] * r[pos % len(r)]) % 8
        s_read = []
        for x, t in zip(plain, sh):
            s = NOTEBOOK[x]
            s_read.append((s // 8) * 8 + (s % 8 + int(t)) % 8)
    else:
        k = np.array(kd['k'])[pos % len(kd['k'])]
        c = []
        for x, kk in zip(plain, k):
            if kd['kind'] == 'vigenere':
                c.append((x + kk) % 24)
            elif kd['kind'] == 'beaufort':
                c.append((kk - x) % 24)
            else:
                c.append((x - kk) % 24)
        s_read = [NOTEBOOK[x] for x in c]
    slots = [0] * 87
    for j, w in enumerate(idx):
        slots[w] = s_read[j]
    return slots


# ---------------------------------------------------------------- workers
FAMS = {}
HOLD = None


def init_worker(eng_path):
    global QG, HOLD
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    train, hold = load_english(eng_path)
    QG = build_qg(train)
    HOLD = hold
    for f in FAMILIES:
        FAMS[f] = Family(f)


def best_of(fam, slots, top=0):
    F = FAMS[fam]
    L = F.decrypt_all(slots)
    sc = scores(L)
    j = int(np.argmax(sc))
    if not top:
        return float(sc[j]), j
    order = np.argsort(-sc)
    picks, seen = [], set()
    for jj in order:
        t = text_of(L[jj])
        if t in seen:
            continue
        seen.add(t)
        picks.append((float(sc[jj]), int(jj), t))
        if len(picks) >= top:
            break
    return picks


def job(args):
    fam, kind, n, seed, base = args
    rng = random.Random(seed)
    if kind == 'shuffle':
        s = list(base)
        rng.shuffle(s)
        slots = [code_to_slot(c) for c in s]
        return dict(stat=round(best_of(fam, slots)[0], 5))
    if kind == 'doublet':
        s = doublet_shuffle(list(base), rng)
        slots = [code_to_slot(c) for c in s]
        return dict(stat=round(best_of(fam, slots)[0], 5))
    # control
    F = FAMS[fam]
    start = rng.randrange(len(HOLD) - 200)
    plain = [AIDX[c] for c in HOLD[start:start + 87]]
    i = rng.randrange(len(F.keys))
    o = rng.randrange(5)
    slots = encipher(fam, F.keys[i], plain, o)
    noise = 0 if n % 2 == 0 else 2
    for q in rng.sample(range(87), noise):
        s = slots[q]
        slots[q] = (s // 8) * 8 + (s % 8 + rng.choice((-1, 1))) % 8
    st, j = best_of(fam, slots)
    L = F.decrypt_all(slots)[j]
    acc = float(np.mean(L == np.array(plain)))
    return dict(stat=round(st, 5), noise=noise, acc=round(acc, 3),
                found=int(j == o * len(F.keys) + i or acc >= 0.9), kw=F.keys[i]['kw'])


# ---------------------------------------------------------------- half-turn interplay
def interplay(passages=2000, seed=7):
    """Expected half-turns in 86 neighbour pairs of English, per keyword and method."""
    rng = random.Random(seed)
    starts = [rng.randrange(len(HOLD) - 100) for _ in range(passages)]
    P = np.array([[AIDX[c] for c in HOLD[s:s + 87]] for s in starts])
    res = {}
    # K1: depends only on the keyword alphabet (layouts just relabel directions)
    for kw, f, g in KEYWORDS:
        for cont in ('fromA', 'after'):
            m = np.array(layout_map(keyword_alphabet(f, cont), 3, 1))
            d = m[P] % 8
            ht = (np.abs(d[:, 1:] - d[:, :-1]) % 8 == 4).sum(axis=1).mean()
            res.setdefault('K1', []).append((float(ht), kw, cont))
    # K2 / K3: keyword running, forward order
    for fam in ('K2', 'K3'):
        F = FAMS[fam]
        for kd in F.keys:
            if kd['restart']:
                continue
            tot = 0.0
            for p in P[:300]:
                sl = encipher(fam, kd, list(p), 0)
                tot += sum(t == 4 for t in turns(sl))
            lab = kd.get('rmode', kd.get('kind')) + ('' if fam == 'K3' else (' cw' if kd['sense'] == 1 else ' acw'))
            res.setdefault(fam, []).append((tot / 300, kd['kw'], lab))
    # the most any 24-letter alphabet could give English (hill-climb over alphabets)
    bg = np.zeros((24, 24))
    h = np.array([AIDX[c] for c in HOLD])
    np.add.at(bg, (h[:-1], h[1:]), 1)
    bg /= bg.sum()

    def share(alpha_idx):
        grp = np.empty(24, dtype=np.int64)
        grp[alpha_idx] = np.arange(24) // 3
        opp = (np.abs(grp[:, None] - grp[None, :]) == 4)
        return float((bg * opp).sum())
    best = 0.0
    for r in range(20):
        a = list(range(24))
        rng.shuffle(a)
        cur = share(np.array(a))
        for it in range(6000):
            i, j = rng.sample(range(24), 2)
            a[i], a[j] = a[j], a[i]
            v = share(np.array(a))
            if v >= cur:
                cur = v
            else:
                a[i], a[j] = a[j], a[i]
        best = max(best, cur)
    res['K1_max_share'] = best
    res['notebook_share'] = share(np.array([AIDX[c] for c in ALPHA]))
    return res


# ---------------------------------------------------------------- state, report, main
def pval(real, null):
    return (1 + sum(x >= real for x in null)) / (1 + len(null))


def build_report(state, real, inter):
    L = []
    w = L.append
    w('DORABELLA KEYWORD KEYS (K1, K2, K3) AND THE HALF-TURN HABIT')
    w(f"written {time.strftime('%Y-%m-%d %H:%M:%S')}   keywords {len(KEYWORDS)}   line p < {BONF:.4f} (three families)")
    w('TRANSCRIPTION: consensus reading (Hauer et al. 2025): symbols 23, 32, 34, 85, 86 read 14, 11, 12, 14, 12')
    w('statistic: best mean quadgram log10-probability (English, Dracula) over every keyword x variant x reading order')
    w('')
    w('=' * 100)
    w('HEADLINE')
    w('=' * 100)
    w(f"{'family':<6}{'decrypts':>10}{'real':>10}{'n_pair':>8}{'p_pair':>9}{'n_shuf':>8}{'p_shuf':>9}{'power':>7}  verdict")
    for f in FAMILIES:
        st, r = state['fam'][f], real[f]
        dn = [x['stat'] for x in st['doublet']]
        sn = [x['stat'] for x in st['shuffle']]
        pp, ps = pval(r[0][0], dn), pval(r[0][0], sn)
        p95 = float(np.percentile(dn, 95)) if dn else float('nan')
        ctr = st['controls']
        power = np.mean([c['stat'] > p95 for c in ctr]) if ctr else float('nan')
        verdict = 'PAST THE LINE: check whether it reads' if pp < BONF else ('below 0.05, not past the line' if pp < 0.05 else 'chance level')
        w(f"{f:<6}{len(FAMS[f].keys) * 5:>10}{r[0][0]:>10.3f}{len(dn):>8}{pp:>9.4f}{len(sn):>8}{ps:>9.4f}{power:>7.0%}  {verdict}")
    w('')
    w('A family matters only if the real cipher beats the PAIR-PRESERVING copies past the line, its controls')
    w('show it can find a message, and the decrypt reads as English.')
    for f in FAMILIES:
        st, r = state['fam'][f], real[f]
        dn = [x['stat'] for x in st['doublet']]
        sn = [x['stat'] for x in st['shuffle']]
        w('')
        w('-' * 100)
        w(f"{f}: {FAMILY_DESC[f]}")
        w('-' * 100)
        if dn:
            w(f"  vs pair-preserving  n={len(dn)}, mean {np.mean(dn):.3f}, 95th pct {np.percentile(dn, 95):.3f}, max {max(dn):.3f}")
        if sn:
            w(f"  vs plain shuffle    n={len(sn)}, mean {np.mean(sn):.3f}, 95th pct {np.percentile(sn, 95):.3f}, max {max(sn):.3f}")
        w('  best real decrypts (repeats left out):')
        for s, j, t in r:
            kw, v, o = FAMS[f].label(j)
            w(f"    [{s:.3f}] {kw}  ({v}; {o})")
            w(f"        {t[:29]}  {t[29:60]}  {t[60:]}")
        ctr = st['controls']
        for nz in (0, 2):
            c = [x for x in ctr if x['noise'] == nz]
            if c:
                w(f"  controls, {nz} misread symbols: n={len(c)}, key or text found {sum(x['found'] for x in c)}/{len(c)}, "
                  f"median letters right {np.median([x['acc'] for x in c]):.0%}, above null 95th pct "
                  f"{sum(x['stat'] > np.percentile(dn, 95) for x in c) if dn else '-'}/{len(c)}")
    if inter:
        w('')
        w('=' * 100)
        w('HALF-TURN INTERPLAY (descriptive): half-turns English would show in 86 neighbour pairs')
        w('=' * 100)
        w(f"  Dorabella: 27.   Plain notebook key: {inter['notebook_share'] * 86:.1f}.   "
          f"Most any 24-letter alphabet (K1) could give: {inter['K1_max_share'] * 86:.1f}")
        for f in ('K1', 'K2', 'K3'):
            rows = sorted(inter[f], reverse=True)
            w(f"  {f}: highest ten")
            for ht, kw, lab in rows[:10]:
                w(f"      {ht:5.1f}  {kw} ({lab})")
            vals = [x[0] for x in rows]
            w(f"      ... median over all {len(rows)}: {np.median(vals):.1f};  reaching 27 or more: "
              f"{sum(v >= 27 for v in vals)}")
    return '\n'.join(L)


def stamp(out, what):
    """ISO start and end times, in the terminal and in log.txt."""
    s = f"{what} {time.strftime('%Y-%m-%dT%H:%M:%S%z')}  {' '.join(sys.argv)}"
    print(s, flush=True)
    with open(os.path.join(out, 'log.txt'), 'a', encoding='utf-8') as fh:
        fh.write(s + '\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='keywords_out')
    ap.add_argument('--english', default='english.txt')
    ap.add_argument('--cipher', default='Dorabella_transcription.csv')
    ap.add_argument('--doublet', type=int, default=10000)
    ap.add_argument('--shuffle', type=int, default=2000)
    ap.add_argument('--controls', type=int, default=100)
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--seed', type=int, default=20261219)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    stamp(a.out, 'started ')
    atexit.register(stamp, a.out, 'finished')
    sp = os.path.join(a.out, 'state.json')
    base = load_cipher(a.cipher)
    init_worker(a.english)
    signal.signal(signal.SIGINT, signal.default_int_handler)
    if os.path.exists(sp):
        state = json.load(open(sp))
    else:
        state = dict(version=VERSION, fam={f: dict(doublet=[], shuffle=[], controls=[]) for f in FAMILIES})
    slots = [code_to_slot(c) for c in base]
    real = {f: best_of(f, slots, top=4) for f in FAMILIES}

    if a.selftest:
        print('keywords:', len(KEYWORDS), ' decrypts per sequence:', {f: len(FAMS[f].keys) * 5 for f in FAMILIES})
        nb = FAMS['K1']
        j = next(i for i, kd in enumerate(nb.keys) if kd['kw'] == 'A' and kd['cont'] == 'fromA'
                 and kd['start'] == 3 and kd['sense'] == 1)
        t = text_of(nb.decrypt_all(slots)[j])
        print('notebook key (keyword A) forward reads:', t[:22], '(expect BPECAHTCKYFRQDRIRRHPPR)')
        assert t.startswith('BPECAHTCKYFRQDRIRRHPPR')
        h = turns(slots)
        print('half-turns in the Dorabella:', sum(x == 4 for x in h), '(expect 27)')
        rng = random.Random(1)
        d = doublet_shuffle(base, rng)
        assert sorted(zip(d, d[1:])) == sorted(zip(base, base[1:])) and d[0] == base[0]
        print('pair-preserving copy keeps every neighbour pair: ok')
        for f in FAMILIES:
            t0 = time.time()
            r = [job((f, 'control', n, a.seed + n, base)) for n in range(6)]
            t1 = time.time()
            job((f, 'doublet', 0, 1, base))
            print(f'  one null copy: {time.time() - t1:.2f} s')
            dt = (time.time() - t0) / 6
            print(f"{f}: control found {sum(x['found'] for x in r)}/6, median letters right "
                  f"{np.median([x['acc'] for x in r]):.0%}, {dt:.2f} s per sequence")
        return
    if not a.report_only:
        tasks = []
        for f in FAMILIES:
            st = state['fam'][f]
            for kind, tgt in (('controls', a.controls), ('doublet', a.doublet), ('shuffle', a.shuffle)):
                for n in range(len(st[kind]), tgt):
                    k = 'control' if kind == 'controls' else kind
                    tasks.append((f, k, n, zlib.crc32(f'{a.seed}-{f}-{kind}-{n}'.encode()), base))
        print(f"{len(tasks)} sequences to search with {a.workers} workers")
        t0, done = time.time(), 0
        pool = mp.Pool(a.workers, initializer=init_worker, initargs=(a.english,))
        try:
            for (f, k, n, _, _), res in zip(tasks, pool.imap(job, tasks, chunksize=8)):
                state['fam'][f]['controls' if k == 'control' else k].append(res)
                done += 1
                if done % 400 == 0 or done == len(tasks):
                    json.dump(state, open(sp, 'w'))
                    el = time.time() - t0
                    print(f"  {done}/{len(tasks)}  {el / 60:.1f} min, about {el / done * (len(tasks) - done) / 60:.0f} min left")
        except KeyboardInterrupt:
            print('stopped; saving')
        finally:
            pool.terminate()
            json.dump(state, open(sp, 'w'))
    inter = interplay()
    rep = build_report(state, real, inter)
    open(os.path.join(a.out, 'report.txt'), 'w').write(rep)
    print(rep)


if __name__ == '__main__':
    mp.freeze_support()
    main()
