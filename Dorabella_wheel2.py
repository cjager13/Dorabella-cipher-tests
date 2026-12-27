#!/usr/bin/env python3
"""
Dorabella_wheel2.py  -  do ALL the half-turns turn a cipher wheel? Two disks and a shift key.

HOW TO RUN
  python Dorabella_wheel2.py --selftest       # checks and a time estimate; the cipher is not scored
  python Dorabella_wheel2.py                  # the run; results in wheel2_out
  python Dorabella_wheel2.py --report-only    # rewrite the report from saved work
Ctrl+C stops and saves. The same command resumes. It stops by itself when it is finished.

NEEDS Dorabella_wheel.py and everything it needs (numpy, numba, english.txt, the transcription).

THE IDEA (Cooper W. Jager, 26 December 2026)
  Version 1 let the 13 half-turns with equal loops turn the wheel, and found nothing. It left the other
  14 half-turns over. Here every half-turn is a signal, whatever its loops.

TWO DISKS
  RING  The symbols stand in the order of Elgar's notebook and the letters are jumbled (as version 1).
  DISK  The letters stand in the order A to Z and the symbols are jumbled, like a real cipher disk.
        The order uses 24 letters, with I and J together and U and V together.

TWO WAYS OF COUNTING
  S  THE SECOND SYMBOL OF A PAIR IS THE SIGNAL and not a letter. Pairs are read from left to right and
     share no symbol, so the 27 half-turns give 23 signals and leave 64 letters. If a letter would make
     a half-turn by accident, the writer has to turn the wheel first.
  L  EVERY SYMBOL IS A LETTER. The wheel turns after every half-turn that comes up. All 27 count.

RULES (frozen 26 December 2026, before this script had scored the cipher; settings chosen on planted messages)
  RS, RL  any key, RING, counted S and L
  DS, DL  any key, DISK, counted S and L
  ES, EL  any key, DISK, only the 13 same-loop half-turns, counted S (74 letters) and L (87). Version 1
          tried these 13 on the RING only.
  TL      SHIFT KEY BETWEEN TWO UNRELATED ALPHABETS: every half-turn changes to the other one. Counted L.
  WN      ELGAR'S NOTEBOOK KEY, counted S and L, from all 24 starting positions.
  All but TL try 71 settings:
      48 TURNS   one step per signal, or as many as the first symbol's loops, or the turned symbol's loops;
                 a step is one letter or 45 degrees (three places); always the same way, or pairs opening
                 towards each other one way and pairs opening away the other, with up-and-down pairs
                 counted as towards, as away, or not at all; each also with the wheel reversed.
      23 SHIFTS  a shift key: the wheel jumps 1 to 23 places, and jumps back at the next signal.
  A copy gets the same choice of settings as the cipher.
  Statistic: the best average quadgram score. WN: each way of counting is measured against the copies in
  standard deviations, and the better one counts. Cipher: median of 5 searches.
  Comparison: 1,000 pair-preserving copies with the same number of separate signals (23, and 13 with
  equal loops), so every copy leaves the same number of letters.
  Eight families, so the line is p < 0.05 / 8 = 0.00625. No early stop. A pass must also READ as English.
  Power: 80 planted messages per family, half with 2 misread symbols, each with a random setting.
  Below 50% at the line, a miss is INCONCLUSIVE.
  Forward reading only. The consensus transcription (symbols 23, 32, 34, 85, 86 = 14, 11, 12, 14, 12).

KNOWN BEFORE THE RUN: the number and places of the half-turns, and version 1's results.
  Rough power near the line on 60 planted messages (0 misread, 2 misread): RS 93%, 33%; DS 80%, 27%;
  RL 100%, 57%; DL 100%, 57%; ES 83%, 67%; EL 97%, 90%; TL 83%, 43%; WN 100%, 100%.
  Counting S is the only version here that could produce the Dorabella's 27 half-turns: its planted
  messages, built with 23 signals, show 25 or 26. In RL, DL and TL half-turns are accidents of spelling,
  about 11 a message, and 27 never came up in 1,000 or more tries.
  Only about 1 in 12 to 17 planted RS and DS messages have as many as 13 same-loop half-turns, because the
  loops of a signal were chosen at random.
LEFT OUT, WITH REASONS: two unrelated alphabets counted S (64 letters are too few: false readings beat the
  true one in 15 of 24 planted messages); both symbols of a pair as signal (41 letters); turning inside the
  pair (some letters could not be written); other reading orders.
"""
import argparse
import json
import math
import os
import random
import statistics
import time

import numpy as np

import Dorabella_wheel as V                  # checks for numba; the ring, the notebook key, the text tables
from numba import njit

Z, H, M = V.Z, V.H, V.M
VERSION = 1
SEED = 1897
# family: (key kind, which half-turns are signals, how the letters are counted)
FAMILIES = {'RS': ('ring', 'all', 'S'), 'RL': ('ring', 'all', 'L'),
            'DS': ('disk', 'all', 'S'), 'DL': ('disk', 'all', 'L'),
            'ES': ('disk', 'same', 'S'), 'EL': ('disk', 'same', 'L'),
            'TL': ('two', 'all', 'L'),
            'WN': ('notebook', 'all', None)}
DESC = {'RS': 'notebook ring, all half-turns, the second symbol is signal (64 letters)',
        'RL': 'notebook ring, all half-turns, every symbol is a letter (87 letters)',
        'DS': 'A to Z ring on jumbled symbols, all half-turns, the second symbol is signal (64 letters)',
        'DL': 'A to Z ring on jumbled symbols, all half-turns, every symbol is a letter (87 letters)',
        'ES': 'A to Z ring on jumbled symbols, 13 same-loop half-turns, the second symbol is signal (74 letters)',
        'EL': 'A to Z ring on jumbled symbols, 13 same-loop half-turns, every symbol is a letter (87 letters)',
        'TL': 'shift key between two unrelated alphabets, every symbol is a letter (87 letters)',
        'WN': "Elgar's notebook key on the wheel, both ways of counting (64 or 87 letters)"}
LINE = 0.05 / len(FAMILIES)
TARGET = {'real': 5, 'planted': 80, 'copies': 1000}
N_SIGNALS = {'all': 23, 'same': 13}          # separate signals, for counting S
N_LETTERS = {'all': 64, 'same': 74}
QUICK = (2, 8000)                            # restarts, steps: every setting
FULL = (12, 40000)                           # restarts, steps: the best settings of the quick round
KEEP = 16
FULL_TWO = (40, 150000)

FAR = ('one', 'first', 'second')
FAR_TEXT = {'one': 'one step per signal', 'first': "steps = the first symbol's loops", 'second': "steps = the turned symbol's loops"}


def settings(kind):
    if kind == 'two':
        return [('two',)]
    return ([('turn', far, st, w, g) for far in FAR for st in (1, 3) for w in range(4) for g in (1, -1)]
            + [('shift', t) for t in range(1, 24)])


def label(s):
    if s[0] == 'two':
        t = 'two unrelated alphabets, changed at every signal'
    elif s[0] == 'shift':
        t = f"shift key: the wheel jumps {s[1]} places, and back at the next signal"
    else:
        t = (f"{FAR_TEXT[s[1]]}, step = {'one letter' if s[2] == 1 else '45 degrees'}, {V.WAY[s[3]][0]}"
             f"{', reversed' if s[4] < 0 else ''}")
    return t


# ============================================================== signals and turns
def is_signal(a, b, which):
    return (a - b) % 24 == 12 if which == 'same' else (a // 3 - b // 3) % 8 == 4


def turn(a, b, s, k):
    """The turn made by signal number k (0, 1, 2 ...), whose symbols are a and b."""
    if s[0] == 'two':
        return 24 if k % 2 == 0 else -24     # 24 = the other alphabet
    if s[0] == 'shift':
        return s[1] if k % 2 == 0 else -s[1]
    _, far, st, w, g = s
    d = V.direction(a)
    _, towards, away, updown = V.WAY[w]
    sign = towards if d in (2, 3, 4) else away if d in (6, 7, 8) else updown
    return g * sign * st * (1 if far == 'one' else V.loops(a if far == 'first' else b))


def separate(c, which):
    """Signals read from left to right that share no symbol (first positions)."""
    out, i = [], 0
    while i < len(c) - 1:
        if is_signal(c[i], c[i + 1], which):
            out.append(i)
            i += 2
        else:
            i += 1
    return out


def read_off(c, which, mode, s):
    """The symbols that carry letters, and where the wheel stands at each."""
    keep, off = [], []
    now = 0
    if mode == 'S':
        sig = {i: k for k, i in enumerate(separate(c, which))}
        i = 0
        while i < len(c):
            keep.append(c[i])
            off.append(now)
            if i in sig:
                now += turn(c[i], c[i + 1], s, sig[i])
                i += 1
            i += 1
        return keep, off
    k, wait = 0, 0                           # L: every half-turn counts, also in chains
    for i, x in enumerate(c):
        t = 0
        if i and is_signal(c[i - 1], x, which):
            t = turn(c[i - 1], x, s, k)
            k += 1
        now += wait                          # the wheel turns after the pair
        wait = t
        keep.append(x)
        off.append(now)
    return keep, off


# ============================================================== planted messages
def symbol_for(L, off, kind, key):
    if kind == 'two':
        return key[off // 24][L]
    if kind == 'disk':
        return key[(L + off) % 24]
    return (key[L] + off) % 24


def write_s(plain, kind, which, s, key, rng, want):
    """The second symbol is the signal. A letter that would make a half-turn by itself would be misread,
    so the writer turns the wheel first. Other signals are put in at will."""
    c, off, k = [], 0, 0
    free = (want - len(plain) / (8 if which == 'all' else 24)) / len(plain)
    fresh = True
    for n, L in enumerate(plain):
        if n and not fresh and (is_signal(c[-1], symbol_for(L, off, kind, key), which)) or n and not fresh and rng.random() < free:
            a = c[-1]
            b = (a + 12) % 24
            if which == 'all':
                b = b // 3 * 3 + rng.randrange(3)
            c.append(b)
            off += turn(a, b, s, k)
            k += 1
        c.append(symbol_for(L, off, kind, key))
        fresh = False
    if len(c) == 86 and k == want - 1:                             # a last signal at the end
        a = c[-1]
        c.append((a + 12) % 24)
        k += 1
    return c if len(c) == 87 and k == want and len(separate(c, which)) == want else None


def write_l(plain, kind, which, s, key):
    """Every symbol is a letter; the wheel turns after every half-turn that comes up."""
    c, now, wait, k = [], 0, 0, 0
    for L in plain:
        now += wait
        wait = 0
        x = symbol_for(L, now, kind, key)
        if c and is_signal(c[-1], x, which):
            wait = turn(c[-1], x, s, k)
            k += 1
        c.append(x)
    return c


def plant(fam, seed, misread):
    rng = random.Random(seed)
    kind, which, mode = FAMILIES[fam]
    mode = mode or rng.choice('SL')
    s = rng.choice(settings(kind))
    n = N_LETTERS[which] if mode == 'S' else 87
    while True:
        a = rng.randrange(len(V.LETTERS) - 87)
        plain = [int(x) for x in V.LETTERS[a:a + n]]
        if kind == 'notebook':
            t = rng.randrange(24)
            key = [(x + t) % 24 for x in range(24)]
        elif kind == 'two':
            key = [rng.sample(range(24), 24) for _ in range(2)]
        else:
            key = rng.sample(range(24), 24)
        c = (write_s(plain, kind, which, s, key, rng, N_SIGNALS[which]) if mode == 'S' else write_l(plain, kind, which, s, key))
        if c is not None:
            break
    clean = list(c)
    for q in rng.sample(range(87), misread):                       # one direction out
        c[q] = (c[q] + rng.choice((3, -3))) % 24
    return c, plain, s, mode, clean, key


# ============================================================== the search
@njit(cache=False)
def anneal(QT, u, sh, blocks, restarts, steps, T0, T1, seed):
    """Letter at i = (key[u[i]] - sh[i]) mod 24. Symbols 24-47 belong to the second alphabet."""
    np.random.seed(seed)
    n, K = len(u), 24 * blocks
    cnt = np.zeros(K, np.int64)
    pos = np.zeros((K, n), np.int64)
    for i in range(n):
        pos[u[i], cnt[u[i]]] = i
        cnt[u[i]] += 1
    p = np.zeros(n, np.int64)
    mark = np.zeros(n, np.int64)
    win = np.zeros(n, np.int64)
    key = np.zeros(K, np.int64)
    tick = 0
    best, bestkey = -1e18, np.zeros(K, np.int64)
    fac = (T1 / T0) ** (1.0 / steps)
    for _ in range(restarts):
        for b in range(blocks):
            key[24 * b:24 * b + 24] = np.random.permutation(24)
        for i in range(n):
            p[i] = (key[u[i]] - sh[i]) % 24
        cur = 0.0
        for q in range(n - 3):
            cur += QT[((p[q] * 24 + p[q + 1]) * 24 + p[q + 2]) * 24 + p[q + 3]]
        T = T0
        for _it in range(steps):
            T *= fac
            a = np.random.randint(0, K)
            b = np.random.randint(0, 23)
            base = a // 24 * 24
            if b >= a - base:
                b += 1
            b += base
            if cnt[a] + cnt[b] == 0:
                continue
            tick += 1
            m = 0
            for x in (a, b):
                for k in range(cnt[x]):
                    i = pos[x, k]
                    for q in range(max(0, i - 3), min(i, n - 4) + 1):
                        if mark[q] != tick:
                            mark[q] = tick
                            win[m] = q
                            m += 1
            old = 0.0
            for k in range(m):
                q = win[k]
                old += QT[((p[q] * 24 + p[q + 1]) * 24 + p[q + 2]) * 24 + p[q + 3]]
            key[a], key[b] = key[b], key[a]
            for x in (a, b):
                for k in range(cnt[x]):
                    i = pos[x, k]
                    p[i] = (key[x] - sh[i]) % 24
            new = 0.0
            for k in range(m):
                q = win[k]
                new += QT[((p[q] * 24 + p[q + 1]) * 24 + p[q + 2]) * 24 + p[q + 3]]
            if new >= old or np.random.random() < math.exp((new - old) / T):
                cur += new - old
                if cur > best + 1e-9:
                    best = cur
                    bestkey[:] = key
            else:
                key[a], key[b] = key[b], key[a]
                for x in (a, b):
                    for k in range(cnt[x]):
                        i = pos[x, k]
                        p[i] = (key[x] - sh[i]) % 24
    return best / (n - 3), bestkey


def puzzle(keep, off, kind):
    """(symbols, shifts, alphabets) for the annealer, and a name shared by settings that are the same puzzle."""
    if kind == 'ring':
        u = [(x - o) % 24 for x, o in zip(keep, off)]
        names = {}
        return u, [0] * len(u), 1, tuple(names.setdefault(x, len(names)) for x in u)
    if kind == 'disk':
        o = [(x - off[0]) % 24 for x in off]
        return list(keep), o, 1, tuple(o)
    u = [x + o for x, o in zip(keep, off)]
    return u, [0] * len(u), 2, tuple(u)


def solve(pz, cfg, seed):
    u, o, blocks, _ = pz
    v, key = anneal(V.Q, np.array(u, np.int64), np.array(o, np.int64), blocks, *cfg, Z.SA_T0, Z.SA_T1, seed % 2**32)
    return float(v), [int((key[x] - y) % 24) for x, y in zip(u, o)]


def search_any(c, fam, seed):
    kind, which, mode = FAMILIES[fam]
    todo = {}
    for s in settings(kind):
        pz = puzzle(*read_off(c, which, mode, s), kind)
        todo.setdefault(pz[3], (s, pz))
    rank = [(0.0, k, s, pz) for k, (s, pz) in enumerate(todo.values())]
    if kind != 'two':
        rank = sorted(((solve(pz, QUICK, Z.derive_seed(seed, 'q', k))[0], k, s, pz) for _, k, s, pz in rank),
                      key=lambda r: -r[0])[:KEEP]
    best = None
    for _, k, s, pz in rank:
        v, p = solve(pz, FULL_TWO if kind == 'two' else FULL, Z.derive_seed(seed, 'f', k))
        if best is None or v > best['stat']:
            best = dict(stat=round(v, 5), text=Z.text_of(p), setting=label(s))
    return best


def search_notebook(c):
    out = {}
    for mode in 'SL':
        best = None
        for s in settings('notebook'):
            keep, off = read_off(c, 'all', mode, s)
            P = (np.array(keep) - np.array(off) + np.arange(24)[:, None]) % 24
            sc = V.Q[((P[:, :-3] * 24 + P[:, 1:-2]) * 24 + P[:, 2:-1]) * 24 + P[:, 3:]].sum(1) / (len(keep) - 3)
            k = int(sc.argmax())
            if best is None or sc[k] > best[0]:
                best = (float(sc[k]), Z.text_of([int(x) for x in P[k]]), f"{label(s)}, start {k}")
        out[mode] = [round(best[0], 5), best[1], best[2]]
    return out


def copy_of(seq, seed):
    rng = random.Random(seed)
    while True:
        c = M.doublet_shuffle(list(seq), rng)
        if all(len(separate(c, w)) == n for w, n in N_SIGNALS.items()) and c != list(seq):
            return c


def job(fam, kind, n, seq):
    seed, plain = Z.derive_seed(SEED, 'wheel2', fam, kind, n), None
    if kind == 'real':
        c = list(seq)
    elif kind == 'copies':
        c = copy_of(seq, Z.derive_seed(SEED, 'wheel2copy', n))              # the same copies for every family
    else:
        c, plain = plant(fam, seed, 0 if n % 2 == 0 else 2)[:2]
    r = dict(modes=search_notebook(c)) if fam == 'WN' else search_any(c, fam, seed)
    if plain is not None:
        t = Z.text_of(plain)
        texts = [v[1] for v in r['modes'].values()] if fam == 'WN' else [r['text']]
        r['right'] = max(sum(a == b for a, b in zip(x, t)) / len(t) if len(x) == len(t) else 0 for x in texts)
        r['misread'] = 0 if n % 2 == 0 else 2
    if kind == 'copies':
        r.pop('text', None)
    return r


def init_worker(corpus):
    Z.signal.signal(Z.signal.SIGINT, Z.signal.SIG_IGN)
    V.setup(corpus)


# ============================================================== report
def values(state, fam, kind):
    rows = state['st'][fam][kind]
    if fam != 'WN':
        return [r['stat'] for r in rows]
    cop = state['st'][fam]['copies']
    if len(cop) < 10:
        return []
    ref = {}
    for m in 'SL':
        x = [r['modes'][m][0] for r in cop]
        ref[m] = (statistics.fmean(x), statistics.stdev(x))
    return [max((r['modes'][m][0] - a) / b for m, (a, b) in ref.items()) for r in rows]


def summary(state, fam):
    real, cop, pl = (values(state, fam, k) for k in ('real', 'copies', 'planted'))
    if not real or len(cop) < 10:
        return None
    x = statistics.median(real)
    done = all(len(state['st'][fam][k]) >= state['target'][k] for k in TARGET)
    q = float(np.quantile(cop, 1 - LINE))
    pw = {m: [v > q for v, r in zip(pl, state['st'][fam]['planted']) if r['misread'] == m] for m in (0, 2)}
    power = statistics.fmean(pw[0] + pw[2]) if pl else 0.0
    p = V.pval(x, cop)
    v = ('running' if not done else 'PAST THE LINE: read the text' if p < LINE else
         'no sign' if power >= 0.5 else 'INCONCLUSIVE (low power)')
    return dict(x=x, p=p, mean=statistics.fmean(cop), q=q, n=len(cop), power=power, verdict=v,
                p0=statistics.fmean(pw[0]) if pw[0] else 0, p2=statistics.fmean(pw[2]) if pw[2] else 0)


def build_report(state):
    L = ["DORABELLA WHEEL 2 REPORT: all the half-turns as signals, two disks and a shift key",
         f"started {state['started']}   written {V.iso()}   sessions {state['sessions']}   computing {H.fmt_secs(state['elapsed'])}",
         f"Line: p < {LINE:.4f} ({len(FAMILIES)} families). p is against pair-preserving copies with 23 separate signals, 13 of them same-loop.", "",
         "family  cipher    copies    line      p        copies done  power (0 misread, 2 misread)  verdict"]
    for f in FAMILIES:
        s = summary(state, f)
        L.append(f"{f}      waiting" if s is None else
                 f"{f}     {s['x']:8.3f}  {s['mean']:8.3f}  {s['q']:8.3f}  {s['p']:.4f}   {s['n']:5d}        "
                 f"{s['power']:4.0%} ({s['p0']:.0%}, {s['p2']:.0%})".ljust(94) + s['verdict'])
    L += [""] + [f"{f}  {d}" for f, d in DESC.items()]
    L += ["", "BEST READINGS OF THE CIPHER (a pass must read as English)"]
    for f in FAMILIES:
        rows = state['st'][f]['real']
        if rows and f != 'WN':
            r = max(rows, key=lambda r: r['stat'])
            L += [f"{f}  {r['stat']:.3f}  {r['text']}", f"      {r['setting']}"]
        elif rows:
            for m, v in rows[0]['modes'].items():
                L += [f"WN counted as {m}  {v[0]:.3f}  {v[1]}", f"      {v[2]}"]
    return '\n'.join(L + ["", "LOG (last 12 lines)"] + ['  ' + x for x in state['log'][-12:]]) + '\n'


# ============================================================== running
def make_pool(corpus, workers):
    return Z.mp.Pool(workers, initializer=init_worker, initargs=(corpus,)) if workers > 1 else None


def next_unit(state, only):
    for kind in ('real', 'planted', 'copies'):
        for f in FAMILIES:
            left = state['target'][kind] - len(state['st'][f][kind])
            if f in only and left > 0:
                return f, kind, left
    return None


def selftest(corpus, workers):
    print("SELF-TEST. The cipher is not scored here: planted messages and scrambled copies only.")
    seq = V.ring_cipher()
    assert len(seq) == 87 and sum(is_signal(a, b, 'all') for a, b in zip(seq, seq[1:])) == 27
    assert {w: len(separate(seq, w)) for w in N_SIGNALS} == N_SIGNALS
    print("  signals: 27 half-turns, 23 of them separate; 13 with the same loops, ok")
    n, seen = 0, set()
    for f, (kind, which, mode) in FAMILIES.items():
        for i in range(120):
            c, plain, s, m, clean, key = plant(f, Z.derive_seed('t', f, i), 0)
            assert c == clean and len(c) == 87
            keep, off = read_off(c, which, m, s)
            assert [symbol_for(L, o, kind, key) for L, o in zip(plain, off)] == keep
            if f != 'WN':
                u, o, blocks, _ = puzzle(keep, off, kind)
                k = [0] * 48
                for b in range(blocks):
                    for j in range(24):
                        k[(key[b][j] if kind == 'two' else key[j]) + 24 * b] = j
                got = [(k[x] - y) % 24 for x, y in zip(u, o)]
                lag = 0 if kind != 'disk' else (got[0] - plain[0]) % 24
                assert [(g - lag) % 24 for g in got] == plain
            n += 1
            seen.add((f, m, s))
    print(f"  {n:,} planted messages written and read back, {len(seen)} different settings, ok")
    for i in range(20):
        c = copy_of(seq, i)
        assert sorted(zip(c, c[1:])) == sorted(zip(seq, seq[1:]))
    print("  copies keep every neighbouring pair and the number of separate signals, ok")
    pool = make_pool(corpus, workers)
    try:
        total = 0.0
        for f in FAMILIES:
            Z.run_jobs(pool, job, [(f, 'copies', 900000 + i, seq) for i in range(workers)])       # warms up
            t0 = time.time()
            Z.run_jobs(pool, job, [(f, 'copies', 910000 + i, seq) for i in range(2 * workers)])
            dt = (time.time() - t0) / (2 * workers)
            total += dt * sum(TARGET.values())
            r = Z.run_jobs(pool, job, [(f, 'planted', 920000 + 2 * i, seq) for i in range(4)])
            print(f"  {f}: letters right in 4 planted messages {', '.join(format(x['right'], '.0%') for x in r)}; {dt:.2f}s a copy", flush=True)
        print(f"  TIME on {workers} workers: about {H.fmt_secs(total)} for everything if the laptop keeps this speed; allow double")
    finally:
        if pool:
            pool.terminate()
            pool.join()


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--only', nargs='+', choices=list(FAMILIES), default=list(FAMILIES))
    ap.add_argument('--hours', type=float, default=0, help='stop after this many hours')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--out', default='wheel2_out')
    ap.add_argument('--corpus', default='english.txt')
    args = ap.parse_args()
    args.workers = max(1, args.workers)
    begin = V.iso()
    print(f"START {begin}", flush=True)
    V.setup(args.corpus)
    if args.selftest:
        selftest(args.corpus, args.workers)
        print(f"START {begin}\nEND   {V.iso()}")
        return
    sp, rp, lp = (os.path.join(args.out, x) for x in ('state.json', 'report.txt', 'log.txt'))
    seq = V.ring_cipher()
    if os.path.exists(sp):
        with open(sp, encoding='utf-8') as fh:
            state = json.load(fh)
        if state['version'] != VERSION or state['seq'] != seq:
            raise SystemExit(f"{sp} belongs to another version or transcription. Rename the folder {args.out} and run again.")
    elif args.report_only:
        raise SystemExit(f"no saved work in {args.out}")
    else:
        state = dict(version=VERSION, seed=SEED, seq=seq, started=V.iso(), elapsed=0.0, sessions=0,
                     target=dict(TARGET), st={f: {k: [] for k in TARGET} for f in FAMILIES}, log=[])
    if args.report_only:
        Z.write_text(rp, build_report(state))
        print(f"wrote {rp}\nSTART {begin}\nEND   {V.iso()}")
        return
    os.makedirs(args.out, exist_ok=True)

    def log(msg):
        line = f"{V.iso()} {msg}"
        print(line, flush=True)
        state['log'] = (state['log'] + [line])[-300:]
        with open(lp, 'a', encoding='utf-8') as fh:
            fh.write(line + '\n')

    state['sessions'] += 1
    log(f"START session {state['sessions']}, workers {args.workers}")
    Z.keep_awake()
    pool = make_pool(args.corpus, args.workers)
    t_begin = time.time()
    try:
        while True:
            if args.hours and time.time() - t_begin > args.hours * 3600:
                log("hour limit reached")
                break
            unit = next_unit(state, args.only)
            if unit is None:
                log("all finished")
                break
            f, kind, left = unit
            size = min(left, (200 if f == 'WN' else 4 * args.workers) if kind == 'copies' else 2 * args.workers)
            k = len(state['st'][f][kind])
            t0 = time.time()
            state['st'][f][kind] += Z.run_jobs(pool, job, [(f, kind, k + i, seq) for i in range(size)])
            state['elapsed'] += time.time() - t0
            msg = f"{f} {kind} {k + size}/{state['target'][kind]}  ({H.fmt_secs(time.time() - t0)})"
            s = summary(state, f)
            if s:
                msg += f"  p so far {s['p']:.4f}"
            log(msg)
            Z.save_json(sp, state)
            Z.write_text(rp, build_report(state))
    except KeyboardInterrupt:
        log("Stopped by Ctrl+C. Finished work is saved; the same command resumes.")
    finally:
        if pool:
            pool.terminate()
            pool.join()
        log(f"END session, {H.fmt_secs(time.time() - t_begin)}")
        Z.save_json(sp, state)
        Z.write_text(rp, build_report(state))
        print(f"START {begin}\nEND   {V.iso()}\nreport: {rp}")


if __name__ == '__main__':
    Z.mp.freeze_support()
    main()
