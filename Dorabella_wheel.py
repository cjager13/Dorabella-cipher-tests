#!/usr/bin/env python3
"""
Dorabella_wheel.py  -  are the same-loop half-turns signals to turn a cipher wheel?

HOW TO RUN
  python -m pip install numba                 # once; you have it if Dorabella_tolerant2.py ran
  python Dorabella_wheel.py --selftest        # checks and a time estimate; the cipher is not scored
  python Dorabella_wheel.py                   # the run; results in wheel_out
  python Dorabella_wheel.py --report-only     # rewrite the report from saved work
Ctrl+C stops and saves. The same command resumes. It stops by itself when it is finished.

NEEDS Dorabella_notebook.py and everything it needs, Dorabella_transcription.csv, english.txt, numpy, numba.

THE IDEA (Cooper W. Jager, 26 December 2026)
  Thirteen times the Dorabella follows a symbol with the same shape turned half round, with the same
  number of loops. Perhaps each of these pairs is a tumbler of a lock falling into place: a signal to
  turn the wheel that matches letters to symbols. One loop may mean one step, two loops two steps and
  three loops three steps. Pairs that open towards each other and pairs that open away from each other
  may turn the wheel in opposite directions.

THE WHEEL
  The 24 symbols stand round a ring in the order of Elgar's notebook table: the three loop counts at
  one direction, then the next direction. Turning it by one LETTER moves on one symbol; turning it by
  45 DEGREES moves on three, so that every symbol keeps its loops and turns by one direction. A signal
  is two neighbouring symbols that stand exactly opposite on this ring. Signals are read from left to
  right and never share a symbol.

RULES (frozen 26 December 2026, before this script had scored the cipher; settings chosen on planted messages)
  WB  ANY KEY, BOTH SYMBOLS ARE SIGNAL. A pair is not part of the message. 61 letters are left.
  WS  ANY KEY, THE SECOND SYMBOL IS THE SIGNAL. The first is a letter, the turned copy is not. 74 letters.
  WL  ANY KEY, ALL SYMBOLS ARE LETTERS. The wheel turns whenever such a pair happens to come up, either
      after the pair or between its two symbols. 87 letters.
  WN  ELGAR'S NOTEBOOK KEY, all three ways of counting and all 24 starting positions of the wheel.
  In every family the search tries each combination of:
      HOW FAR    one step for each loop (1, 2, 3), or one step for every signal
      STEP       one letter, or 45 degrees
      WHICH WAY  every signal turns the same way, or pairs opening towards each other turn one way
                 and pairs opening away the other. For pairs that open up and down, neither fits, so
                 they may count as "towards", as "away", or not turn the wheel at all.
      Each also with the wheel turning the opposite way.
  That is 32 settings (64 for WL). A copy gets the same choice of settings as the cipher.
  Statistic: the best average quadgram score. WN: each way of counting is measured against the copies
  in standard deviations, and the best of the three counts. Cipher: median of 5 searches.
  Comparison: 1,000 pair-preserving copies. They keep all 27 half-turns and move them about. Only copies
  that also give 13 separate signals are used, so every copy leaves the same number of letters.
  Four families, so the line is p < 0.05 / 4 = 0.0125. No early stop. A pass must also READ as English.
  Power: 80 planted messages per family, half with 2 misread symbols, each with a random setting.
  Below 50% at the line, a miss is INCONCLUSIVE.
  Forward reading only. The consensus transcription (symbols 23, 32, 34, 85, 86 = 14, 11, 12, 14, 12).

KNOWN BEFORE WRITING: the number and places of the half-turns, and that English through the notebook key
  gives 5.8 same-loop half-turns on average. No wheel setting had been scored.
  Power on 120 planted messages, at the line (0 misread, 2 misread): WB 90%, 60%; WS 98%, 77%;
  WL 100%, 83%; WN 100%, 100%.
A WARNING, ALSO KNOWN BEFORE THE RUN: the wheel accounts for the 13 same-loop half-turns, not for the
  other 14. Planted WB and WS messages show about 7 of those, and 14 or more in about 1 in 100. In WL
  the signals are accidents of spelling, and English gives 13 or more in only 1 passage in 1,000 or fewer.
NOT TESTED HERE: signals from half-turns with different loop counts, a wheel in another symbol order, an
  A to Z letter ring sliding against jumbled symbols, other reading orders.
"""
import argparse
import json
import math
import os
import random
import statistics
import sys
import time
import datetime

import numpy as np

try:
    from numba import njit
except ImportError:
    raise SystemExit("This script needs the free package numba. Install it once with:\n"
                     "    python -m pip install numba\nthen run the script again.")

import Dorabella_notebook as NB              # applies Elgar's notebook key

Z = NB.Z
H, M = Z.H, Z.M
VERSION = 1
SEED = 1897
FAMILIES = {'WB': 'any key, both symbols of a pair are signal (61 letters)',
            'WS': 'any key, the second symbol of a pair is signal (74 letters)',
            'WL': 'any key, all symbols are letters (87 letters)',
            'WN': "Elgar's notebook key, all three ways of counting"}
LINE = 0.05 / len(FAMILIES)
TARGET = {'real': 5, 'planted': 80, 'copies': 1000}
CONSENSUS = {23: 14, 32: 11, 34: 12, 85: 14, 86: 12}
SIGNALS = 13
QUICK = (2, 6000)                            # restarts, steps: every setting
FULL = (12, 40000)                           # restarts, steps: the best settings of the quick round
KEEP = 12
Q = None
LETTERS = None

FAR = ('loops', 'one')
STEP = {'letter': 1, '45 degrees': 3}
WAY = [('same way', 1, 1, 1)] + [('towards/away, up-down ' + n, 1, -1, v) for n, v in
                                 (('no turn', 0), ('as towards', 1), ('as away', -1))]


def iso():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')


def settings(mode):
    return [(far, st, w, g, tm) for far in FAR for st in STEP for w in range(4) for g in (1, -1)
            for tm in ((0, 1) if mode == 'WL' else (0,))]


def label(s):
    far, st, w, g, tm = s
    return (f"{'one step per loop' if far == 'loops' else 'one step per signal'}, step = {st}, {WAY[w][0]}"
            f"{', reversed' if g < 0 else ''}{', turning inside the pair' if tm else ''}")


# ============================================================== the wheel
def ring_of(code):
    """Place on the ring, 0-23 = the letter it stands for in the notebook key."""
    return Z.ELGAR[Z.slot_of(code)]


def direction(w):
    return (w // 3 + 2) % 8 + 1              # 1 up, 3 right, 5 down, 7 left


def loops(w):
    return w % 3 + 1


def turn_of(first, s):
    """How far a signal turns the wheel, from its first symbol."""
    far, st, w, g, _ = s
    d = direction(first)
    _, towards, away, updown = WAY[w]
    sign = towards if d in (2, 3, 4) else away if d in (6, 7, 8) else updown
    return g * sign * STEP[st] * (loops(first) if far == 'loops' else 1)


def signals_of(c):
    out, i = [], 0
    while i < len(c) - 1:
        if (c[i] - c[i + 1]) % 24 == 12:
            out.append(i)
            i += 2
        else:
            i += 1
    return out


def unwind(c, sig, mode, s):
    """Take the wheel's turns out again. What is left is a one-key message."""
    out, at, off, i = [], set(sig), 0, 0
    while i < len(c):
        if i in at:
            t = turn_of(c[i], s)
            if mode == 'WS':
                out.append((c[i] - off) % 24)
            elif mode == 'WL':
                out.append((c[i] - off) % 24)
                out.append((c[i + 1] - off - (t if s[4] else 0)) % 24)
            off += t
            i += 2
        else:
            out.append((c[i] - off) % 24)
            i += 1
    return out


def wind(plain, key, mode, s, rng, signals):
    """Encipher letters (0-23) through key (letter -> ring place). Returns symbols, or None if the
    message shows a signal by accident where the writer meant none."""
    n, off, c, meant = len(plain), 0, [], []
    if mode == 'WL':
        for L in plain:
            x = (key[L] + off) % 24
            if c and (not meant or meant[-1] != len(c) - 2):
                if (c[-1] - x) % 24 == 12 and not s[4]:
                    meant.append(len(c) - 1)
                    off += turn_of(c[-1], s)
                elif s[4] and (key[L] + off + turn_of(c[-1], s) - c[-1]) % 24 == 12:
                    off += turn_of(c[-1], s)
                    x = (key[L] + off) % 24
                    meant.append(len(c) - 1)
                elif s[4] and (c[-1] - x) % 24 == 12:
                    return None                                  # cannot be written without a signal
            c.append(x)
        return c if signals_of(c) == meant else None
    gaps = rng.sample(range(0 if mode == 'WB' else 1, n + 1), len(signals))
    todo = dict(zip(sorted(gaps), rng.sample(signals, len(signals))))
    for i in range(n + 1):
        if i in todo:
            first = todo[i] if mode == 'WB' else c.pop()
            meant.append(len(c))
            c += [first, (first + 12) % 24]
            off += turn_of(first, s)
        if i < n:
            c.append((key[plain[i]] + off) % 24)
    return c if signals_of(c) == meant else None


# ============================================================== the search
@njit(cache=False)
def anneal(QT, u, restarts, steps, T0, T1, seed):
    np.random.seed(seed)
    n = len(u)
    cnt = np.zeros(24, np.int64)
    pos = np.zeros((24, n), np.int64)
    for i in range(n):
        pos[u[i], cnt[u[i]]] = i
        cnt[u[i]] += 1
    p = np.zeros(n, np.int64)
    mark = np.zeros(n, np.int64)
    tick = 0
    win = np.zeros(n, np.int64)
    best, bestkey = -1e18, np.zeros(24, np.int64)
    fac = (T1 / T0) ** (1.0 / steps)
    for _ in range(restarts):
        key = np.random.permutation(24)
        for i in range(n):
            p[i] = key[u[i]]
        cur = 0.0
        for q in range(n - 3):
            cur += QT[((p[q] * 24 + p[q + 1]) * 24 + p[q + 2]) * 24 + p[q + 3]]
        T = T0
        for _it in range(steps):
            T *= fac
            a = np.random.randint(0, 24)
            b = np.random.randint(0, 23)
            if b >= a:
                b += 1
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
                    p[pos[x, k]] = key[x]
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
                        p[pos[x, k]] = key[x]
    return best / (n - 3), bestkey


def shape(u):
    """Two streams that differ only by names of symbols are the same puzzle for an unknown key."""
    names = {}
    return tuple(names.setdefault(x, len(names)) for x in u)


def search_any(c, mode, seed, quick=None, full=None, keep=None):
    quick, full, keep = quick or QUICK, full or FULL, keep or KEEP
    sig = signals_of(c)
    todo = {}
    for s in settings(mode):
        u = unwind(c, sig, mode, s)
        todo.setdefault(shape(u), (s, u))
    rank = []
    for k, (s, u) in enumerate(todo.values()):
        v, _ = anneal(Q, np.array(u, np.int64), *quick, Z.SA_T0, Z.SA_T1, Z.derive_seed(seed, 'q', k) % 2**32)
        rank.append((v, k, s, u))
    rank.sort(key=lambda r: -r[0])
    best = None
    for _, k, s, u in rank[:keep]:
        v, key = anneal(Q, np.array(u, np.int64), *full, Z.SA_T0, Z.SA_T1, Z.derive_seed(seed, 'f', k) % 2**32)
        if best is None or v > best['stat']:
            best = dict(stat=round(float(v), 5), text=Z.text_of([int(key[x]) for x in u]), setting=label(s))
    return best


def search_notebook(c):
    sig, out = signals_of(c), {}
    for mode in ('WB', 'WS', 'WL'):
        best = None
        for s in settings(mode):
            u = np.array(unwind(c, sig, mode, s), np.int64)
            P = (u[None, :] + np.arange(24)[:, None]) % 24
            sc = Q[((P[:, :-3] * 24 + P[:, 1:-2]) * 24 + P[:, 2:-1]) * 24 + P[:, 3:]].sum(1) / (len(u) - 3)
            k = int(sc.argmax())
            if best is None or sc[k] > best[0]:
                best = (float(sc[k]), Z.text_of([int(x) for x in P[k]]), f"{label(s)}, start {k}")
        out[mode] = [round(best[0], 5), best[1], best[2]]
    return out


# ============================================================== copies and planted messages
def ring_cipher():
    seq, _ = Z.load_seq()
    seq = list(seq)
    for k, v in CONSENSUS.items():
        seq[k - 1] = v
    return [ring_of(x) for x in seq]


def copy_of(seq, seed):
    rng = random.Random(seed)
    while True:
        c = M.doublet_shuffle(list(seq), rng)
        if len(signals_of(c)) == SIGNALS and c != list(seq):
            return c


def plant(fam, seq, seed, misread):
    """A planted message written by the family's own rule. Returns symbols, letters, setting."""
    rng = random.Random(seed)
    firsts = [seq[i] for i in signals_of(seq)]
    mode = rng.choice(('WB', 'WS', 'WL')) if fam == 'WN' else fam
    s = rng.choice(settings(mode))
    n = {'WB': 61, 'WS': 74, 'WL': 87}[mode]
    while True:
        a = rng.randrange(len(LETTERS) - 87)
        plain = [int(x) for x in LETTERS[a:a + n]]
        if fam == 'WN':
            t = rng.randrange(24)
            key = [(x + t) % 24 for x in range(24)]
        else:
            key = list(range(24))
            rng.shuffle(key)
        c = wind(plain, key, mode, s, rng, firsts)
        if c is None or (mode == 'WL' and len(signals_of(c)) < 6):
            continue
        break
    clean = list(c)
    for q in rng.sample(range(87), misread):                    # one direction out
        c[q] = (c[q] + rng.choice((3, -3))) % 24
    return c, plain, s, mode, clean


def job(fam, kind, n, seq):
    seed = Z.derive_seed(SEED, 'WN' if fam == 'WN' else fam, kind, n)
    if kind == 'real':
        c, plain = list(seq), None
    elif kind == 'copies':
        c, plain = copy_of(seq, Z.derive_seed(SEED, 'copy', n)), None      # the same copies for every family
    else:
        c, plain, _, _, _ = plant(fam, seq, seed, 0 if n % 2 == 0 else 2)
    r = search_notebook(c) if fam == 'WN' else search_any(c, fam, seed)
    out = dict(modes=r) if fam == 'WN' else r
    if plain is not None:
        t = Z.text_of(plain)
        texts = [v[1] for v in r.values()] if fam == 'WN' else [r['text']]
        out['right'] = max(sum(a == b for a, b in zip(x, t)) / len(t) if len(x) == len(t) else 0 for x in texts)
        out['misread'] = 0 if n % 2 == 0 else 2
    if kind == 'copies':
        out.pop('text', None)
    return out


def init_worker(corpus):
    global Q, LETTERS
    Z.signal.signal(Z.signal.SIGINT, Z.signal.SIG_IGN)
    setup(corpus)


def setup(corpus):
    global Q, LETTERS
    Z.init_tables(corpus)
    Q = Z.QT
    import Dorabella_language as LANG
    LETTERS = np.array([H.LIDX[ch] for ch in H.fold_base(LANG.load_letters(corpus))], np.int64)


# ============================================================== report
def values(state, fam, kind):
    """The family's statistic for each search of one kind."""
    rows = state['st'][fam][kind]
    if fam != 'WN':
        return [r['stat'] for r in rows]
    cop = state['st'][fam]['copies']
    if len(cop) < 10:
        return []
    ref = {}
    for m in ('WB', 'WS', 'WL'):
        x = [r['modes'][m][0] for r in cop]
        ref[m] = (statistics.fmean(x), statistics.stdev(x))
    return [max((r['modes'][m][0] - a) / b for m, (a, b) in ref.items()) for r in rows]


def pval(x, ref):
    return (1 + sum(v >= x - 1e-12 for v in ref)) / (1 + len(ref))


def summary(state, fam):
    real, cop, pl = (values(state, fam, k) for k in ('real', 'copies', 'planted'))
    if not real or len(cop) < 10:
        return None
    x = statistics.median(real)
    done = all(len(state['st'][fam][k]) >= state['target'][k] for k in TARGET)
    qs = np.quantile(cop, 1 - LINE)
    rows = state['st'][fam]['planted']
    pw = {m: [v > qs for v, r in zip(pl, rows) if r['misread'] == m] for m in (0, 2)}
    power = statistics.fmean(pw[0] + pw[2]) if pl else 0.0
    p = pval(x, cop)
    v = ('running' if not done else 'PAST THE LINE: read the text' if p < LINE else
         'no sign' if power >= 0.5 else 'INCONCLUSIVE (low power)')
    return dict(x=x, p=p, mean=statistics.fmean(cop), q=float(qs), n=len(cop), power=power,
                p0=statistics.fmean(pw[0]) if pw[0] else 0, p2=statistics.fmean(pw[2]) if pw[2] else 0, verdict=v)


def build_report(state):
    L = ["DORABELLA WHEEL REPORT: same-loop half-turns as signals to turn the wheel",
         f"started {state['started']}   written {iso()}   sessions {state['sessions']}   computing {H.fmt_secs(state['elapsed'])}",
         f"Line: p < {LINE:.4f} (4 families). p is against pair-preserving copies with 13 signals each.", "",
         "family  cipher    copies    line      p        copies done  power (0 misread, 2 misread)  verdict"]
    for f in FAMILIES:
        s = summary(state, f)
        if s is None:
            L.append(f"{f}      waiting")
            continue
        L.append(f"{f}     {s['x']:8.3f}  {s['mean']:8.3f}  {s['q']:8.3f}  {s['p']:.4f}   {s['n']:5d}        "
                 f"{s['power']:4.0%} ({s['p0']:.0%}, {s['p2']:.0%})              {s['verdict']}")
    L += [""] + [f"{f}  {d}" for f, d in FAMILIES.items()]
    L += ["", "BEST READINGS OF THE CIPHER (a pass must read as English)"]
    for f in FAMILIES:
        rows = state['st'][f]['real']
        if rows and f != 'WN':
            r = max(rows, key=lambda r: r['stat'])
            L += [f"{f}  {r['stat']:.3f}  {r['text']}", f"      {r['setting']}"]
        elif rows:
            for m, v in rows[0]['modes'].items():
                L += [f"WN counted as {m}  {v[0]:.3f}  {v[1]}", f"      {v[2]}"]
    L += ["", "LOG (last 12 lines)"] + ['  ' + x for x in state['log'][-12:]]
    return '\n'.join(L) + '\n'


# ============================================================== running
def make_pool(corpus, workers):
    return Z.mp.Pool(workers, initializer=init_worker, initargs=(corpus,)) if workers > 1 else None


def close(pool):
    if pool:
        pool.terminate()
        pool.join()


def next_unit(state, only):
    for kind in ('real', 'planted', 'copies'):
        for f in FAMILIES:
            left = state['target'][kind] - len(state['st'][f][kind])
            if f in only and left > 0:
                return f, kind, left
    return None


def selftest(corpus, workers):
    print("SELF-TEST. The cipher is not scored here: planted messages and scrambled copies only.")
    seq = ring_cipher()
    sig = signals_of(seq)
    assert len(seq) == 87 and len(sig) == SIGNALS
    for a in range(1, 9):
        for l in (1, 2, 3):
            w = ring_of(l * 10 + a)
            assert (direction(w), loops(w)) == (a, l)
            assert ring_of(l * 10 + a % 8 + 1) == (w + 3) % 24 and ring_of(l * 10 + (a + 3) % 8 + 1) == (w + 12) % 24
    print("  the ring: next symbol = next letter, three places = 45 degrees, twelve places = a half-turn, ok")
    rng = random.Random(5)
    n = 0
    for mode in ('WB', 'WS', 'WL'):
        for s in settings(mode):
            for t in range(400):
                k = list(range(24))
                rng.shuffle(k)
                a = rng.randrange(len(LETTERS) - 87)
                plain = [int(x) for x in LETTERS[a:a + {'WB': 61, 'WS': 74, 'WL': 87}[mode]]]
                c = wind(plain, k, mode, s, rng, [seq[i] for i in sig])
                if c is not None:
                    assert len(c) == 87
                    inv = Z.inverse(k)
                    assert [inv[x] for x in unwind(c, signals_of(c), mode, s)] == plain
                    n += 1
    print(f"  {n:,} planted messages locked and unlocked again in all 128 settings, ok")
    for i in range(20):
        c = copy_of(seq, i)
        assert len(signals_of(c)) == SIGNALS and sorted(zip(c, c[1:])) == sorted(zip(seq, seq[1:]))
    print("  copies keep every neighbouring pair and 13 signals, ok")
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
            print(f"  {f}: letters right in 4 planted messages {', '.join(format(x['right'], '.0%') for x in r)}; "
                  f"{dt:.2f}s a copy", flush=True)
        print(f"  TIME on {workers} workers: about {H.fmt_secs(total)} for everything")
    finally:
        close(pool)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--only', nargs='+', choices=list(FAMILIES), default=list(FAMILIES))
    ap.add_argument('--hours', type=float, default=0, help='stop after this many hours')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--out', default='wheel_out')
    ap.add_argument('--corpus', default='english.txt')
    args = ap.parse_args()
    args.workers = max(1, args.workers)
    begin = iso()
    print(f"START {begin}", flush=True)
    setup(args.corpus)
    if args.selftest:
        selftest(args.corpus, args.workers)
        print(f"START {begin}\nEND   {iso()}")
        return
    sp, rp, lp = (os.path.join(args.out, x) for x in ('state.json', 'report.txt', 'log.txt'))
    seq = ring_cipher()
    if os.path.exists(sp):
        with open(sp, encoding='utf-8') as fh:
            state = json.load(fh)
        if state['version'] != VERSION or state['seq'] != seq:
            raise SystemExit(f"{sp} belongs to another version or transcription. Rename the folder {args.out} and run again.")
    elif args.report_only:
        raise SystemExit(f"no saved work in {args.out}")
    else:
        state = dict(version=VERSION, seed=SEED, seq=seq, started=iso(), elapsed=0.0, sessions=0,
                     target=dict(TARGET), st={f: {k: [] for k in TARGET} for f in FAMILIES}, log=[])
    if args.report_only:
        Z.write_text(rp, build_report(state))
        print(f"wrote {rp}\nSTART {begin}\nEND   {iso()}")
        return
    os.makedirs(args.out, exist_ok=True)

    def log(msg):
        line = f"{iso()} {msg}"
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
        close(pool)
        log(f"END session, {H.fmt_secs(time.time() - t_begin)}")
        Z.save_json(sp, state)
        Z.write_text(rp, build_report(state))
        print(f"START {begin}\nEND   {iso()}\nreport: {rp}")


if __name__ == '__main__':
    Z.mp.freeze_support()
    main()
