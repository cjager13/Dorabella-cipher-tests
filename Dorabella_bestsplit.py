#!/usr/bin/env python3
"""
Dorabella_bestsplit.py  -  could any simple key turn English into the Dorabella's posture blocks?

HOW TO RUN
  python Dorabella_bestsplit.py --selftest       # checks and a time estimate
  python Dorabella_bestsplit.py                  # the run; results in bestsplit_out
  python Dorabella_bestsplit.py --report-only    # rewrite the report from saved work
Ctrl+C stops and saves. The same command resumes. It stops by itself when it is finished.

NEEDS Dorabella_wheel.py and everything it needs (numpy, numba, english.txt, the transcription).
Uses german.txt, french.txt, italian.txt and latin.txt too, if they are there.

THE POSTURE BLOCKS (found by christophemarc, confirmed by Frostbyrne)
  Group 1 is up, up-left, down and down-right; Group 2 is up-right, right, down-left and left. The
  Dorabella changes group only 18 times in 86 steps, and 26 of its 87 symbols are in the smaller group.

THE QUESTION (Cooper W. Jager and Claude, 26 December 2026)
  Each group holds 12 of the 24 symbols. In a simple cipher, one letter for each symbol, every key
  therefore splits the alphabet into two halves of 12 letters. No other fact about the key matters here.
  There are 1,352,078 splits, so all of them are tried and no search luck is involved.

RULES (frozen 26 December 2026, before any split had been counted)
  A passage MATCHES under a split if it changes half 18 times or fewer AND the smaller half has 26
  letters or more. The second condition stops a split from winning by putting only rare letters in one half.
  Q1  THE KEY MADE FOR THE PASSAGE. For each of 2,000 English passages of 87 letters, the split that suits
      that very passage best is found. How many passages can be made to match at all?
      THE VERDICT RESTS ON THIS ONE. Under 1% of passages: RULED OUT, no simple key on ordinary English
      makes the blocks. 1% to 5%: VERY UNLIKELY. Over 5%: POSSIBLE, a lucky key could do it.
  Q2  THE BEST KEY FOR ENGLISH. The one split that gives English the most matching passages. It is chosen
      on one half of 40,000 passages and measured on the other half.
  Q3  LUCK. English with a random key, allowing the best of all 35 ways to divide eight directions into
      two fours, as people did when they found the blocks. 200,000 passages. The notebook key too.
  Q1 and Q2 are repeated for German, French, Italian and Latin, for information.
  Also for information: the number of changes over the 1,024 readings of the uncertain symbols.

WHAT IT CAN AND CANNOT SAY
  RULED OUT covers one symbol for one letter, 24 letters, forwards or backwards. It says nothing about ciphers
  with several symbols for a letter, changing alphabets, decoys, word breaks or a habit of the hand laid on
  top. POSSIBLE does not mean likely: see Q3 for how lucky the key would have to be.
KNOWN BEFORE WRITING: the Dorabella's 18 changes and 26 symbols; that English through the notebook key never
  fell to 18 in 200,000 passages, and through random keys did so 2 times in 40,000.
"""
import argparse
import itertools
import json
import os
import random
import re
import time
import unicodedata

import numpy as np

import Dorabella_wheel as V                  # checks for numba; the notebook ring and the transcription
from numba import njit

Z, H = V.Z, V.H
VERSION, SEED = 1, 1897
CHANGES, SMALLER = 18, 26
LANGS = {'English': 'english.txt', 'German': 'german.txt', 'French': 'french.txt', 'Italian': 'italian.txt', 'Latin': 'latin.txt'}
PASSAGES = 2000
BATCH = 50
TOP = 3000                                   # Q2: splits looked at closely
Q2_PASSAGES = 40000
Q3_PASSAGES = 200000
GROUP1 = (1, 4, 5, 8)
MASKS = None


def letters_of(path):
    """Letters 0-23 (J with I, V with U), accents removed, Project Gutenberg notices cut off."""
    with open(path, encoding='utf-8', errors='ignore') as fh:
        t = fh.read()
    a, b = re.search(r'\*\*\* ?START OF[^\n]*\n', t), re.search(r'\*\*\* ?END OF', t)
    if a and b:
        t = t[a.end():b.start()]
    t = t.replace('\u00df', 'ss').replace('\u0153', 'oe').replace('\u00e6', 'ae')
    t = unicodedata.normalize('NFKD', t).upper()
    return np.array([H.LIDX[ch] for ch in H.fold_base(''.join(re.findall('[A-Z]', t)))], np.int64)


def all_masks():
    """Every way to put 12 of the 24 letters in one half. Letter 0 (A) is always in it."""
    m = np.arange(1 << 23, dtype=np.int64)
    n = np.zeros(1 << 23, dtype=np.int8)
    for b in range(23):
        n += ((m >> b) & 1).astype(np.int8)
    return (m[n == 11] << 1) | 1


@njit(cache=False)
def best_for(masks, x):
    """Fewest changes for one passage: under any split, and under splits whose smaller half has 26 or more."""
    n = len(x)
    freq = np.zeros(24, np.int64)
    pair = np.zeros((24, 24), np.int64)
    for i in range(n):
        freq[x[i]] += 1
        if i and x[i] != x[i - 1]:
            pair[min(x[i], x[i - 1]), max(x[i], x[i - 1])] += 1
    la, lb, lc = np.zeros(300, np.int64), np.zeros(300, np.int64), np.zeros(300, np.int64)
    k = 0
    for a in range(24):
        for b in range(a + 1, 24):
            if pair[a, b]:
                la[k], lb[k], lc[k] = a, b, pair[a, b]
                k += 1
    free, even, winner = 999, 999, 0
    for m in masks:
        t = 0
        for j in range(k):
            t += lc[j] * (((m >> la[j]) ^ (m >> lb[j])) & 1)
            if t >= free and t >= even:
                break
        else:
            free = min(free, t)
            if t < even:
                s = 0
                for a in range(24):
                    s += freq[a] * ((m >> a) & 1)
                if min(s, n - s) >= 26:
                    even, winner = t, m
    return free, even, winner


@njit(cache=False)
def average_changes(masks, P, freq):
    """For every split: average changes in 86 steps, and the share of letters in the first half."""
    out = np.zeros(len(masks))
    share = np.zeros(len(masks))
    for i in range(len(masks)):
        m = masks[i]
        t = s = 0.0
        for a in range(24):
            if (m >> a) & 1:
                s += freq[a]
                for b in range(24):
                    if not (m >> b) & 1:
                        t += P[a, b]
        out[i], share[i] = t, s
    return out, share


@njit(cache=False)
def matches(masks, X):
    """How many passages (rows of X) match under each split."""
    out = np.zeros(len(masks), np.int64)
    n = X.shape[1]
    for i in range(len(masks)):
        m = masks[i]
        for r in range(X.shape[0]):
            last = (m >> X[r, 0]) & 1
            t, s = 0, last
            for q in range(1, n):
                b = (m >> X[r, q]) & 1
                t += b != last
                s += b
                last = b
            if t <= 18 and min(s, n - s) >= 26:
                out[i] += 1
    return out


def halves(m):
    a = ''.join(ch for i, ch in enumerate(H.LETTERS) if (int(m) >> i) & 1)
    return a, ''.join(ch for ch in H.LETTERS if ch not in a)


def passages(L, n, *seed):
    rng = np.random.default_rng(Z.derive_seed(SEED, 'split', *seed))
    return L[rng.integers(0, len(L) - 87, n)[:, None] + np.arange(87)]


# ============================================================== the three questions
def init_worker():
    global MASKS
    Z.signal.signal(Z.signal.SIGINT, Z.signal.SIG_IGN)
    MASKS = all_masks()


def q1_job(rows):
    return [[int(v) for v in best_for(MASKS, np.array(x, np.int64))] for x in rows]


def q2(L, lang):
    """Best single split: chosen on one half of the passages, measured on the other."""
    P = np.bincount(L[:-1] * 24 + L[1:], minlength=576).reshape(24, 24) * 86.0 / (len(L) - 1)
    P = P + P.T
    freq = np.bincount(L, minlength=24) / len(L)
    masks = MASKS if MASKS is not None else all_masks()
    avg, share = average_changes(masks, P, freq)
    small = np.minimum(share, 1 - share)
    pool = np.zeros(0, np.int64)
    for least in (0.20, 0.25, 0.30):                                # more and more even splits
        ok = np.where(small >= least)[0]
        pool = np.union1d(pool, ok[np.argsort(avg[ok])[:TOP]])
    X = passages(L, Q2_PASSAGES, lang, 'q2')
    a, b = X[:Q2_PASSAGES // 2], X[Q2_PASSAGES // 2:]
    first = matches(masks[pool], a[:4000])
    pool = pool[np.argsort(-first, kind='stable')[:100]]
    k = pool[int(np.argmax(matches(masks[pool], a)))]
    hit = int(matches(masks[k:k + 1], b)[0])
    even = np.where(small >= SMALLER / 87)[0]
    j = even[int(np.argmin(avg[even]))]
    return dict(split=halves(masks[k]), avg=float(avg[k]), small=float(small[k]), hit=hit, of=len(b),
                even_avg=float(avg[j]), even_split=halves(masks[j]))


def q3(L):
    """Random keys and the notebook key, with the best of the 35 divisions of the directions."""
    rng = np.random.default_rng(Z.derive_seed(SEED, 'split', 'q3'))
    div = np.zeros((35, 24), np.int8)                               # rows: which symbols are in the first group
    for i, c in enumerate(itertools.combinations(range(2, 9), 3)):
        for w in range(24):
            div[i, w] = V.direction(w) in (1,) + c
    ours = [i for i in range(35) if all(div[i, w] == (V.direction(w) in GROUP1) for w in range(24))][0]
    out = {}
    X = passages(L, Q3_PASSAGES, 'q3')
    for name in ('random keys', 'notebook key'):
        any35 = one = 0
        low = 999
        for s in range(0, len(X), 5000):
            x = X[s:s + 5000]
            if name == 'random keys':
                keys = np.argsort(rng.random((len(x), 24)), axis=1)
                x = np.take_along_axis(keys, x, axis=1)
            g = div[:, x]                                           # 35 x passages x 87
            t = (g[:, :, 1:] != g[:, :, :-1]).sum(2)
            sm = g.sum(2)
            ok = (t <= CHANGES) & (np.minimum(sm, 87 - sm) >= SMALLER)
            any35 += int(ok.any(0).sum())
            one += int(ok[ours].sum())
            low = min(low, int(t[ours].min()))
        out[name] = dict(any35=any35, one=one, of=len(X), low=low)
    return out


def dorabella():
    def count(codes):
        g = [c % 10 in GROUP1 for c in codes]
        return sum(a != b for a, b in zip(g, g[1:])), min(sum(g), 87 - sum(g))
    import Dorabella_language as LANG
    seq, _ = Z.load_seq()
    seq = list(seq)
    for k, v in V.CONSENSUS.items():
        seq[k - 1] = v
    base, alts = LANG.load_cipher()
    alts = dict(alts)
    alts.setdefault(31, 11)
    reads = [count(s)[0] for s in LANG.all_readings(base, alts)]
    return dict(changes=count(seq)[0], smaller=count(seq)[1], low=min(reads), high=max(reads), readings=len(reads))


# ============================================================== report
def verdict(share):
    return ('RULED OUT: no simple key on ordinary text makes the blocks' if share < 0.01 else
            'VERY UNLIKELY' if share <= 0.05 else 'POSSIBLE: a lucky key could do it')


def build_report(state):
    D = state['dorabella']
    L = ["DORABELLA BEST SPLIT REPORT: could a simple key make the posture blocks?",
         f"started {state['started']}   written {V.iso()}   sessions {state['sessions']}   computing {H.fmt_secs(state['elapsed'])}",
         f"The Dorabella: {D['changes']} changes of group, {D['smaller']} symbols in the smaller group "
         f"({D['low']} to {D['high']} changes over {D['readings']:,} readings of the uncertain symbols).", "",
         f"Q1  THE KEY MADE FOR EACH PASSAGE (all 1,352,078 splits; match = {CHANGES} changes or fewer, smaller half {SMALLER} or more)",
         "language   passages  can match   fewest changes possible: average, lowest   verdict"]
    for g in state['langs']:
        r = state['q1'][g]
        if not r:
            L.append(f"{g:9s}  waiting")
            continue
        even = [x[1] for x in r]
        share = sum(v <= CHANGES for v in even) / len(even)
        L.append(f"{g:9s}  {len(r):5d}     {share:6.1%}      {np.mean(even):5.1f}, {min(even)}".ljust(79)
                 + ('running' if len(r) < PASSAGES else verdict(share)))
    L += ["", "Q2  THE BEST SINGLE KEY FOR THE LANGUAGE (measured on fresh passages)"]
    for g in state['langs']:
        r = state['q2'].get(g)
        if not r:
            L.append(f"{g:9s}  waiting")
            continue
        L += [f"{g:9s}  matches {r['hit']:,} of {r['of']:,} passages ({r['hit'] / r['of']:.2%}); average {r['avg']:.1f} changes, "
              f"smaller half {r['small'] * 87:.0f} letters",
              f"           {r['split'][0]} / {r['split'][1]}",
              f"           fewest changes on average with a smaller half of {SMALLER}: {r['even_avg']:.1f}  "
              f"({r['even_split'][0]} / {r['even_split'][1]})"]
    L += ["", "Q3  LUCK (English; the best of 35 ways to divide the directions, then the real division alone)"]
    for n, r in (state['q3'] or {}).items():
        L.append(f"{n:13s} any division {r['any35']:,} of {r['of']:,} match ({r['any35'] / r['of']:.3%}); "
                 f"the real division {r['one']:,}, lowest {r['low']} changes")
    if not state['q3']:
        L.append("waiting")
    return '\n'.join(L + ["", "LOG (last 12 lines)"] + ['  ' + x for x in state['log'][-12:]]) + '\n'


# ============================================================== running
def make_pool(workers):
    return Z.mp.Pool(workers, initializer=init_worker) if workers > 1 else None


def selftest(workers):
    global MASKS
    print("SELF-TEST")
    MASKS = all_masks()
    assert len(MASKS) == 1352078 and all(bin(int(m)).count('1') == 12 for m in MASKS[::9973])
    print(f"  {len(MASKS):,} splits of 24 letters into two halves of 12, ok")
    rng = random.Random(3)
    x = np.array([rng.randrange(24) for _ in range(87)], np.int64)
    some = MASKS[np.array(rng.sample(range(len(MASKS)), 3000))]
    slow = []
    for m in some:
        g = [(int(m) >> int(v)) & 1 for v in x]
        slow.append((sum(a != b for a, b in zip(g, g[1:])), min(sum(g), 87 - sum(g))))
    free, even, _ = best_for(some, x)
    assert free == min(t for t, _ in slow) and even == min(t for t, s in slow if s >= 26)
    print("  fast counting agrees with slow counting on 3,000 splits, ok")
    key = rng.sample(range(24), 24)                                  # a passage built to match must be found
    g, y = 0, []
    cuts = sorted(rng.sample(range(1, 87), 18))
    for q in range(87):
        g = sum(c <= q for c in cuts) % 2
        y.append(key[rng.randrange(12) + 12 * g])
    y = np.array(y, np.int64)
    _, even, _ = best_for(MASKS, y)
    small = min(sum(1 for v in y if v in key[:12]), sum(1 for v in y if v in key[12:]))
    assert even <= 18 or small < 26
    print(f"  a planted passage with 18 changes: the full search finds {even}, ok")
    d = dorabella()
    assert (d['changes'], d['smaller']) == (CHANGES, SMALLER)
    print("  the Dorabella: 18 changes, 26 symbols in the smaller group, ok")
    pool = make_pool(workers)
    try:
        rows = [[rng.randrange(24) for _ in range(87)] for _ in range(4 * workers)]
        Z.run_jobs(pool, q1_job, [([r],) for r in rows[:workers]])
        t0 = time.time()
        Z.run_jobs(pool, q1_job, [([r],) for r in rows])
        dt = (time.time() - t0) / len(rows)
        n = sum(os.path.exists(f) for f in LANGS.values())
        print(f"  TIME on {workers} workers: about {H.fmt_secs(dt * PASSAGES * n + 40 * n + 60)} for {n} languages; allow double")
    finally:
        if pool:
            pool.terminate()
            pool.join()


def main():
    global MASKS
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--out', default='bestsplit_out')
    args = ap.parse_args()
    args.workers = max(1, args.workers)
    begin = V.iso()
    print(f"START {begin}", flush=True)
    if args.selftest:
        selftest(args.workers)
        print(f"START {begin}\nEND   {V.iso()}")
        return
    sp, rp, lp = (os.path.join(args.out, x) for x in ('state.json', 'report.txt', 'log.txt'))
    if os.path.exists(sp):
        with open(sp, encoding='utf-8') as fh:
            state = json.load(fh)
        if state['version'] != VERSION:
            raise SystemExit(f"{sp} belongs to another version. Rename the folder {args.out} and run again.")
    elif args.report_only:
        raise SystemExit(f"no saved work in {args.out}")
    else:
        have = [g for g, f in LANGS.items() if os.path.exists(f)]
        state = dict(version=VERSION, seed=SEED, started=V.iso(), elapsed=0.0, sessions=0, langs=have,
                     dorabella=dorabella(), q1={g: [] for g in have}, q2={}, q3=None, log=[])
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

    def save(t0):
        state['elapsed'] += time.time() - t0
        Z.save_json(sp, state)
        Z.write_text(rp, build_report(state))

    state['sessions'] += 1
    log(f"START session {state['sessions']}, workers {args.workers}")
    Z.keep_awake()
    t_begin = time.time()
    pool = make_pool(args.workers)
    MASKS = all_masks()
    try:
        for g in state['langs']:
            L = letters_of(LANGS[g])
            X = passages(L, PASSAGES, g, 'q1')
            while len(state['q1'][g]) < PASSAGES:
                t0, k = time.time(), len(state['q1'][g])
                size = min(PASSAGES - k, BATCH * args.workers)
                part = [X[i:i + 5].tolist() for i in range(k, k + size, 5)]
                state['q1'][g] += [r for p in Z.run_jobs(pool, q1_job, [(p,) for p in part]) for r in p]
                r = state['q1'][g]
                log(f"Q1 {g} {len(r)}/{PASSAGES}  can match so far {sum(x[1] <= CHANGES for x in r) / len(r):.1%}")
                save(t0)
            if g not in state['q2']:
                t0 = time.time()
                state['q2'][g] = q2(L, g)
                log(f"Q2 {g} done")
                save(t0)
            if g == 'English' and state['q3'] is None:
                t0 = time.time()
                state['q3'] = q3(L)
                log("Q3 done")
                save(t0)
        log("all finished")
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
