#!/usr/bin/env python3
"""
Dorabella NEXT THREE (roadmap "Tests remaining" 1, 2 and 3): half-turns as word breaks, a key
built for half-turns, and a model of the hand.

Needs Dorabella_notebook.py, Dorabella_three.py, Dorabella_language.py and everything they
need (Dorabella_hillclimb.py, Dorabella_tests.py, Dorabella_marathon.py,
Dorabella_transcription.csv, english.txt), plus numpy.

  python Dorabella_nextthree.py --selftest       # checks, planted messages, time estimate.
                                                 # Never scores the cipher.
  python Dorabella_nextthree.py                  # the run; results in nextthree_out\\
  python Dorabella_nextthree.py --report-only    # rewrite the report from saved state
  python Dorabella_nextthree.py --only K AD      # work on some families only

Ctrl+C any time; the same command resumes. It stops by itself when every target is met.

HALF-TURN: two neighbouring symbols that open in opposite directions, whatever their loop
counts. The Dorabella has 27 in its 86 neighbour pairs, 13 of them with equal loop counts.

PRE-REGISTERED (frozen 22 Dec 2026, before this script touched the cipher; settings
chosen on planted messages and stand-in ciphers only)
Eight families, so the line is p < 0.05 / 8 = 0.00625. p is against pair-preserving copies put
through the identical search. A pass also needs the gate named below, and must read as English.

TEST 1, HALF-TURNS AS WORD BREAKS. No key. Written order, words may run over line ends.
  W1  STRICT: every half-turn ends a word and every word end is a half-turn (27 breaks, 28 words).
      Statistic: the sum of log P(word length), with P from Dracula.
      Gate: 27 breaks must be an ordinary number for 87 letters of English (two-sided p > 0.05).
      EXPECTED TO FAIL ITS GATE: English has 21.3 breaks on average, and 27 or more in 1.5% of
      passages.
  W2  LOOSE: every word end is a half-turn, but half-turns also fall inside words by accident, at
      1 in 8 (a random key's rate). Statistic: the log likelihood summed over every way of
      choosing which half-turns are the word ends. Gate: 27 must be an ordinary total under this
      rule (two-sided p > 0.05). The rule predicts about 29, so this is the live version.
  Breaks at the 13 same-loop half-turns are NOT run: 13 or fewer breaks happen in 0.05% of
  English passages, so the count alone rules that version out.
  Copies are a fair comparison here: they keep the 27 and move them about, and the test asks
  only where they fall. The gates compare the number with English.

TEST 2, A KEY BUILT FOR HALF-TURNS. Annealing inside a limited set of keys, over the 5 reading
orders. Statistic: best quadgram score; real = median of 5 seeds.
  K1  THE NAMED PAIRS (as on the roadmap). Any key in which T is opposite H, A opposite N, E opposite both R and S, and I opposite T,
      so that TH, AN, ER, RE, ES and IT are all half-turns. All other letters are free. On
      average such keys give English only about 17 half-turns.
  K2  THE WHOLE KEY. Any key under which English shows at least 22 half-turns on average, over all
      its letter pairs (the best possible alphabet gives about 25, the notebook key 15). This
      is the version that could produce 27.
  Gate for both: English through the winning key must show 27 as an ordinary number (two-sided
  p > 0.05, 20,000 passages).

TEST 3, A MODEL OF THE HAND.
  A message is enciphered with a key. As each symbol is drawn, with probability r the hand spoils
  it by turning round what it has just drawn. Two habits:
      D  the DIRECTION is made opposite to the last symbol's; the loop count stays the message's.
      S  the whole last SHAPE is drawn again, turned half round (direction and loop count).
  Fit: r is set so that the mean number of half-turns is 27, for the notebook key and for random
  keys. Then, among simulated messages with exactly 27, fourteen other statistics are compared
  with the Dorabella's (Mahalanobis distance). Four fits; a habit is REJECTED for that key type if
  p < 0.05 / 4 = 0.0125. This is a gate, not a discovery, and not one of the eight.
  Strip and search again: any symbol that makes a half-turn with the one before it may have been
  spoiled, so the search may replace it (D: by a symbol of the same loop count; S: by any symbol,
  at same-loop half-turns only), paying 4 x log(r) each time. The 4 is there because every letter
  sits in four quadgrams.
  ND, NS  notebook key, habits D and S       AD, AS  any key, habits D and S
  5 reading orders, the hand working in the order being read. Statistic: best quadgram score less
  the payments; real = median of 5 seeds. Gate: that habit is not rejected by its fit.

ALL SEARCH FAMILIES. Plain shuffles are a second comparison, for information. Power: planted
English written by that family's rule, with 0 or 2 misread symbols, and for test 3 planted at the
fitted r with 24 to 30 half-turns. Power is given at the 95th percentile of the copies and also at
the pass line. Below 50% at the pass line, a miss is INCONCLUSIVE.
EXPECTED: low power for AD and AS (AD about 35% at the line on 60 planted messages), because with a
free key and spoiled symbols a false reading often outscores the true one at 87 symbols. The number of copies is fixed.
Transcription: the consensus reading (symbols 23, 32, 34, 85, 86 read 14, 11, 12, 14, 12). For W1
and W2 the range over the 1,024 readings of the uncertain symbols is reported for information.

HONESTY NOTE. The counts 27, 13 and the turn profile, and the positions of the half-turns, were
already published in halfturn_out when these rules were written. The gates and fits therefore
describe a known oddity and do not discover it. W1, W2 and the searches had not been scored.
"""
import argparse
import datetime
import json
import math
import os
import random
import re
import signal
import statistics
import time

import numpy as np

import Dorabella_notebook as NB          # applies the notebook key and the consensus reading
import Dorabella_language as LANG

Z = NB.Z
H, M = Z.H, Z.M
VERSION = 1
FAMILIES = ['W1', 'W2', 'K1', 'K2', 'ND', 'NS', 'AD', 'AS']
WORDFAMS = ('W1', 'W2')
SEARCH = [f for f in FAMILIES if f not in WORDFAMS]
DESC = {'W1': 'test 1 strict: every half-turn is a word end',
        'W2': 'test 1 loose: word ends are half-turns, some half-turns are accidents',
        'K1': 'test 2: any key with TH, AN, ER, RE, ES, IT on opposite shapes',
        'K2': 'test 2: any key giving English 22 or more half-turns',
        'ND': 'test 3: notebook key, hand turned the direction',
        'NS': 'test 3: notebook key, hand redrew the whole shape',
        'AD': 'test 3: any key, hand turned the direction',
        'AS': 'test 3: any key, hand redrew the whole shape'}
BONF = 0.05 / 8
MIN_RATE = 22.0
K2_PULL = 3.0                            # K2 search may step outside its set at this price, rising as it cools; only keys inside count
FIT_LINE = 0.05 / 4
GATE = 0.05
N_HALF = 27
ACCIDENT = 0.125
WORD_COPIES = 20000
TARGETS = {'K1': dict(doublet=1000, shuffle=300, controls=40),
           'K2': dict(doublet=1000, shuffle=300, controls=40),
           'ND': dict(doublet=2000, shuffle=500, controls=40),
           'NS': dict(doublet=2000, shuffle=500, controls=40),
           'AD': dict(doublet=1000, shuffle=300, controls=40),
           'AS': dict(doublet=1000, shuffle=300, controls=40)}
# (restarts, steps) per reading order
SEARCH_SET = {'K1': (6, 12000), 'K2': (8, 20000), 'ND': (3, 1500), 'NS': (3, 1500), 'AD': (12, 100000), 'AS': (12, 100000)}
REAL_SEEDS = 5
FITS = ['ND', 'NS', 'AD', 'AS']          # key type (N notebook, A any) + habit
STAT_NAMES = ['same-loop half-turns', 'turn none', 'turn 45', 'turn 90', 'same symbol twice',
              'equal loop counts', 'symbol coincidences', 'different symbols used', 'repeated pairs',
              'repeated triples', 'longest chain of half-turns', 'there-and-back (x, y, x)',
              'most half-turns in 20 pairs', 'direction coincidences']
SEQ = None                               # set in main only; the self-test leaves it None
LI = H.LIDX


def iso():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')


def pval_np(x, ref):
    return float((1 + np.sum(np.asarray(ref) >= x - 1e-12)) / (1 + len(ref)))


def two_sided(x, ref):
    return float(LANG.two_sided(x, np.asarray(ref))[0])


def is_half(a, b):
    """a, b: slots 0-23 (loop * 8 + direction)."""
    return (a - b) % 8 == 4


def slots(seq):
    return [Z.slot_of(c) for c in seq]


def orders():
    return [(o, Z.known_order(o)) for o in Z.KNOWN_ORDERS]


# ============================================================== test 1: word breaks
def book_words(corpus):
    with open(corpus, encoding='utf-8', errors='ignore') as fh:
        t = fh.read()
    a = re.search(r'\*\*\* ?START OF[^\n]*\n', t)
    b = re.search(r'\*\*\* ?END OF', t)
    if a and b:
        t = t[a.end():b.start()]
    return np.array([len(re.sub("['\u2019]", '', w)) for w in re.findall(r"[A-Za-z]+(?:['\u2019][A-Za-z]+)*", t)])


def length_logp(lens):
    c = np.bincount(np.minimum(lens, 87), minlength=88).astype(float)
    c[1:] += 0.5
    c[0] = 0
    p = c / c.sum()
    return [-1e9] + [math.log(x) for x in p[1:]]


def breaks_of(sl):
    """Letter counts after which a half-turn falls (1..86)."""
    return [i + 1 for i in range(len(sl) - 1) if is_half(sl[i], sl[i + 1])]


def w1_stat(br, lp, n=87):
    e = [0] + list(br) + [n]
    return sum(lp[b - a] for a, b in zip(e, e[1:]))


def w2_stat(br, lp, n=87):
    e = [0] + list(br) + [n]
    la, lb = math.log(ACCIDENT), math.log(1 - ACCIDENT)
    f = [0.0]
    for j in range(1, len(e)):
        terms = []
        for i in range(j):
            inside = j - i - 1                                  # half-turns passed over as accidents
            plain = e[j] - e[i] - 1 - inside
            terms.append(f[i] + lp[e[j] - e[i]] + inside * la + plain * lb)
        m = max(terms)
        f.append(m + math.log(sum(math.exp(t - m) for t in terms)))
    return f[-1]


def english_breaks(lens):
    """Break patterns of every 87-letter passage that starts and ends on a word."""
    cs = np.concatenate([[0], np.cumsum(lens)])
    where = {int(v): i for i, v in enumerate(cs)}
    return [[int(x - cs[i]) for x in cs[i + 1:where[int(v) + 87]]] for i, v in enumerate(cs) if int(v) + 87 in where]


def word_plants(pats, seed, cap=2000):
    """W1: real passages with exactly 27 breaks. W2: breaks plus accidents, exactly 27 in all."""
    rng = random.Random(seed)
    p1 = [p for p in pats if len(p) == N_HALF]
    p2, totals = [], []
    for p in pats:
        s = set(p)
        q = [i for i in range(1, 87) if i in s or rng.random() < ACCIDENT]
        totals.append(len(q))
        if len(q) == N_HALF:
            p2.append(q)
    rng.shuffle(p1)
    rng.shuffle(p2)
    return p1[:cap], p2[:cap], totals


def word_copies_job(seq, lp, n, seed):
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        b = breaks_of(slots(M.doublet_shuffle(list(seq), rng)))
        out.append((w1_stat(b, lp), w2_stat(b, lp)))
    return out


def word_shuffle_job(lp, n, seed):
    """27 breaks dropped anywhere among the 86 gaps (information only)."""
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        b = sorted(rng.sample(range(1, 87), N_HALF))
        out.append((w1_stat(b, lp), w2_stat(b, lp)))
    return out


def word_test(pool, corpus, seq, n, seed):
    lens = book_words(corpus)
    lp = length_logp(lens)
    pats = english_breaks(lens)
    p1, p2, totals = word_plants(pats, Z.derive_seed(seed, 'wordplants'))
    k = 40
    per = max(1, n // k)
    cop = [x for r in Z.run_jobs(pool, word_copies_job, [(seq, lp, per, Z.derive_seed(seed, 'wc', i)) for i in range(k)]) for x in r]
    shf = [x for r in Z.run_jobs(pool, word_shuffle_job, [(lp, per // 4, Z.derive_seed(seed, 'ws', i)) for i in range(k)]) for x in r]
    br = breaks_of(slots(seq))
    nb = [len(p) for p in pats]
    sq, alts = LANG.load_cipher()
    alts = dict(alts)
    alts.setdefault(31, 11)
    reads = [breaks_of(slots(s)) for s in LANG.all_readings(sq, alts)]
    out = dict(breaks=br, lengths=[b - a for a, b in zip([0] + br, br + [87])], copies=len(cop))
    for i, (f, stat, plants, ref) in enumerate((('W1', w1_stat, p1, nb), ('W2', w2_stat, p2, totals))):
        d = np.array([x[i] for x in cop])
        s = stat(br, lp)
        pl = np.array([stat(p, lp) for p in plants])
        ps = [pval_np(stat(b, lp), d) for b in reads]
        out[f] = dict(stat=s, p=pval_np(s, d), p_random=pval_np(s, [x[i] for x in shf]),
                      gate=two_sided(len(br), ref), gate_mean=float(np.mean(ref)),
                      gate_lo=float(np.percentile(ref, 2.5)), gate_hi=float(np.percentile(ref, 97.5)),
                      mean=float(d.mean()), q95=float(np.quantile(d, .95)), qline=float(np.quantile(d, 1 - BONF)),
                      plants=len(pl), power95=float(np.mean(pl > np.quantile(d, .95))),
                      powerline=float(np.mean(pl > np.quantile(d, 1 - BONF))),
                      plant_mean=float(pl.mean()), read_lo=min(ps), read_hi=max(ps))
    return out


# ============================================================== keys built for half-turns
OPP = [(LI[a], LI[b]) for a, b in ('TH', 'TI', 'AN', 'ER', 'ES')]
CLUSTERS = [(LI['T'], (LI['H'], LI['I'])), (LI['A'], (LI['N'],)), (LI['E'], (LI['R'], LI['S']))]
CONS = {x for p in OPP for x in p}
PAIRS = None


def key_ok(loc):
    return all((loc[a] - loc[b]) % 8 == 4 for a, b in OPP)


def set_pairs(corpus):
    """How often English writes each two letters next to each other, either way round, per 86 pairs."""
    global PAIRS
    x = corpus_index(corpus).astype(np.int64)
    m = np.bincount(x[:-1] * 24 + x[1:], minlength=576).reshape(24, 24) * 86.0 / (len(x) - 1)
    PAIRS = (m + m.T).tolist()


def key_rate(key):
    """Half-turns English shows on average under a key (slot -> letter)."""
    t = 0.0
    for d in range(4):
        b = (key[d + 4], key[d + 12], key[d + 20])
        for a in (key[d], key[d + 8], key[d + 16]):
            row = PAIRS[a]
            t += row[b[0]] + row[b[1]] + row[b[2]]
    return t


def rate_key(rng):
    """A random key raised by random swaps until English shows MIN_RATE half-turns."""
    while True:
        key = list(range(24))
        rng.shuffle(key)
        v = key_rate(key)
        for _ in range(3000):
            if v >= MIN_RATE:
                return key
            i, j = rng.randrange(24), rng.randrange(24)
            key[i], key[j] = key[j], key[i]
            w = key_rate(key)
            if w >= v:
                v = w
            else:
                key[i], key[j] = key[j], key[i]


def make_key(fam, rng):
    return constrained_key(rng) if fam == 'K1' else rate_key(rng)


def axis_move(key, rng):
    """Change places of two whole axes, or turn one axis round. Leaves every half-turn a half-turn."""
    a = rng.randrange(8)
    b = (a + rng.randrange(1, 8)) % 8
    if (a - b) % 8 == 4:
        return [(key[k * 8 + a], k * 8 + b) for k in range(3)]
    return [(key[k * 8 + (a + x) % 8], k * 8 + (b + x) % 8) for k in range(3) for x in (0, 4)]


def constrained_key(rng):
    """A random key (slot -> letter) that puts the named pairs on opposite shapes."""
    while True:
        loc, used = {}, set()
        for lead, foll in CLUSTERS:
            d = rng.randrange(8)
            for L, dd in [(lead, d)] + [(x, (d + 4) % 8) for x in foll]:
                free = [k * 8 + dd for k in range(3) if k * 8 + dd not in used]
                if not free:
                    break
                loc[L] = rng.choice(free)
                used.add(loc[L])
        if len(loc) == len(CONS):
            break
    rest = [x for x in range(24) if x not in loc]
    free = [s for s in range(24) if s not in used]
    rng.shuffle(rest)
    key = [None] * 24
    for L, s in loc.items():
        key[s] = L
    for L, s in zip(rest, free):
        key[s] = L
    return key


# ============================================================== the annealer
WINDOWS = [tuple(range(max(0, q - 3), min(q, 83) + 1)) for q in range(87)]


def options(c, habit):
    """For each position the symbols the message may really have had there, or None."""
    out = [None] * len(c)
    if habit:
        for q in range(1, len(c)):
            if is_half(c[q - 1], c[q]):
                if habit == 'D':
                    b = c[q] // 8 * 8
                    out[q] = tuple(range(b, b + 8))
                elif c[q - 1] // 8 == c[q] // 8:
                    out[q] = tuple(range(24))
    return out


def full_score(p, e, c, pay):
    Q = Z.QL
    return (sum(Q[((p[s] * 24 + p[s + 1]) * 24 + p[s + 2]) * 24 + p[s + 3]] for s in range(84))
            + pay * sum(a != b for a, b in zip(e, c)))


def search_order(c, restarts, iters, seed, habit=None, pay=0.0, fixed=None, keyset=None):
    """Anneal the key and the true symbols together. Returns (score / 84, letters, true symbols, key)."""
    Q = Z.QL
    rng = random.Random(seed)
    rand, rr, exp = rng.random, rng.randrange, math.exp
    opts = options(c, habit)
    doubt = [q for q in range(87) if opts[q]]
    if fixed is not None and not doubt:
        p = [fixed[x] for x in c]
        return full_score(p, c, c, pay) / 84, p, list(c), list(fixed)
    fac = (Z.SA_T1 / Z.SA_T0) ** (1.0 / iters)
    share = 1.0 if fixed is not None else (0.25 if doubt else 0.0)      # steps spent on the hand
    best_all = None
    for _ in range(restarts):
        if fixed is not None:
            key = list(fixed)
        elif keyset:
            key = make_key(keyset, rng)
        else:
            key = list(range(24))
            rng.shuffle(key)
        loc = Z.inverse(key)
        e = list(c)
        pos = [[] for _ in range(24)]
        for q, x in enumerate(e):
            pos[x].append(q)
        p = [key[x] for x in e]
        cache = {}
        cur = full_score(p, e, c, pay)
        outside = 0.0                       # K2: half-turns by which the key falls short of MIN_RATE
        best = (cur, p[:], e[:], key[:])
        T = Z.SA_T0
        for _it in range(iters):
            if share and rand() < share:
                q = doubt[rr(len(doubt))]
                w = WINDOWS[q]
                old, cand = p[q], []
                for s in opts[q]:
                    p[q] = key[s]
                    t = 0.0 if s == c[q] else pay
                    for x in w:
                        t += Q[((p[x] * 24 + p[x + 1]) * 24 + p[x + 2]) * 24 + p[x + 3]]
                    cand.append(t)
                top = max(cand)
                r = rand() * sum([exp((t - top) / T) for t in cand])
                for k, t in enumerate(cand):
                    r -= exp((t - top) / T)
                    if r <= 0:
                        break
                s = opts[q][k]
                p[q] = key[s]
                if s != e[q]:
                    cur += cand[k] - cand[opts[q].index(e[q])]
                    pos[e[q]].remove(q)
                    pos[s].append(q)
                    e[q] = s
                    cache.clear()
                    if cur > best[0] + 1e-9:
                        best = (cur, p[:], e[:], key[:])
                T *= fac
                continue
            swaps, new_out = None, outside
            u = rand() if keyset else 1.0
            if u < 0.05:
                swaps = axis_move(key, rng)
            elif u < 0.15 and keyset == 'K1':                           # move a whole cluster
                lead, foll = CLUSTERS[rr(3)]
                d = rr(8)
                sw, taken = [], set()
                for L, dd in [(lead, d)] + [(x, (d + 4) % 8) for x in foll]:
                    t = rr(3) * 8 + dd
                    while t in taken:
                        t = (t + 8) % 24
                    taken.add(t)
                    sw.append((L, t))
                swaps = sw
            else:
                i, j = rr(24), rr(23)
                if j >= i:
                    j += 1
                if not pos[i] and not pos[j]:
                    T *= fac
                    continue
            if swaps is None and (keyset is None or (i - j) % 8 == 0 or
                                  (keyset == 'K1' and key[i] not in CONS and key[j] not in CONS)):
                a = i * 24 + j if i < j else j * 24 + i
                ss = cache.get(a)
                if ss is None:
                    ss = tuple({x for q in pos[i] + pos[j] for x in WINDOWS[q]})
                    cache[a] = ss
                undo = None
            else:
                undo = (key[:], loc[:])
                for L, t in (swaps or [(key[i], j)]):
                    s = loc[L]
                    M2 = key[t]
                    key[s], key[t] = M2, L
                    loc[L], loc[M2] = t, s
                if keyset == 'K2':
                    new_out = max(0.0, MIN_RATE - key_rate(key))
                elif not key_ok(loc):
                    key, loc = undo
                    T *= fac
                    continue
                ch = [s for s in range(24) if key[s] != undo[0][s] and pos[s]]
                ss = tuple({x for s in ch for q in pos[s] for x in WINDOWS[q]})
            o = 0.0
            for x in ss:
                o += Q[((p[x] * 24 + p[x + 1]) * 24 + p[x + 2]) * 24 + p[x + 3]]
            if undo is None:
                key[i], key[j] = key[j], key[i]
                ch = (i, j)
            for s in ch:
                L = key[s]
                for q in pos[s]:
                    p[q] = L
            n = 0.0
            for x in ss:
                n += Q[((p[x] * 24 + p[x + 1]) * 24 + p[x + 2]) * 24 + p[x + 3]]
            gain = n - o - (K2_PULL * math.sqrt(Z.SA_T0 / T) * (new_out - outside) if keyset else 0.0)
            if gain >= 0 or rand() < exp(gain / T):
                cur += n - o
                outside = new_out
                if undo is None:
                    loc[key[i]], loc[key[j]] = i, j
                if cur > best[0] + 1e-9 and outside <= 1e-9:
                    best = (cur, p[:], e[:], key[:])
            else:
                if undo is None:
                    key[i], key[j] = key[j], key[i]
                else:
                    key, loc = undo
                for s in ch:
                    L = key[s]
                    for q in pos[s]:
                        p[q] = L
            T *= fac
        assert abs(best[0] - full_score(best[1], best[2], c, pay)) < 1e-6, "annealer drifted"
        assert best[1] == [best[3][x] for x in best[2]], "letters and key disagree"
        if best_all is None or best[0] > best_all[0]:
            best_all = best
    s, p, e, key = best_all
    return s / 84, p, e, key


def family_job(fam, seq, pay, restarts, iters, seed):
    """The registered search of one family on one symbol sequence, over the 5 reading orders."""
    best = None
    for k, (o, R) in enumerate(orders()):
        c = [Z.slot_of(seq[r]) for r in R]
        s, p, e, key = search_order(c, restarts, iters, Z.derive_seed(seed, k),
                                    habit=None if fam[0] == 'K' else fam[1], pay=pay,
                                    fixed=Z.ELGAR if fam[0] == 'N' else None, keyset=fam if fam[0] == 'K' else None)
        if best is None or s > best['stat']:
            best = dict(stat=round(s, 5), text=Z.text_of(p), order=o, key=key,
                        spoiled=[R[q] + 1 for q in range(87) if e[q] != c[q]])
    return best


# ============================================================== test 3: the model of the hand
def draw(c, habit, r, U):
    """c: true symbols (n x 87); returns what the hand draws."""
    out = c.copy()
    for q in range(1, c.shape[1]):
        prev = out[:, q - 1]
        d = (prev % 8 + 4) % 8
        new = (c[:, q] // 8 if habit == 'D' else prev // 8) * 8 + d
        out[:, q] = np.where(U[:, q] < r, new, c[:, q])
    return out


def true_symbols(letters, n, notebook, rng):
    st = rng.integers(0, len(letters) - 87, size=n)
    L = letters[st[:, None] + np.arange(87)[None, :]]
    if notebook:
        return np.array(Z.inverse(Z.ELGAR), dtype=np.int16)[L]
    keys = np.argsort(rng.random((n, 24)), axis=1).astype(np.int16)
    return np.take_along_axis(keys, L, axis=1)


def n_half(a):
    return ((a[:, 1:] - a[:, :-1]) % 8 == 4).sum(axis=1)


def hand_stats(a):
    d, lo = a % 8, a // 8
    t = (d[:, 1:] - d[:, :-1]) % 8
    t = np.minimum(t, 8 - t)
    half, eq = t == 4, lo[:, 1:] == lo[:, :-1]

    def repeats(x):
        s = np.sort(x, axis=1)
        return (s[:, 1:] == s[:, :-1]).sum(axis=1)
    run = np.zeros(len(a), dtype=int)
    longest = run.copy()
    for q in range(86):
        run = np.where(half[:, q], run + 1, 0)
        longest = np.maximum(longest, run)
    cs = np.concatenate([np.zeros((len(a), 1), dtype=int), np.cumsum(half, axis=1)], axis=1)
    w = a.astype(np.int64)
    sym = np.stack([(a == s).sum(axis=1) for s in range(24)], axis=1)
    dirs = np.stack([(d == s).sum(axis=1) for s in range(8)], axis=1)
    return np.stack([(half & eq).sum(1), (t == 0).sum(1), (t == 1).sum(1), (t == 2).sum(1), ((t == 0) & eq).sum(1),
                     eq.sum(1), (sym * (sym - 1)).sum(1), (sym > 0).sum(1), repeats(w[:, 1:] * 24 + w[:, :-1]),
                     repeats((w[:, 2:] * 24 + w[:, 1:-1]) * 24 + w[:, :-2]), longest,
                     ((a[:, 2:] == a[:, :-2]) & half[:, :-1]).sum(1), (cs[:, 20:] - cs[:, :-20]).max(axis=1),
                     (dirs * (dirs - 1)).sum(1)], axis=1)


def corpus_index(corpus):
    s = H.fold_base(LANG.load_letters(corpus))
    return np.array([LI[ch] for ch in s], dtype=np.int16)


def fit_rate(corpus, fit, seed):
    """The r that makes the mean number of half-turns 27, by bisection on 20,000 messages."""
    letters = corpus_index(corpus)
    rng = np.random.default_rng(Z.derive_seed(seed, 'rate', fit))
    c = true_symbols(letters, 20000, fit[0] == 'N', rng)
    U = rng.random(c.shape)
    base = float(n_half(c).mean())
    lo, hi = 0.0, 1.0
    for _ in range(18):
        mid = (lo + hi) / 2
        if n_half(draw(c, fit[1], mid, U)).mean() < N_HALF:
            lo = mid
        else:
            hi = mid
    return dict(r=round((lo + hi) / 2, 4), base=round(base, 2))


def fit_sample(corpus, fit, r, n, seed):
    """Statistics of simulated messages that have exactly 27 half-turns."""
    letters = corpus_index(corpus)
    rng = np.random.default_rng(Z.derive_seed(seed, 'fit', fit))
    out = []
    for _ in range(max(1, n // 20000)):
        c = true_symbols(letters, 20000, fit[0] == 'N', rng)
        a = draw(c, fit[1], r, rng.random(c.shape))
        out.append(hand_stats(a[n_half(a) == N_HALF]))
    return np.concatenate(out)


def fit_test(corpus, fit, r, n, seed, seq):
    ref = fit_sample(corpus, fit, r, n, seed)
    x = hand_stats(np.array([slots(seq)], dtype=np.int16))[0]
    dist, p, dref = LANG.mahalanobis_p(x, ref)
    return dict(p=float(p), dist=float(dist), median=float(np.median(dref)), n=len(ref),
                stats=[dict(name=nm, dora=int(x[i]), mean=float(ref[:, i].mean()), lo=float(np.percentile(ref[:, i], 2.5)),
                            hi=float(np.percentile(ref[:, i], 97.5)), p=two_sided(int(x[i]), ref[:, i]))
                       for i, nm in enumerate(STAT_NAMES)])


def key_halfturns(corpus, key, n, seed):
    """Half-turns in n English passages through one key."""
    letters = corpus_index(corpus)
    st = np.random.default_rng(Z.derive_seed(seed, 'kht')).integers(0, len(letters) - 87, size=n)
    return n_half(np.array(Z.inverse(key), dtype=np.int16)[letters[st[:, None] + np.arange(87)[None, :]]])


# ============================================================== planted messages
def plant(fam, idx, noise, r, seed):
    rng = random.Random(seed)
    texts = M.CONTROL_TEXTS
    raw = texts[idx % len(texts)] + ' ' + texts[(idx + 7 + idx // len(texts)) % len(texts)]
    plain = H.fold_base(''.join(ch for ch in raw.upper() if 'A' <= ch <= 'Z'))[:87]
    L = [LI[ch] for ch in plain]
    o, R = orders()[rng.randrange(5)]
    while True:
        if fam[0] == 'K':
            key = make_key(fam, rng)
        elif fam[0] == 'N':
            key = list(Z.ELGAR)
        else:
            key = list(range(24))
            rng.shuffle(key)
        inv = Z.inverse(key)
        true = [inv[x] for x in L]
        out = list(true)
        if fam[0] != 'K':
            for q in range(1, 87):
                if rng.random() < r:
                    prev = out[q - 1]
                    out[q] = (true[q] // 8 if fam[1] == 'D' else prev // 8) * 8 + (prev % 8 + 4) % 8
            if not 24 <= sum(is_half(a, b) for a, b in zip(out, out[1:])) <= 30:
                continue
        break
    seq = [0] * 87
    for i, q in enumerate(R):
        seq[q] = Z.code_of_slot(out[i])
    for q in rng.sample(range(87), noise):
        loop, d = divmod(seq[q], 10)
        seq[q] = loop * 10 + ((d - 1 + rng.choice((-1, 1))) % 8 + 1)
    return seq, plain, o, sum(a != b for a, b in zip(true, out))


# ============================================================== batches
def init_tables(corpus):
    Z.init_tables(corpus)
    set_pairs(corpus)


def init_worker(corpus):
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    init_tables(corpus)


def null_seq(seq, kind, fam, n, seed0):
    rng = random.Random(Z.derive_seed(seed0, 'null', fam, kind, n))
    if kind == 'shuffle':
        s = list(seq)
        rng.shuffle(s)
        return s
    return M.doublet_shuffle(list(seq), rng)


def pay_of(state, fam):
    return 0.0 if fam[0] == 'K' else 4 * math.log(state['rates'][fam]['r'])


def do_batch(pool, state, fam, kind, count):
    st, seed0 = state['fam'][fam], state['seed']
    restarts, iters = state['search'][fam]
    start = len(st[kind])
    items, meta = [], []
    for n in range(start, start + count):
        if kind == 'controls':
            noise = 0 if n % 2 == 0 else 2
            s, plain, o, sp = plant(fam, n, noise, state['rates'].get(fam, {}).get('r', 0),
                                    Z.derive_seed(seed0, 'plant', fam, n))
            meta.append(dict(noise=noise, plain=plain, true_order=o, true_spoiled=sp))
        else:
            s = SEQ if kind == 'real' else null_seq(SEQ, kind, fam, n, seed0)
            meta.append(None)
        items.append((fam, s, pay_of(state, fam), restarts, iters, Z.derive_seed(seed0, fam, kind, n)))
    for r, mt in zip(Z.run_jobs(pool, family_job, items), meta):
        if kind in ('doublet', 'shuffle'):
            st[kind].append(r['stat'])
        elif kind == 'real':
            st[kind].append(r)
        else:
            ok = r['order'] == mt['true_order']
            acc = sum(a == b for a, b in zip(r['text'], mt['plain'])) / 87 if ok else 0.0
            st[kind].append(dict(mt, stat=r['stat'], text=r['text'], right_order=ok, acc=round(acc, 3)))


def stages(state, only):
    out = []
    for i, f in enumerate(only):
        if f in WORDFAMS:
            continue
        st, tg = state['fam'][f], state['targets'][f]
        if len(st['real']) < REAL_SEEDS:
            out.append((0, i, 0, f, 'real', REAL_SEEDS))
        elif len(st['controls']) < 10:
            out.append((1, i, 0, f, 'controls', 10))
        else:
            for kind in ('doublet', 'shuffle', 'controls'):
                if len(st[kind]) < tg[kind]:
                    out.append((2, len(st[kind]) / tg[kind], i, f, kind, tg[kind]))
    return sorted(out)


# ============================================================== report
def fmt(x, nd=3):
    return '-' if x is None else f"{x:.{nd}f}"


def rule(L, title):
    L += ['', '=' * 100, title, '=' * 100]


def summary(state, f):
    st = state['fam'][f]
    real = [r['stat'] for r in st['real']]
    med = statistics.median(real) if real else None
    d, cs = st['doublet'], st['controls']
    p = Z.pval(med, d) if real and d else None
    ps = Z.pval(med, st['shuffle']) if real and st['shuffle'] else None
    done = len(d) >= state['targets'][f]['doublet']
    pw95 = pwl = None
    if d and cs:
        pw95 = sum(c['stat'] > float(np.quantile(d, .95)) for c in cs) / len(cs)
        pwl = sum(Z.pval(c['stat'], d) < BONF for c in cs) / len(cs) if len(d) >= 150 else None
    if f[0] == 'K':
        g = state['kgate'].get(f)
        gate = None if not g else g['p'] > GATE
    else:
        g = state['fits'].get(f)
        gate = None if not g else g['p'] >= FIT_LINE
    if p is None or not done:
        v = 'RUNNING: copies not finished'
    elif p < BONF:
        v = 'PAST THE LINE' + (': read the decrypt' if gate else ', but its gate FAILED: an oddity')
    elif pwl is not None and pwl < 0.5:
        v = 'INCONCLUSIVE: not past the line, power too low'
    else:
        v = 'Chance'
    return dict(real=real, med=med, p=p, ps=ps, pw95=pw95, pwl=pwl, gate=gate, verdict=v)


def word_verdict(w):
    if w['p'] < BONF:
        return 'PAST THE LINE' + ('' if w['gate'] > GATE else ', but its gate FAILED: an oddity')
    return 'INCONCLUSIVE: power too low' if w['powerline'] < .5 else 'Chance'


def build_report(state):
    pc = lambda x: '-' if x is None else f"{x:.0%}"
    gt = lambda g: '-' if g is None else ('ok' if g else 'FAILED')
    L = ["DORABELLA NEXT THREE REPORT  (roadmap tests 1, 2 and 3)",
         f"started {state['started']}   written {iso()}",
         f"compute time {H.fmt_secs(state['elapsed'])}   sessions {state['sessions']}",
         NB.KEY_NOTE, NB.READ_NOTE,
         f"eight pre-registered families: the line is p < {BONF:.5f}; a pass also needs its gate and must read", "",
         f"{'family':<7}{'p copies':>9}{'p shuffle':>10}{'power 95%':>10}{'power line':>11}{'gate':>8}  verdict"]
    w = state.get('words')
    for f in FAMILIES:
        if f in WORDFAMS:
            if w:
                x = w[f]
                L.append(f"{f:<7}{x['p']:>9.4f}{x['p_random']:>10.4f}{x['power95']:>10.0%}{x['powerline']:>11.0%}"
                         f"{gt(x['gate'] > GATE):>8}  {word_verdict(x)}")
        else:
            s = summary(state, f)
            L.append(f"{f:<7}{fmt(s['p'], 4):>9}{fmt(s['ps'], 4):>10}{pc(s['pw95']):>10}{pc(s['pwl']):>11}{gt(s['gate']):>8}"
                     f"  {s['verdict']}")
    if w:
        rule(L, 'TEST 1  HALF-TURNS AS WORD BREAKS')
        L.append(f"word lengths if all {len(w['breaks'])} half-turns are breaks: {' '.join(map(str, w['lengths']))}")
        for f in WORDFAMS:
            x = w[f]
            L += ['', f"{f}  {DESC[f]}",
                  f"  gate: {len(w['breaks'])} half-turns against {x['gate_mean']:.1f} expected (95% range {x['gate_lo']:.0f}-"
                  f"{x['gate_hi']:.0f}), p = {x['gate']:.4f}: {gt(x['gate'] > GATE)}",
                  f"  log likelihood {x['stat']:.2f};  copies mean {x['mean']:.2f}, 95th pct {x['q95']:.2f}, line {x['qline']:.2f};"
                  f"  real English mean {x['plant_mean']:.2f}",
                  f"  p vs {w['copies']:,} pair-preserving copies {x['p']:.4f};  vs breaks dropped at random {x['p_random']:.4f}",
                  f"  power {x['power95']:.0%} at 95%, {x['powerline']:.0%} at the line ({x['plants']} English passages);  "
                  f"p over the 1,024 readings {x['read_lo']:.4f} to {x['read_hi']:.4f}"]
    if state['fits']:
        rule(L, f'TEST 3  DOES THE MODEL OF THE HAND FIT?  (rejected below p = {FIT_LINE})')
        for f in FITS:
            x, r = state['fits'].get(f), state['rates'][f]
            if not x:
                continue
            L += ['', f"{f}  {'notebook key' if f[0] == 'N' else 'random keys'}, habit {f[1]}: English alone {r['base']} half-turns; "
                  f"fitted r = {r['r']:.3f};  p = {x['p']:.4f}  {'REJECTED' if x['p'] < FIT_LINE else 'fits'}"
                  f"  ({x['n']:,} simulated messages with 27)",
                  f"  {'statistic':<30}{'Dorabella':>10}{'model mean':>12}{'95% range':>12}{'p':>9}"]
            for q in x['stats']:
                L.append(f"  {q['name']:<30}{q['dora']:>10}{q['mean']:>12.1f}{q['lo']:>7.0f}-{q['hi']:<4.0f}{q['p']:>9.4f}")
    for f in SEARCH:
        s, st = summary(state, f), state['fam'][f]
        rule(L, f"{f}  {DESC[f]}")
        if f in state['kgate']:
            g = state['kgate'][f]
            L.append(f"gate: English through the winning key shows {g['mean']:.1f} half-turns (95% range {g['lo']:.0f}-{g['hi']:.0f}); "
                     f"27 has p = {g['p']:.4f}: {gt(g['p'] > GATE)}")
        if s['med'] is None:
            L.append('real run not done yet')
            continue
        L.append(f"search {state['search'][f][0]} restarts x {state['search'][f][1]} steps x 5 orders" +
                 ('' if f[0] == 'K' else f"; payment per spoiled symbol {pay_of(state, f):.2f}"))
        L.append(f"real {s['med']:.3f} (seeds {', '.join(f'{x:.3f}' for x in s['real'])});  verdict: {s['verdict']}")
        for nm, k in (('pair-preserving', 'doublet'), ('plain shuffle', 'shuffle')):
            if st[k]:
                L.append(f"  {nm:<16} n={len(st[k])}/{state['targets'][f][k]}  mean {statistics.mean(st[k]):.3f}  "
                         f"95th pct {float(np.quantile(st[k], .95)):.3f}  max {max(st[k]):.3f}")
        b = max(st['real'], key=lambda r: r['stat'])
        L.append(f"  best decrypt [{b['stat']:.3f}] {b['order']}" +
                 (f"; symbols taken as spoiled: {', '.join(map(str, sorted(b['spoiled']))) or 'none'}" if f[0] != 'K' else ''))
        L += ['      ' + b['text'][a:a + 29] for a in (0, 29, 58)]
        L.append('      words: ' + Z.show_words(b['text']))
        for nz in (0, 2):
            c2 = [c for c in st['controls'] if c['noise'] == nz]
            if c2:
                L.append(f"  planted, {nz} misread: n={len(c2)}, right order {sum(c['right_order'] for c in c2)}, median letters right "
                         f"{statistics.median(c['acc'] for c in c2):.0%}, median score {statistics.median(c['stat'] for c in c2):.3f}"
                         + ('' if f[0] == 'K' else f", spoiled symbols {statistics.mean(c['true_spoiled'] for c in c2):.1f}"))
    L += ['', "Run log (last 15):"] + ['  ' + x for x in state['log'][-15:]]
    return '\n'.join(L) + '\n'


# ============================================================== self-test (never scores the cipher)
def selftest(args, pool, workers):
    from collections import Counter
    print("SELF-TEST. The cipher is not scored here. AD and AS run at a tenth of full length, so may miss.")
    assert Z.text_of(Z.ELGAR[Z.slot_of(c)] for c in Z.load_seq()[0]).startswith('BPECAHTCKYFRQDRIRRHPPR')
    print("  notebook key and consensus reading give BPECAHTCKYFRQDRIRRHPPR: ok")
    rng = random.Random(5)
    for _ in range(200):
        k = constrained_key(rng)
        assert sorted(k) == list(range(24)) and key_ok(Z.inverse(k))
    set_pairs(args.corpus)
    for _ in range(20):
        k = rate_key(rng)
        for L, t in axis_move(k, rng):
            s = k.index(L)
            k[s], k[t] = k[t], L
        assert sorted(k) == list(range(24)) and key_rate(k) >= MIN_RATE - 1e-9
    seen = key_halfturns(args.corpus, k, 20000, 3).mean()
    assert abs(seen - key_rate(k)) < 0.3
    lp = length_logp(book_words(args.corpus))
    # W2 against a brute-force sum over every subset of a short pattern
    br, n = [2, 5, 6, 9, 13], 17
    tot = 0.0
    for m in range(32):
        cut = [b for k, b in enumerate(br) if m >> k & 1]
        acc = len(br) - len(cut)
        tot += math.exp(w1_stat(cut, lp, n)) * ACCIDENT ** acc * (1 - ACCIDENT) ** (n - 1 - len(br))
    assert abs(math.log(tot) - w2_stat(br, lp, n)) < 1e-9
    print("  K1 keys keep the named pairs opposite, K2 keys give English 22 or more half-turns; W2 agrees with a brute-force sum: ok")
    s = [rng.choice(H.CODES_ALL) for _ in range(87)]
    c = M.doublet_shuffle(s, rng)
    assert len(breaks_of(slots(s))) == len(breaks_of(slots(c))) and Counter(s) == Counter(c)
    print("  copies keep the half-turn count: ok")
    t0 = time.time()
    rates = {f: fit_rate(args.corpus, f, args.seed) for f in FITS}
    for f in FITS:
        print(f"  {f}: English alone {rates[f]['base']} half-turns, fitted r = {rates[f]['r']:.3f}")
    print(f"  fitting took {H.fmt_secs(time.time() - t0)}")
    jobs, meta = [], []
    for f in SEARCH:
        r = rates.get(f, {}).get('r', 0)
        q, plain, o, sp = plant(f, 1, 0, r, Z.derive_seed('selftest', f))
        pay = 4 * math.log(r) if r else 0.0
        for x in (q, M.doublet_shuffle(list(q), random.Random(9))):
            jobs.append((f, x, pay, SEARCH_SET[f][0], SEARCH_SET[f][1] // (10 if f[0] == 'A' else 1), 77))
        meta.append((plain, o, sp))
    total = 0.0
    for i, f in enumerate(SEARCH):
        t0 = time.time()
        a, b = Z.run_jobs(pool, family_job, jobs[2 * i:2 * i + 2])
        dt = (time.time() - t0) / (1 if workers > 1 else 2) * (10 if f[0] == 'A' else 1)   # AD, AS: a tenth here
        plain, o, sp = meta[i]
        acc = sum(x == y for x, y in zip(a['text'], plain)) / 87 if a['order'] == o else 0
        n = sum(TARGETS[f].values()) + REAL_SEEDS
        total += n * dt / workers
        print(f"  {f:<3} planted {a['stat']:.3f}, its scrambled copy {b['stat']:.3f}; letters right {acc:.0%}; "
              f"{sp} spoiled; {dt:.1f}s a search, {n} searches")
        print(f"      planted {plain[:60]}\n      found   {a['text'][:60]}")
    print(f"ESTIMATED FULL RUN on {workers} workers: about {H.fmt_secs(total * 1.15)} (add up to half again if the laptop runs hot)")


# ============================================================== main
def main():
    global SEQ
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--corpus', default='english.txt')
    ap.add_argument('--out', default='nextthree_out')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--hours', type=float, default=0, help='stop by itself after this many hours')
    ap.add_argument('--seed', type=int, default=1897)
    ap.add_argument('--only', nargs='+', choices=FAMILIES)
    ap.add_argument('--fresh', action='store_true', help='discard saved state and start over')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--stop-when-done', action='store_true', help='accepted for habit; it always stops when done')
    args = ap.parse_args()
    begin, t_start = iso(), time.time()
    print(f"START {begin}", flush=True)
    if not os.path.exists(args.corpus):
        raise SystemExit(f"corpus not found: {args.corpus}")
    workers = max(1, args.workers)

    if args.selftest:
        init_tables(args.corpus)
        pool = Z.mp.Pool(workers, initializer=init_worker, initargs=(args.corpus,)) if workers > 1 else None
        try:
            selftest(args, pool, workers)
        finally:
            if pool:
                pool.terminate()
                pool.join()
        print(f"START {begin}\nEND   {iso()}")
        return

    SEQ, source = Z.load_seq()
    assert SEQ[31] == 11 and len(breaks_of(slots(SEQ))) == N_HALF, "not the consensus reading"
    os.makedirs(args.out, exist_ok=True)
    sp, rp, lp = (os.path.join(args.out, x) for x in ('state.json', 'report.txt', 'log.txt'))

    def log(msg):
        line = f"{iso()} {msg}"
        print(line, flush=True)
        with open(lp, 'a', encoding='utf-8') as fh:
            fh.write(line + '\n')

    if os.path.exists(sp) and not args.fresh:
        with open(sp, encoding='utf-8') as fh:
            state = json.load(fh)
        if state['seq'] != SEQ or state['version'] != VERSION or state['seed'] != args.seed:
            raise SystemExit("saved state is from a different version, seed or transcription; use --fresh or another --out")
    else:
        state = dict(version=VERSION, seq=SEQ, seed=args.seed, started=begin, elapsed=0.0, sessions=0, targets=TARGETS,
                     search=SEARCH_SET, rates={}, fits={}, kgate={}, fam={f: dict(real=[], doublet=[], shuffle=[], controls=[]) for f in SEARCH},
                     log=[])
    init_tables(args.corpus)

    def save():
        Z.save_json(sp, state)
        Z.write_text(rp, build_report(state))

    if args.report_only:
        Z.write_text(rp, build_report(state))
        print(f"report written to {rp}\nEND   {iso()}")
        return
    only = args.only or FAMILIES
    Z.keep_awake()
    pool = Z.mp.Pool(workers, initializer=init_worker, initargs=(args.corpus,)) if workers > 1 else None
    state['sessions'] += 1
    log(f"START session {state['sessions']}, workers {workers}, cipher from {source}")
    last = time.time()

    def tick(msg):
        nonlocal last
        t = time.time()
        state['elapsed'] += t - last
        last = t
        state['log'] = (state['log'] + [f"{iso()} {msg}"])[-200:]
        log(msg)
        save()

    try:
        for f in FITS:
            if f not in state['rates']:
                state['rates'][f] = fit_rate(args.corpus, f, args.seed)
        if 'words' not in state and any(f in only for f in WORDFAMS):
            state['words'] = word_test(pool, args.corpus, SEQ, WORD_COPIES, args.seed)
            tick("test 1 (word breaks) done")
        for f in FITS:
            if f not in state['fits']:
                state['fits'][f] = fit_test(args.corpus, f, state['rates'][f]['r'], 200000, args.seed, SEQ)
                tick(f"model of the hand, fit {f} done")
        while True:
            if args.hours and time.time() - t_start > args.hours * 3600:
                log("hour limit reached")
                break
            stg = stages(state, only)
            if not stg:
                log("all targets met")
                break
            *_, f, kind, goal = stg[0]
            have = len(state['fam'][f][kind])
            n = min(goal - have, workers * (8 if f[0] == 'N' else 2))
            t0 = time.time()
            do_batch(pool, state, f, kind, n)
            if kind == 'real' and f[0] == 'K' and have + n >= REAL_SEEDS:
                h = key_halfturns(args.corpus, max(state['fam'][f]['real'], key=lambda x: x['stat'])['key'], 20000, args.seed)
                state['kgate'][f] = dict(mean=float(h.mean()), lo=float(np.percentile(h, 2.5)),
                                         hi=float(np.percentile(h, 97.5)), p=two_sided(N_HALF, h))
            tick(f"{f} {kind} {have + n}/{goal}  ({H.fmt_secs(time.time() - t0)})")
    except KeyboardInterrupt:
        print("\nStopped by Ctrl+C. Finished batches are saved; run the same command to resume.")
    finally:
        if pool is not None:
            pool.terminate()
            pool.join()
        save()
        log(f"END session, {H.fmt_secs(time.time() - t_start)} this session")
        print(f"START {begin}\nEND   {iso()}\nreport: {rp}")


if __name__ == '__main__':
    Z.mp.freeze_support()
    main()
