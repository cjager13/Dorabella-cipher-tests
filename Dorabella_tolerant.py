#!/usr/bin/env python3
"""
Dorabella TOLERANT test and CONSENSUS RERUNS (review of 22 December 2026).

  python Dorabella_tolerant.py --selftest           # checks, planted messages, time estimate.
                                                    # Never scores the cipher.
  python Dorabella_tolerant.py --only EN ES         # the new error-tolerant test alone
  python Dorabella_tolerant.py                      # everything; results in tolerant_out\\
  python Dorabella_tolerant.py --report-only        # rewrite the report from saved state

Ctrl+C any time; the same command resumes. It stops by itself when every family is finished.
Needs the other Dorabella_*.py scripts of the repository, Dorabella_transcription.csv,
english.txt and numpy in this folder. Family E3 also needs your private
Elgar_letters_to_1897.txt (read locally only; E3 is left out if the file is missing).

WHY
  The review found (1) that power had only ever been measured with 0 or 2 misread symbols, while
  about 10 of the 87 are uncertain and the ordinary any-key search misses half of messages with 10
  misreads; and (2) that the any-key searches of round 2 were never rerun when the consensus
  reading was adopted.
  Checking this script also showed (3) that the round 2 runs started between 1 and 8 October (three,
  date, styles, cribs and the quotation tests) were scored with a different english.txt from the one in
  the repository. Each run was consistent within itself, so its p-values stand, but the reruns
  below differ from them in the scoring text as well as in the reading.

PRE-REGISTERED (frozen 23 December 2026, before this script touched the cipher; settings chosen on
planted messages and their copies only). The 0.05 is split in two halves.

PART A, THE ERROR-TOLERANT TEST. Two families, line p < 0.025 / 2 = 0.0125.
  The key is fixed, so no freedom is spent on finding it. Instead ANY symbol may have been drawn or
  read one step (45 degrees) out, either way, at a price of 4 for each symbol so changed. The best
  text is found exactly (dynamic programming), not by a random search.
  EN  Elgar's notebook key.
  ES  Every walk of the alphabet round the eight directions (4,096 keys; the notebook key is one).
  5 reading orders. Statistic: quadgram score less the payments, per four-letter group. 2,000
  pair-preserving copies of each, no early stop. A pass must also read as English.

PART B, THE CONSENSUS RERUNS. 27 families, line p < 0.025 / 27 = 0.00093.
  The original searches, called unchanged from the original scripts, on the corrected reading:
  * Fixed at the consensus reading (symbols 23, 32, 34, 85, 86 = 14, 11, 12, 14, 12):
      T3 TB PC PD PE              Dorabella_three.py
      DA DT                       Dorabella_date.py (date)
      SA ST  NA NT  OA OT         the same two for the scales, numbers and note-name keys
      H2 H3 HF                    Dorabella_homophones.py
      CK                          Dorabella_circlekeys.py
  * Symbol 32 opened (18 or 11) beside the 9 uncertain symbols already chosen in the search:
      S1 S2 S3 S4 S5              Dorabella_styles.py
      E1 E2 E3                    Dorabella_elgarstyle.py
      CA CB                       the any-key crib test C1 with the lists of Dorabella_cribs.py and
                                  Dorabella_morecribs.py; which cribs are eligible is decided again,
                                  by the original rule, on copies only
  Not rerun: the quotation tests, and families already run on the consensus reading or with 32 open.
  Real = median of 5 seeds. Up to 2,500 pair-preserving copies, taken in a fixed order.
  STOPPING RULE: a family stops at the first copy, from the 100th on, where 10 copies have done as
  well as the real cipher. This cannot change a verdict: with 2,500 copies a family passes only if
  at most ONE copy does as well, so by then it has already missed. It only saves time. p is
  then (1 + copies as good) / (1 + copies run). Plain shuffles are not run (information only before).

POWER, BOTH PARTS. Planted messages written by each family's own rule. Part A: 0, 5, 10, 15, 20 or 25
symbols one step out (Dracula). Part B: 0, 2, 4 or 6 (the original planted texts). Power is given at the
pass line in part A; in part B as the share above the copies' 95th percentile and the share above
every copy. A miss with power under 50% is INCONCLUSIVE.

A miss does not mean "no message". It means no message of that kind, with about that many errors.
"""
import argparse
import datetime
import json
import math
import os
import random
import signal
import statistics
import sys
import time

import numpy as np

import Dorabella_notebook as NB            # notebook key and consensus reading
import Dorabella_date as D
import Dorabella_scales as SC
import Dorabella_homophones as HM
import Dorabella_circlekeys as CK
import Dorabella_styles as S
import Dorabella_cribs as C
FIRST_CRIBS = list(C.ALL_CRIBS)
_argv = list(sys.argv)                     # Dorabella_morecribs.py removes an option on import
import Dorabella_morecribs as MC           # noqa: E402
sys.argv[:] = _argv
import Dorabella_elgarstyle as ES          # noqa: E402  (adds styles E1 E2 E3 to S)
import Dorabella_language as LANG          # noqa: E402

Z = NB.Z
H, M = Z.H, Z.M
CRIB_LISTS = {'CA': FIRST_CRIBS, 'CB': list(C.ALL_CRIBS)}
VERSION = 1
TOL = ['EN', 'ES']
THREE = ['T3', 'TB', 'PC', 'PD', 'PE']
KEYSET = {'D': ('date', D.DIGIT_KEYS, D.NUMBER_KEYS), 'S': ('scales',), 'N': ('numbers',), 'O': ('notes',)}
DATEFAM = ['DA', 'DT', 'SA', 'ST', 'NA', 'NT', 'OA', 'OT']
HOMO = ['H2', 'H3', 'HF']
STYLE = ['S1', 'S2', 'S3', 'S4', 'S5', 'E1', 'E2', 'E3']
CRIB = ['CA', 'CB']
OPEN32 = STYLE + CRIB                       # families that choose uncertain symbols in the search
# cheapest first
RERUN = ['CK', 'PE'] + HOMO + ['ST', 'NT', 'DT', 'OT'] + STYLE + ['OA', 'SA', 'NA', 'DA', 'T3', 'PD', 'PC', 'TB'] + CRIB
FAMILIES = TOL + RERUN
assert len(RERUN) == 27
LINE_A, LINE_B = 0.025 / 2, 0.025 / 27
PAY = -4.0
COPIES_A, COPIES_B, FLOOR_B, ENOUGH = 2000, 2500, 100, 10
REAL_SEEDS = 5
NOISE_A, NOISE_B = (0, 5, 10, 15, 20, 25), (0, 2, 4, 6)
SLOW = ('T3', 'TB', 'PC', 'PD', 'CA', 'CB', 'DA', 'SA', 'NA', 'OA')
PARAMS = {'three': dict(sa=dict(masc=(8, 15000), PC=(4, 10000, 24, 8, 15000), PD=(30, 8, 15000), alpha3=(12, 40000))),
          'date': dict(restarts=6, iters=10000), 'homo': dict(restarts=6, iters=60000),
          'style': dict(restarts=12, iters=20000), 'crib': dict(r1=2, i1=6000, keep=12, r2=10, i2=20000)}
BEFORE = {'T3': .35, 'TB': .84, 'PC': .41, 'PD': .64, 'PE': .87, 'DA': .38, 'DT': .77, 'SA': .86, 'ST': .72, 'NA': .048,
          'NT': .12, 'OA': .91, 'OT': .41, 'H2': .37, 'H3': .63, 'HF': .30, 'CK': .35, 'S1': .88, 'S2': .26, 'S3': .62,
          'S4': .66, 'S5': .33, 'E1': .26, 'E2': .36, 'E3': .30, 'CA': .37, 'CB': .009}
DESC = {'EN': "notebook key, any symbol may be one step out", 'ES': "4,096 spoke-walk keys, any symbol may be one step out",
        'T3': 'transposition, any key', 'TB': 'transposition variants, any key', 'PC': 'any key + period-3 letter shift',
        'PD': 'any key + period-3 symbol turns', 'PE': 'three alphabets in turn', 'DA': 'date as shifts or turns, any key',
        'DT': 'date as a transposition, any key', 'SA': 'scales as shifts or turns, any key',
        'ST': 'scales as a transposition, any key', 'NA': 'birthdays, ages: shifts or turns, any key',
        'NT': 'birthdays, ages: transposition, any key', 'OA': 'note names: shifts or turns, any key',
        'OT': 'note names: transposition, any key', 'H2': 'up to 2 symbols a letter', 'H3': 'up to 3 symbols a letter',
        'HF': 'homophones for common letters', 'CK': 'circle-and-cross keys, no search', 'S1': 'vowels dropped',
        'S2': 'words backwards', 'S3': 'phonetic spelling', 'S4': 'first letters of words', 'S5': 'pig Latin',
        'E1': 'no AND', 'E2': "Elgar's shorthand", 'E3': "Elgar's own voice", 'CA': 'cribs, first list',
        'CB': 'cribs, religious words and places'}
CORPUS = 'english.txt'
FIXED = OPEN = ALTS = None                  # set in main (and, unscored, by the self-test)


def iso():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')


# ============================================================== part A: exact error-tolerant search
KEYS = {}


def tol_keys(fam):
    """(number of keys, 24) letters by symbol."""
    if fam not in KEYS:
        if fam == 'EN':
            rows = [Z.ELGAR]
        else:
            rows = []
            for start in range(8):
                for step in (1, -1):
                    for bits in range(256):
                        row = [0] * 24
                        for k, grp in enumerate(NB.NOTEBOOK_GROUPS):
                            d = (start + step * k) % 8
                            for loop in range(3):
                                row[loop * 8 + d] = H.LIDX[H.fold_base(grp[loop if bits >> k & 1 else 2 - loop])]
                        rows.append(row)
        KEYS[fam] = np.array(rows, dtype=np.int32)
    return KEYS[fam]


def one_step(c):
    """For each symbol: itself, and the same shape one step either way."""
    c = np.asarray(c)
    lo, d = c // 8 * 8, c % 8
    return np.stack([c, lo + (d + 1) % 8, lo + (d - 1) % 8], axis=1)            # (87, 3)


def tol_dp(K, c, trace=False):
    """Best score of every key in K on slots c (reading order). With trace (one key): the text too."""
    opt = one_step(c)
    L = K[:, opt]                                                              # (keys, 87, 3)
    Q = Z.QT32
    pay = np.array([0, PAY, PAY], dtype=np.float32)
    F = np.broadcast_to(pay[:, None, None] + pay[None, :, None] + pay[None, None, :], (len(K), 3, 3, 3))
    back = []
    for t in range(3, 87):
        ix = ((L[:, t - 3, :, None, None, None] * 24 + L[:, t - 2, None, :, None, None]) * 24
              + L[:, t - 1, None, None, :, None]) * 24 + L[:, t, None, None, None, :]
        W = F[:, :, :, :, None] + Q[ix]
        if trace:
            back.append(W[0].argmax(axis=0))
        F = W.max(axis=1) + pay
    flat = F.reshape(len(K), 27)
    if not trace:
        return flat.max(axis=1) / 84
    b, m, d = np.unravel_index(int(flat[0].argmax()), (3, 3, 3))
    path = [int(d), int(m), int(b)]
    for bk in reversed(back):
        path.append(int(bk[path[-1], path[-2], path[-3]]))
    path.reverse()
    return float(flat[0].max()) / 84, [int(L[0, q, o]) for q, o in enumerate(path)], [q for q, o in enumerate(path) if o]


def tol_job(fam, seq):
    K = tol_keys(fam)
    sl = np.array([Z.slot_of(x) for x in seq])
    best = (-1e9, 0, 0)
    for oi, o in enumerate(Z.KNOWN_ORDERS):
        c = sl[Z.known_order(o)]
        for a in range(0, len(K), 512):
            s = tol_dp(K[a:a + 512], c)
            j = int(s.argmax())
            if s[j] > best[0]:
                best = (float(s[j]), a + j, oi)
    _, k, oi = best
    R = Z.known_order(Z.KNOWN_ORDERS[oi])
    s, p, ch = tol_dp(K[k:k + 1], sl[R], trace=True)
    assert abs(s - best[0]) < 1e-3, "trace and search disagree"
    return dict(stat=round(s, 5), text=Z.text_of(p), note=f"{Z.KNOWN_ORDERS[oi]}; symbols moved one step: "
                f"{', '.join(str(x) for x in sorted(R[q] + 1 for q in ch)) or 'none'} ({len(ch)})"
                + ('' if fam == 'EN' else f"; key {k}: " + ' '.join(H.LETTERS[x] for x in K[k])))


HELD = None


def tol_plant(fam, noise, seed):
    """87 letters from the last 15% of Dracula, a key of the family, any order, `noise` symbols one step out."""
    global HELD
    if HELD is None:
        t = H.fold_base(LANG.load_letters(CORPUS))
        HELD = t[int(len(t) * .85):-20000]                                     # stops short of the licence text
    rng = random.Random(seed)
    i = rng.randrange(len(HELD) - 87)
    plain = HELD[i:i + 87]
    K = tol_keys(fam)
    inv = Z.inverse([int(x) for x in K[rng.randrange(len(K))]])
    R = Z.known_order(rng.choice(Z.KNOWN_ORDERS))
    seq = [0] * 87
    for ch, r in zip(plain, R):
        seq[r] = Z.code_of_slot(inv[H.LIDX[ch]])
    for q in rng.sample(range(87), noise):
        loop, d = divmod(seq[q], 10)
        seq[q] = loop * 10 + ((d - 1 + rng.choice((-1, 1))) % 8 + 1)
    return seq, {}, plain


# ============================================================== part B: the original searches
MEMBERS = {}


def date_members(fam):
    """The original settings for one key set (D date, S scales, N numbers, O note names)."""
    k = fam[0]
    if k not in MEMBERS:
        cfg = KEYSET[k]
        dk, nk = (cfg[1], cfg[2]) if k == 'D' else (SC.SETS[cfg[0]]['digit'], SC.SETS[cfg[0]]['number'])
        MEMBERS[k] = D.build_members(dk, nk)
    return MEMBERS[k]


def init_tables():
    Z.init_tables(CORPUS)
    Z.QT32 = Z.QT.astype(np.float32)
    S.corpus_words(CORPUS)


def init_worker(corpus):
    global CORPUS
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    CORPUS = corpus
    init_tables()


def search(pool, fam, items, workers, elig):
    """items: [(seq, alts, seed)]. The registered search on each; [dict(stat, text, note)]."""
    if fam in TOL:
        return Z.run_jobs(pool, tol_job, [(fam, s) for s, _, _ in items])
    if fam in THREE:
        out = []
        for mem in Z.family_search(pool, [(fam, s, sd) for s, _, sd in items], PARAMS['three']):
            r = Z.summarize_members(mem)
            out.append(dict(stat=round(r['stat'], 5), text=r['text'], note=f"{Z.member_label(fam, r['best'])} {r['param'] or ''}"))
        return out
    if fam in DATEFAM:
        res = D.run_family(pool, 'D' + fam[1], [(s, date_members(fam), sd) for s, _, sd in items], PARAMS['date'])
        return [dict(stat=r['stat'], text=r['text'], note=r['best']) for r in map(D.summarize, res)]
    if fam in HOMO:
        res = HM.run_family(pool, fam, [(s, sd) for s, _, sd in items], PARAMS['homo'])
        return [dict(stat=r['stat'], text=r['text'], note=f"{r['order']}; {r['note']}") for r in map(HM.summarize, res)]
    if fam == 'CK':
        out = []
        for (s, _, _), top in zip(items, CK.run_family(pool, [s for s, _, _ in items])):
            r = CK.summarize(s, top)
            out.append(dict(stat=r['stat'], text=r['text'], note=f"{r['order']}; {CK.label(r['key'])}"))
        return out
    if fam in STYLE:
        P = PARAMS['style']
        jobs = [(CORPUS, fam, s, a, o, P['restarts'], P['iters'], S.derive_seed(sd, o)) for s, a, sd in items for o in S.ORDERS]
        res = S.run_jobs(pool, jobs)
        out = []
        for k in range(len(items)):
            per = res[k * 5:k * 5 + 5]
            i = max(range(5), key=lambda j: per[j][0])
            out.append(dict(stat=round(per[i][0], 5), text=per[i][1], note=f"{S.ORDERS[i]}; alternates used at {per[i][2]}"))
        return out
    P = dict(PARAMS['crib'], workers=8)                    # 8 fixes the job split, and so the seeds
    out = []
    for s, a, sd in items:
        r = C.c1_search(pool, CORPUS, s, a, elig[fam], P, sd)
        out.append(dict(stat=round(r['stat'], 5), text=r['text'], note=f"{r['order']}; crib {r['crib']}"))
    return out


def plant(fam, n, seed, elig):
    """(seq, alts, plaintext, misreads) written by the family's own planter."""
    if fam in TOL:
        nz = NOISE_A[n % len(NOISE_A)]
        return (*tol_plant(fam, nz, seed), nz)
    nz = NOISE_B[n % len(NOISE_B)]
    if fam in THREE:
        s, plain, _, _ = Z.plant(fam, n, nz, seed)
    elif fam in DATEFAM:
        D.DATE_MEMBERS = date_members(fam)
        s, plain, _ = D.plant('D' + fam[1], n, nz, seed)
    elif fam in HOMO:
        s, plain, _, _ = HM.plant(fam, n, nz, seed)
    elif fam == 'CK':
        s, plain, _, _ = CK.plant(n, nz, seed)
    elif fam in STYLE:
        s, a, plain, _ = S.plant(fam, n, nz, seed)
        return s, a, plain, nz
    else:
        s, a, plain, _, _ = C.plant_c1(elig[fam], n, nz, seed)
        return s, a, plain, nz
    return s, {}, plain, nz


def cipher_for(fam):
    return (OPEN, ALTS) if fam in OPEN32 else (FIXED, {})


def copy_of(fam, n, seed0):
    seq, alts = cipher_for(fam)
    sd = Z.derive_seed(seed0, 'copy', fam, n)
    if fam in OPEN32:
        return S.null_tokens('doublet', seq, alts, sd)
    return M.doublet_shuffle(list(seq), random.Random(sd)), {}


def eligible(name, seq, alts):
    """The original eligibility rule, on copies only."""
    C.ALL_CRIBS = CRIB_LISTS[name]
    return C.eligibility(seq, alts)[0]


# ============================================================== progress and p-values
def goals(fam):
    if fam in TOL:
        return dict(real=1, controls=120, copies=COPIES_A)
    return dict(real=1 if fam == 'CK' else REAL_SEEDS, controls=20 if fam in SLOW else 40, copies=COPIES_B)


def result(st, fam):
    """(real median, copies counted, copies as good, p, finished). Copies past the stopping point are ignored."""
    if len(st['real']) < goals(fam)['real']:
        return None, 0, 0, None, False
    med = statistics.median(r['stat'] for r in st['real'])
    k = n = 0
    for x in st['copies']:
        n += 1
        k += x >= med - 1e-9
        if fam not in TOL and n >= FLOOR_B and k >= ENOUGH:
            return med, n, k, (1 + k) / (1 + n), True
    return med, n, k, ((1 + k) / (1 + n) if n else None), n >= goals(fam)['copies']


def next_kind(st, fam):
    g = goals(fam)
    for kind in ('real', 'controls'):
        if len(st[kind]) < g[kind]:
            return kind
    return None if result(st, fam)[4] else 'copies'


def batch(fam, kind, left, workers):
    size = {'EN': 32, 'ES': 2, 'CK': 2, 'PC': .5, 'PD': .25, 'PE': .5}.get(fam)
    if size is None:
        size = 0 if fam in SLOW else (.5 if fam in DATEFAM else 1)
    return max(1, min(left, int(size * workers)))


def do_batch(pool, state, fam, kind, count, workers):
    st, seed0 = state['fam'][fam], state['seed']
    items, meta = [], []
    for n in range(len(st[kind]), len(st[kind]) + count):
        sd = Z.derive_seed(seed0, 'search', fam, kind, n)
        if kind == 'real':
            s, a = cipher_for(fam)
        elif kind == 'copies':
            s, a = copy_of(fam, n, seed0)
        else:
            s, a, plain, nz = plant(fam, n, Z.derive_seed(seed0, 'plant', fam, n), state['elig'])
            meta.append((plain, nz))
        items.append((s, a, sd))
    res = search(pool, fam, items, workers, state['elig'])
    if kind == 'real':
        st['real'] += res
    elif kind == 'copies':
        st['copies'] += [r['stat'] for r in res]
    else:
        for r, (plain, nz) in zip(res, meta):
            st['controls'].append(dict(stat=r['stat'], noise=nz, acc=round(sum(x == y for x, y in zip(r['text'], plain)) / 87, 3)))


# ============================================================== report
def power(st, fam):
    """{misreads: (share past the strict mark, share past the 95th percentile)}, and both overall."""
    d = np.array(st['copies'])
    if len(d) < 50 or not st['controls']:
        return None
    q95 = float(np.quantile(d, .95))
    line = LINE_A if fam in TOL else None

    def strict(x):
        return (1 + (d >= x).sum()) / (1 + len(d)) < line if line else x > d.max()
    out = {}
    for nz in sorted({c['noise'] for c in st['controls']}):
        v = [c['stat'] for c in st['controls'] if c['noise'] == nz]
        out[nz] = (float(np.mean([strict(x) for x in v])), float(np.mean([x > q95 for x in v])))
    v = [c['stat'] for c in st['controls']]
    return out, float(np.mean([strict(x) for x in v])), float(np.mean([x > q95 for x in v]))


def verdict(st, fam):
    med, n, k, p, done = result(st, fam)
    if not done:
        return 'running' if n else 'waiting'
    if p < (LINE_A if fam in TOL else LINE_B):
        return 'PAST THE LINE: read the decrypt'
    pw = power(st, fam)
    if pw and pw[1 if fam in TOL else 2] < .5:
        return 'INCONCLUSIVE: power too low'
    return 'No sign of a message of this kind'


def words(fam, text):
    if fam == 'S4':
        return '(initials)'
    return Z.show_words(text)


def build_report(state):
    L = ["DORABELLA TOLERANT TEST AND CONSENSUS RERUNS", f"started {state['started']}   written {iso()}",
         f"compute time {H.fmt_secs(state['elapsed'])}   sessions {state['sessions']}", NB.KEY_NOTE, NB.READ_NOTE,
         "Families S1-S5, E1-E3, CA and CB instead choose the uncertain symbols (now including 32) in the search.", "",
         "A miss means no message OF THAT KIND, with about that many misread symbols. It does not mean no message."]
    for title, fams, line in (("PART A  THE ERROR-TOLERANT TEST", TOL, LINE_A), ("PART B  THE CONSENSUS RERUNS", RERUN, LINE_B)):
        noise = NOISE_A if fams is TOL else NOISE_B
        L += ['', '=' * 112, f"{title}   (line p < {line:.5f}; pair-preserving copies)", '=' * 112,
              f"{'fam':<4}{'p now':>8}{'p before':>9}{'copies':>8}{'as good':>8}   power by misread symbols "
              + ' '.join(f"{x:>4}" for x in noise) + "   verdict"]
        for f in fams:
            st = state['fam'][f]
            if f in state['left_out']:
                L.append(f"{f:<4}   left out: Elgar_letters_to_1897.txt not found")
                continue
            med, n, k, p, done = result(st, f)
            pw = power(st, f)
            cells = ' '.join(f"{pw[0][x][0 if fams is TOL else 1]:>4.0%}" if pw and x in pw[0] else '   -' for x in noise)
            L.append(f"{f:<4}{('-' if p is None else f'{p:.4f}'):>8}{BEFORE.get(f, '-'):>9}{n:>8}{k:>8}{'':>28}{cells}   {verdict(st, f)}")
        L.append("Power: share of planted messages past the pass line." if fams is TOL else
                 "Power: share of planted messages above the copies' 95th percentile. The details give the share above every copy.")
    for f in FAMILIES:
        st = state['fam'][f]
        if not st['real']:
            continue
        med, n, k, p, done = result(st, f)
        L += ['', '-' * 112, f"{f}  {DESC[f]}", '-' * 112]
        if med is not None:
            L.append(f"real {med:.3f} (seeds {', '.join(f'''{r['stat']:.3f}''' for r in st['real'])})")
        if n:
            d = st['copies'][:n]
            L.append(f"copies {n}{' (stopped early by the rule)' if done and n < goals(f)['copies'] else ''}: mean {statistics.mean(d):.3f}, "
                     f"95th percentile {float(np.quantile(d, .95)):.3f}, best {max(d):.3f}")
        pw = power(st, f)
        if pw:
            L.append(f"planted {len(st['controls'])}: {pw[1]:.0%} {'past the line' if f in TOL else 'above every copy'}, "
                     f"{pw[2]:.0%} above the 95th percentile")
        b = max(st['real'], key=lambda r: r['stat'])
        L.append(f"best decrypt [{b['stat']:.3f}] {b['note']}")
        L += ['    ' + b['text'][a:a + 29] for a in range(0, len(b['text']), 29)]
        L.append('    words: ' + words(f, b['text']))
    L += ['', 'Run log (last 15):'] + ['  ' + x for x in state['log'][-15:]]
    return '\n'.join(L) + '\n'


# ============================================================== self-test (never scores the cipher)
def brute(K, c):
    """tol_dp checked the slow way on a short message."""
    import itertools
    opt, best = one_step(c), -1e9
    for ch in itertools.product(range(3), repeat=len(c)):
        p = [int(K[opt[q, o]]) for q, o in enumerate(ch)]
        s = sum(Z.QL[((p[i] * 24 + p[i + 1]) * 24 + p[i + 2]) * 24 + p[i + 3]] for i in range(len(c) - 3))
        best = max(best, s + PAY * sum(o > 0 for o in ch))
    return best


def selftest(pool, workers, fams, elig):
    print("SELF-TEST. The cipher is not scored here.")
    print("  consensus reading:", ' '.join(f"{q}={FIXED[q - 1]}" for q in (23, 32, 34, 85, 86)), "| symbols open in the search:",
          ' '.join(str(q + 1) for q in sorted(ALTS)))
    assert [FIXED[q - 1] for q in (23, 32, 34, 85, 86)] == [14, 11, 12, 14, 12] and ALTS[31] == 11 and OPEN[31] == 18
    K = tol_keys('ES')
    assert len({tuple(r) for r in K.tolist()}) == 4096 and Z.ELGAR in K.tolist() and all(sorted(r) == list(range(24)) for r in K.tolist())
    rng = random.Random(3)
    c = [rng.randrange(24) for _ in range(9)]
    opt = one_step(c)
    F = np.array([[[0 + PAY * ((a > 0) + (b > 0) + (d > 0)) for d in range(3)] for b in range(3)] for a in range(3)])
    L = K[5][opt]
    for t in range(3, 9):
        G = np.full((3, 3, 3), -1e9)
        for a in range(3):
            for b in range(3):
                for e in range(3):
                    for d in range(3):
                        v = F[a, b, e] + Z.QL[((L[t - 3, a] * 24 + L[t - 2, b]) * 24 + L[t - 1, e]) * 24 + L[t, d]] + PAY * (d > 0)
                        G[b, e, d] = max(G[b, e, d], v)
        F = G
    assert abs(F.max() - brute(K[5], c)) < 1e-6
    s, _, plain = tol_plant('EN', 0, 5)
    full = [Z.slot_of(x) for x in s]
    fast = tol_dp(K[7:8], full)[0]
    one, p, ch = tol_dp(K[7:8], full, trace=True)
    again = (sum(Z.QL[((p[i] * 24 + p[i + 1]) * 24 + p[i + 2]) * 24 + p[i + 3]] for i in range(84)) + PAY * len(ch)) / 84
    assert abs(fast - one) < 1e-4 and abs(one - again) < 1e-4
    print("  4,096 spoke keys, one of them Elgar's; the exact search agrees with trying every combination: ok")
    q = {'ts': dict(real=[dict(stat=0.0)] * 5, copies=[1.0] * 10 + [-1.0] * 300)}
    assert result(q['ts'], 'T3')[1:] == (100, 10, 11 / 101, True)
    assert (1 + 1) / (1 + COPIES_B) < LINE_B <= (1 + 2) / (1 + COPIES_B)
    print("  stopping rule: ten copies as good is far past the one that a pass allows: ok")
    total, bound = 0.0, 0.0
    for f in fams:
        big = f in SLOW or f in ('PC', 'PD')
        n = 2 if f in TOL else 0                                   # part A: 10 misreads; part B: a clean message
        s, a, plain, nz = plant(f, n, Z.derive_seed('selftest', f), elig)
        g = goals(f)
        if big:                                                    # time a sample of the jobs, not a whole search
            t0 = time.time()
            if f in CRIB:
                pl = [(w, o, i, sl) for w in elig[f] for (o, i, sl) in C.placements(w, s, a)]
                P = PARAMS['crib']
                C.run(pool, C.complete_job, [(CORPUS, s, a, pl[j:j + 1], P['r1'], P['i1'], j) for j in range(2 * workers)])
                t1 = time.time()
                C.run(pool, C.complete_job, [(CORPUS, s, a, pl[j:j + 1], P['r2'], P['i2'], j) for j in range(workers)])
                dt = (t1 - t0) / (2 * workers) * len(pl) + (time.time() - t1) / workers * P['keep']
            elif f in DATEFAM:
                mem = date_members(f)['sub']
                Z.run_jobs(pool, D.sa_job, [(s, mem[j], 6, 10000, j) for j in range(2 * workers)])
                dt = (time.time() - t0) / (2 * workers) * len(mem)
            elif f == 'PC':
                c, ph = Z.member_inputs('PC', s, 0)
                Z.run_jobs(pool, Z.anneal, [('shift3', c, ph, 4, 10000, j, [0, j, j]) for j in range(2 * workers)])
                dt = (time.time() - t0) / (2 * workers) * 2 * (576 + 24 * 3)
            else:
                cfg = PARAMS['three']['sa']['PD' if f == 'PD' else 'masc']
                Z.run_jobs(pool, Z.sa_job, [(f, s, j, cfg, j) for j in range(workers)])
                dt = (time.time() - t0) / workers * len(Z.get_fam()[f])
            msg = 'timed on a sample'
        else:
            k = max(1, workers // (1 if f in TOL else 5)) if pool else 1
            t0 = time.time()
            r = search(pool, f, [(s, a, j) for j in range(k)], workers, elig)[0]
            dt = (time.time() - t0) / k
            acc = sum(x == y for x, y in zip(r['text'], plain)) / 87
            msg = f"planted message with {nz} misreads: score {r['stat']:.3f}, letters right {acc:.0%}"
        few = sum(g.values()) if f in TOL else g['real'] + g['controls'] + min(COPIES_B, max(FLOOR_B, ENOUGH / BEFORE[f]))
        total += few * dt
        bound = max(bound, sum(g.values()) * dt)
        print(f"  {f:<3} {dt:7.2f}s a search, about {few:.0f} searches = {H.fmt_secs(few * dt)}   {msg}", flush=True)
    print(f"ESTIMATED RUN on {workers} workers: about {H.fmt_secs(total)} if the reruns stop where their old p-values suggest.")
    print(f"  A family that gets close to its line runs on to 2,500 copies; the slowest could take {H.fmt_secs(bound)} by itself.")


# ============================================================== main
def main():
    global CORPUS, FIXED, OPEN, ALTS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--corpus', default='english.txt')
    ap.add_argument('--out', default='tolerant_out')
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
    CORPUS = args.corpus
    if not os.path.exists(CORPUS):
        raise SystemExit(f"corpus not found: {CORPUS}")
    FIXED, source = Z.load_seq()
    OPEN, ALTS = S.load_cipher()
    ALTS = dict(ALTS)
    ALTS[31] = 11
    S.SEQ, S.ALTS = OPEN, ALTS                       # the planters copy the pattern of uncertain symbols
    left_out = [] if os.path.exists(ES.LETTERS_FILE) else ['E3']
    fams = [f for f in (args.only or FAMILIES) if f not in left_out]
    workers = max(1, args.workers)
    if left_out:
        print(f"{ES.LETTERS_FILE} not found: family E3 is left out")

    def start_pool():
        return Z.mp.Pool(workers, initializer=init_worker, initargs=(CORPUS,)) if workers > 1 else None

    if args.selftest:
        init_tables()
        pool = start_pool()
        try:
            selftest(pool, workers, fams, {f: eligible(f, OPEN, ALTS) for f in CRIB if f in fams})
        finally:
            if pool:
                pool.terminate()
                pool.join()
        print(f"START {begin}\nEND   {iso()}")
        return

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
        if (state['version'], state['seed'], state['fixed'], state['open']) != (VERSION, args.seed, FIXED, OPEN):
            raise SystemExit("saved state is from a different version, seed or transcription; use --fresh or another --out")
        state['left_out'] = left_out
    else:
        state = dict(version=VERSION, seed=args.seed, fixed=FIXED, open=OPEN, alts={str(k): v for k, v in ALTS.items()},
                     started=begin, elapsed=0.0, sessions=0, elig={}, left_out=left_out, log=[],
                     fam={f: dict(real=[], controls=[], copies=[]) for f in FAMILIES})
    init_tables()
    if args.report_only:
        Z.write_text(rp, build_report(state))
        print(f"report written to {rp}\nEND   {iso()}")
        return
    Z.keep_awake()
    pool = start_pool()
    state['sessions'] += 1
    log(f"START session {state['sessions']}, workers {workers}, cipher from {source}")
    last = time.time()

    def save():
        Z.save_json(sp, state)
        Z.write_text(rp, build_report(state))

    try:
        for f in fams:
            if f in CRIB and f not in state['elig']:
                state['elig'][f] = eligible(f, OPEN, ALTS)
                log(f"{f}: {len(state['elig'][f])} eligible cribs")
            while True:
                if args.hours and time.time() - t_start > args.hours * 3600:
                    log("hour limit reached")
                    raise KeyboardInterrupt
                st = state['fam'][f]
                kind = next_kind(st, f)
                if kind is None:
                    break
                goal = goals(f)[kind]
                n = batch(f, kind, goal - len(st[kind]), workers)
                t0 = time.time()
                do_batch(pool, state, f, kind, n, workers)
                t = time.time()
                state['elapsed'] += t - last
                last = t
                msg = f"{f} {kind} {len(st[kind])}/{goal}  ({H.fmt_secs(t - t0)})"
                if kind == 'copies':
                    _, m, k, p, done = result(st, f)
                    msg += f"  as good {k}, p = {p:.4f}{'  FINISHED: ' + verdict(st, f) if done else ''}"
                state['log'] = (state['log'] + [f"{iso()} {msg}"])[-200:]
                log(msg)
                save()
        log("all chosen families finished")
    except KeyboardInterrupt:
        print("\nStopped. Finished batches are saved; run the same command to resume.")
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
