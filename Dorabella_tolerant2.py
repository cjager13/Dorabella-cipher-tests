#!/usr/bin/env python3
"""
Dorabella_tolerant2.py  -  the same test as Dorabella_tolerant.py, many times faster.

HOW TO RUN (stop Dorabella_tolerant.py first with Ctrl+C; both write to tolerant_out)
  python -m pip install numba                       # once
  python Dorabella_tolerant2.py --selftest          # proves old and new code agree, then a time estimate
  python Dorabella_tolerant2.py                     # carries on from the saved work in tolerant_out
  python Dorabella_tolerant2.py --only TB CA CB     # these families only
  python Dorabella_tolerant2.py --report-only       # rewrite the report from saved state
Ctrl+C stops and saves. The same command resumes. All options of Dorabella_tolerant.py work here.

NEEDS every file that Dorabella_tolerant.py needs, that script itself, and the free package numba.

WHAT CHANGED
  Speed only. The two slow inner searches (any key, with or without a fixed period-3 shift; any key
  around a crib) are compiled with numba. They draw the same random numbers in the same order as
  Python's own generator, so every search returns the same score and the same decrypt as before. The
  families, keys, copies, seeds, planted messages, pass line and stopping rule all come from
  Dorabella_tolerant.py, unchanged. Finished work is kept.

SAFETY
  Before its first new search the script saves a backup, tolerant_out/state_before_v2.json, and
  repeats one search that Dorabella_tolerant.py had already finished. If the two scores differ it
  stops. The report says where the faster code took over.

  Families that are already finished are left alone. If you start again from nothing (--fresh), the
  families other than T3, PC, TB, CA and CB still run at the old speed.
"""
import argparse
import math
import os
import random
import shutil
import sys
import time

import numpy as np

try:
    from numba import njit
except ImportError:
    raise SystemExit("This script needs the free package numba. Install it once with:\n"
                     "    python -m pip install numba\nthen run the script again.")

import Dorabella_tolerant as T

Z, C, S, H = T.Z, T.C, T.S, T.H
OLD_ANNEAL, OLD_FIXED = Z.anneal, C.anneal_fixed
OLD_INIT, OLD_BATCH, OLD_DO, OLD_REPORT = T.init_worker, T.batch, T.do_batch, T.build_report
FAST = ('T3', 'PC', 'TB', 'CA', 'CB')
_Q = {}


# ============================================================== Python's random numbers, compiled
# mt: 624 state words plus the position, exactly as random.Random(seed).getstate() gives them
def mt_state(seed):
    return np.array(random.Random(seed).getstate()[1], dtype=np.uint32)


@njit(cache=True)
def u32(mt):
    k = int(mt[624])
    if k >= 624:
        for i in range(624):
            y = (int(mt[i]) & 0x80000000) | (int(mt[(i + 1) % 624]) & 0x7fffffff)
            v = int(mt[(i + 397) % 624]) ^ (y >> 1)
            if y & 1:
                v ^= 0x9908b0df
            mt[i] = v
        k = 0
    y = int(mt[k])
    mt[624] = k + 1
    y ^= y >> 11
    y ^= (y << 7) & 0x9d2c5680
    y ^= (y << 15) & 0xefc60000
    y ^= y >> 18
    return y


@njit(cache=True)
def rnd(mt):                                   # random.random()
    a = u32(mt) >> 5
    b = u32(mt) >> 6
    return (a * 67108864.0 + b) * (1.0 / 9007199254740992.0)


@njit(cache=True)
def below(mt, n):                              # random.randrange(n)
    bits = 0
    while (n >> bits) > 0:
        bits += 1
    r = u32(mt) >> (32 - bits)
    while r >= n:
        r = u32(mt) >> (32 - bits)
    return r


@njit(cache=True)
def shuffle(mt, x):                            # random.shuffle(x)
    for i in range(len(x) - 1, 0, -1):
        j = below(mt, i + 1)
        x[i], x[j] = x[j], x[i]


# ============================================================== shared pieces of the searches
@njit(cache=True)
def window(Q, p, s):
    return Q[((p[s] * 24 + p[s + 1]) * 24 + p[s + 2]) * 24 + p[s + 3]]


@njit(cache=True)
def touched(pos, cnt, a, b, n, out):
    """Quadgram windows that contain symbol a or b, in order. Returns how many."""
    mark = np.zeros(n, dtype=np.uint8)
    for x in (a, b):
        for t in range(cnt[x]):
            q = pos[x, t]
            for s in range(max(0, q - 3), min(q, n - 4) + 1):
                mark[s] = 1
    m = 0
    for s in range(n - 3):
        if mark[s]:
            out[m] = s
            m += 1
    return m


@njit(cache=True)
def core_plain(Q, c, sh, restarts, iters, T0, fac, mt):
    """Z.anneal for the models masc and shift3 with the shift fixed."""
    n = len(c)
    pos = np.zeros((24, n), dtype=np.int64)
    cnt = np.zeros(24, dtype=np.int64)
    for q in range(n):
        pos[c[q], cnt[c[q]]] = q
        cnt[c[q]] += 1
    used = np.array([x for x in range(24) if cnt[x] > 0])
    nu = len(used)
    lst = np.zeros((576, n), dtype=np.int64)
    num = np.full(576, -1, dtype=np.int64)
    all_best = -1e18
    all_p = np.zeros(n, dtype=np.int64)
    p = np.zeros(n, dtype=np.int64)
    val = np.zeros(n)
    new = np.zeros(n)
    for _ in range(restarts):
        key = np.arange(24)
        shuffle(mt, key)
        cur = 0.0
        for q in range(n):
            p[q] = (key[c[q]] + sh[q]) % 24
        for s in range(n - 3):
            val[s] = window(Q, p, s)
            cur += val[s]
        best = cur
        bp = p.copy()
        Tm = T0
        for _it in range(iters):
            i = used[below(mt, nu)]
            j = below(mt, 23)
            if j >= i:
                j += 1
            ab = i * 24 + j if i < j else j * 24 + i
            m = num[ab]
            if m < 0:
                m = touched(pos, cnt, i, j, n, lst[ab])
                num[ab] = m
            ss = lst[ab]
            o = 0.0
            for t in range(m):
                o += val[ss[t]]
            li, lj = key[i], key[j]
            for t in range(cnt[i]):
                q = pos[i, t]
                x = lj + sh[q]
                p[q] = x - 24 if x >= 24 else x
            for t in range(cnt[j]):
                q = pos[j, t]
                x = li + sh[q]
                p[q] = x - 24 if x >= 24 else x
            w = 0.0
            for t in range(m):
                new[t] = window(Q, p, ss[t])
                w += new[t]
            d = w - o
            if d >= 0 or rnd(mt) < math.exp(d / Tm):
                key[i], key[j] = lj, li
                for t in range(m):
                    val[ss[t]] = new[t]
                cur += d
                if cur > best:
                    best = cur
                    bp[:] = p
            else:
                for t in range(cnt[i]):
                    q = pos[i, t]
                    x = li + sh[q]
                    p[q] = x - 24 if x >= 24 else x
                for t in range(cnt[j]):
                    q = pos[j, t]
                    x = lj + sh[q]
                    p[q] = x - 24 if x >= 24 else x
            Tm *= fac
        if best > all_best:
            all_best = best
            all_p[:] = bp
    return all_best, all_p


@njit(cache=True)
def core_fixed(Q, c, A, amb, key0, isfree, free_slots, free_letters, restarts, iters, T0, fac, pflip, mt):
    """C.anneal_fixed: any key with the crib's letters held, uncertain symbols chosen in the search."""
    n = len(c)
    na, nf = len(amb), len(free_slots)
    lst = np.zeros((576, n), dtype=np.int64)
    num = np.zeros(576, dtype=np.int64)
    pos = np.zeros((24, n), dtype=np.int64)
    cnt = np.zeros(24, dtype=np.int64)
    e = np.zeros(n, dtype=np.int64)
    p = np.zeros(n, dtype=np.int64)
    val = np.zeros(n)
    new = np.zeros(n)
    all_best = -1e18
    all_p = np.zeros(n, dtype=np.int64)
    for _ in range(restarts):
        e[:] = c
        for t in range(na):
            if rnd(mt) < 0.5:
                e[amb[t]] = A[amb[t]]
        cnt[:] = 0
        num[:] = -1
        for q in range(n):
            pos[e[q], cnt[e[q]]] = q
            cnt[e[q]] += 1
        key = key0.copy()
        fl = free_letters.copy()
        shuffle(mt, fl)
        for t in range(nf):
            key[free_slots[t]] = fl[t]
        cur = 0.0
        for q in range(n):
            p[q] = key[e[q]]
        for s in range(n - 3):
            val[s] = window(Q, p, s)
            cur += val[s]
        best = cur
        bp = p.copy()
        Tm = T0
        for _it in range(iters):
            if na > 0 and rnd(mt) < pflip:
                q = amb[below(mt, na)]
                was = e[q]
                now = c[q] if was == A[q] else A[q]
                lo, hi = max(0, q - 3), min(q, n - 4) + 1
                o = 0.0
                for s in range(lo, hi):
                    o += val[s]
                p[q] = key[now]
                w = 0.0
                for s in range(lo, hi):
                    w += window(Q, p, s)
                d = w - o
                if d >= 0 or rnd(mt) < math.exp(d / Tm):
                    e[q] = now
                    t = 0
                    while pos[was, t] != q:
                        t += 1
                    cnt[was] -= 1
                    pos[was, t] = pos[was, cnt[was]]
                    pos[now, cnt[now]] = q
                    cnt[now] += 1
                    num[:] = -1
                    for s in range(lo, hi):
                        val[s] = window(Q, p, s)
                    cur += d
                    if cur > best:
                        best = cur
                        bp[:] = p
                else:
                    p[q] = key[was]
                Tm *= fac
                continue
            i = e[below(mt, n)]
            if not isfree[i]:
                i = free_slots[below(mt, nf)]
            j = free_slots[below(mt, nf)]
            if j == i:
                Tm *= fac
                continue
            ab = i * 24 + j if i < j else j * 24 + i
            m = num[ab]
            if m < 0:
                m = touched(pos, cnt, i, j, n, lst[ab])
                num[ab] = m
            ss = lst[ab]
            o = 0.0
            for t in range(m):
                o += val[ss[t]]
            li, lj = key[i], key[j]
            for t in range(cnt[i]):
                p[pos[i, t]] = lj
            for t in range(cnt[j]):
                p[pos[j, t]] = li
            w = 0.0
            for t in range(m):
                new[t] = window(Q, p, ss[t])
                w += new[t]
            d = w - o
            if d >= 0 or rnd(mt) < math.exp(d / Tm):
                key[i], key[j] = lj, li
                for t in range(m):
                    val[ss[t]] = new[t]
                cur += d
                if cur > best:
                    best = cur
                    bp[:] = p
            else:
                for t in range(cnt[i]):
                    p[pos[i, t]] = li
                for t in range(cnt[j]):
                    p[pos[j, t]] = lj
            Tm *= fac
        if best > all_best:
            all_best = best
            all_p[:] = bp
    return all_best, all_p


# ============================================================== drop-in replacements
def table(q):
    """The quadgram list as an array, built once for each list."""
    if id(q) not in _Q:
        _Q[id(q)] = (np.array(q, dtype=np.float64), q)      # keeping q stops its id being used again
    return _Q[id(q)][0]


def anneal(model, c, ph, restarts, iters, seed, fixed=None):
    if model != 'masc' and not (model == 'shift3' and fixed is not None):
        return OLD_ANNEAL(model, c, ph, restarts, iters, seed, fixed)
    n = len(c)
    prm = list(fixed) if fixed is not None else None
    sh = np.array([prm[ph[q]] if model == 'shift3' else 0 for q in range(n)], dtype=np.int64)
    fac = (Z.SA_T1 / Z.SA_T0) ** (1.0 / max(1, iters))
    s, p = core_plain(table(Z.QL), np.array(c, dtype=np.int64), sh, restarts, iters, Z.SA_T0, fac, mt_state(seed))
    return s / (n - 3), [int(x) for x in p], Z.param_label(model, prm)


def anneal_fixed(c, A, fixed, frozen, restarts, iters, seed):
    n = len(c)
    letters = set(fixed.values())
    key0 = np.zeros(24, dtype=np.int64)
    for s, l in fixed.items():
        key0[s] = l

    def ints(x):
        return np.array(x, dtype=np.int64)
    s, p = core_fixed(table(S.QL), ints(c), ints(A), ints([q for q in range(n) if A[q] >= 0 and q not in frozen]), key0,
                      np.array([s not in fixed for s in range(24)]), ints([s for s in range(24) if s not in fixed]),
                      ints([l for l in range(24) if l not in letters]), restarts, iters, S.SA_T0,
                      (S.SA_T1 / S.SA_T0) ** (1.0 / iters), S.PFLIP, mt_state(seed))
    return s / (n - 3), ''.join(C.LET[x] for x in p)


def install():
    Z.anneal, C.anneal_fixed = anneal, anneal_fixed


def fast_init(corpus):                         # runs in every worker
    OLD_INIT(corpus)
    install()


# ============================================================== same run, larger batches
def batch(fam, kind, left, workers):
    """How many searches between two saves. Seeds go by search number, so this cannot change a result."""
    size = {'PC': 1, 'TB': 1, 'T3': 2, 'CA': .5, 'CB': .5}.get(fam)
    return OLD_BATCH(fam, kind, left, workers) if size is None else max(1, min(left, int(size * workers)))


_checked = []


def check_saved(pool, state, workers):
    """Repeat one finished search; stop if the score is not the saved one."""
    for f in ('PC', 'TB', 'CA', 'CB', 'T3'):
        st = state['fam'][f]
        for kind in ('copies', 'real'):
            if st[kind]:
                s, a = T.copy_of(f, 0, state['seed']) if kind == 'copies' else T.cipher_for(f)
                sd = Z.derive_seed(state['seed'], 'search', f, kind, 0)
                t0 = time.time()
                got = T.search(pool, f, [(s, a, sd)], workers, state['elig'])[0]['stat']
                old = st[kind][0] if kind == 'copies' else st[kind][0]['stat']
                if abs(got - old) > 1e-6:
                    raise SystemExit(f"STOPPED: {f} {kind} 1 was {old} and is now {got}. Nothing was added. "
                                     "Please send this message to Claude.")
                return f"{f} {kind} 1 repeated: {got:.5f}, the same as saved ({H.fmt_secs(time.time() - t0)})"
    return "no finished search of a fast family to repeat"


def do_batch(pool, state, fam, kind, count, workers):
    if not _checked:
        _checked.append(1)
        if 'v2' not in state:
            src = os.path.join(OUT, 'state.json')
            if os.path.exists(src):
                shutil.copyfile(src, os.path.join(OUT, 'state_before_v2.json'))
        msg = f"{T.iso()} v2 check: {check_saved(pool, state, workers)}"
        print(msg, flush=True)
        state['log'].append(msg)
        with open(os.path.join(OUT, 'log.txt'), 'a', encoding='utf-8') as fh:
            fh.write(msg + '\n')
        if 'v2' not in state:
            state['v2'] = {f: {k: len(state['fam'][f][k]) for k in ('real', 'controls', 'copies')}
                           for f in FAST if T.next_kind(state['fam'][f], f)}
    OLD_DO(pool, state, fam, kind, count, workers)


def build_report(state):
    text = OLD_REPORT(state)
    if 'v2' in state:
        done = '; '.join(f"{f} after {v['real']} real, {v['controls']} planted, {v['copies']} copies" for f, v in state['v2'].items())
        text = text.replace('\n', f"\nDorabella_tolerant2.py (same searches and random numbers, compiled) took over: {done}\n", 1)
    return text


# ============================================================== self-test
def selftest(corpus, workers):
    print("SELF-TEST. The cipher is not scored here: planted messages and scrambled copies only.")
    T.CORPUS = corpus
    T.FIXED, _ = Z.load_seq()
    T.OPEN, alts = S.load_cipher()
    T.ALTS = dict(alts)
    T.ALTS[31] = 11
    S.SEQ, S.ALTS = T.OPEN, T.ALTS
    T.init_tables()
    r, m = random.Random(99), mt_state(99)
    for _ in range(2000):
        assert r.random() == rnd(m) and r.randrange(23) == below(m, 23) and r.randrange(5) == below(m, 5)
    x, y = list(range(24)), np.arange(24)
    r.shuffle(x)
    shuffle(m, y)
    assert x == y.tolist()
    print("  random numbers: the compiled generator gives Python's own numbers, ok")
    slow = quick = 0.0
    for k in range(12):
        fam = ('PC', 'TB', 'T3')[k % 3]
        s = T.plant(fam, k, 7000 + k, {})[0] if k % 2 else T.copy_of(fam, 5000 + k, 1)[0]
        c, ph = Z.member_inputs(fam, s, k % len(Z.get_fam()[fam]))
        job = ('shift3', c, ph, 2, 6000, k, [0, k, 2 * k]) if fam == 'PC' else ('masc', c, ph, 2, 6000, k)
        anneal(*job[:3], 1, 10, *job[5:])
        t0 = time.time()
        a = OLD_ANNEAL(*job)
        t1 = time.time()
        b = anneal(*job)
        slow, quick = slow + t1 - t0, quick + time.time() - t1
        assert a == b, f"{fam}: old {a[0]} new {b[0]}"
    print(f"  any-key search: 12 of 12 give the same score, decrypt and shift, ok   ({slow / quick:.0f} times faster)")
    elig = {f: T.eligible(f, T.OPEN, T.ALTS) for f in ('CA', 'CB')}
    slow = quick = 0.0
    for k in range(12):
        s, a, _, _ = T.plant('CB', k, 8000 + k, elig)
        pl = [(w, o, i, sl) for w in elig['CB'] for (o, i, sl) in C.placements(w, s, a)]
        job = (corpus, s, a, [pl[(k * 37) % len(pl)]], 2, 6000, k)
        res = []
        for fn in (anneal_fixed, OLD_FIXED, anneal_fixed):
            C.anneal_fixed = fn
            t0 = time.time()
            res.append(C.complete_job(*job))
            dt = time.time() - t0
        quick += dt
        C.anneal_fixed = OLD_FIXED
        t0 = time.time()
        assert C.complete_job(*job) == res[0] == res[1] == res[2]
        slow += time.time() - t0
    print(f"  crib search: 12 of 12 give the same score and decrypt, ok   ({slow / quick:.0f} times faster)")
    install()
    pool = Z.mp.Pool(workers, initializer=fast_init, initargs=(corpus,)) if workers > 1 else None
    try:
        T.search(pool, 'TB', [(T.copy_of('TB', 9000, 1)[0], {}, 1)], workers, elig)         # warm the workers up
        print(f"  TIME on {workers} workers (a family with 10 copies as good at 100 stops there; the longest case is 2,500):")
        for f in ('PC', 'TB', 'CA', 'CB'):
            k = max(1, workers // 2) if f == 'PC' else 1
            items = [(*T.copy_of(f, 9001 + j, 1), j) for j in range(k)]
            t0 = time.time()
            T.search(pool, f, items, workers, elig)
            dt = (time.time() - t0) / k
            print(f"    {f}  {dt:6.1f}s a search    100 copies {H.fmt_secs(125 * dt):>12}    2,500 copies {H.fmt_secs(2525 * dt):>12}", flush=True)
    finally:
        if pool:
            pool.terminate()
            pool.join()


# ============================================================== main
OUT = 'tolerant_out'


def main():
    global OUT
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--out', default='tolerant_out')
    ap.add_argument('--corpus', default='english.txt')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--selftest', action='store_true')
    args, _ = ap.parse_known_args()
    OUT = args.out
    if {'-h', '--help'} & set(sys.argv):
        print(__doc__)
        return
    if args.selftest:
        begin = T.iso()
        print(f"START {begin}", flush=True)
        selftest(args.corpus, max(1, args.workers))
        print(f"START {begin}\nEND   {T.iso()}")
        return
    install()
    T.init_worker, T.batch, T.do_batch, T.build_report = fast_init, batch, do_batch, build_report
    T.main()


if __name__ == '__main__':
    Z.mp.freeze_support()
    main()
