#!/usr/bin/env python3
"""
Dorabella HAND TEST (H5): do people drawing Elgar's symbols turn them round without meaning to?

  python Dorabella_handtest.py --selftest       # checks and power, on made-up volunteers
  python Dorabella_handtest.py --template 6     # makes empty files handtest_in\\v01.txt to v06.txt
  python Dorabella_handtest.py                  # scores them; results in handtest_out\\

It takes seconds, so there is nothing to resume. Needs only numpy.

HOW TO COLLECT
  Give each volunteer "Symbol Writing Score Sheet.pdf" (two pages, one box per symbol) and a pen. Do not mention half-turns, Elgar or
  the Dorabella until everyone has finished. Use numbers, not names. Five volunteers or more.
  Type each page as codes, as in Dorabella_transcription.csv: loops (1-3), then the way it opens
  (1 up, 2 up-right, 3 right, 4 down-right, 5 down, 6 down-left, 7 left, 8 up-left). ? = unreadable.
  Type what is DRAWN, not what was meant. Best is a typist who has not seen this note or the message.
  A second, separate reading of the same page can go in v01b.txt; it is used only to report agreement.

  File layout (spaces and line breaks do not matter; # starts a comment):
      FREE
      13 27 31 ...
      MESSAGE
      37 23 22 ...

RULES (frozen 23 December 2026, before any volunteer had drawn anything). Two tests, so the line is
p < 0.05 / 2 = 0.025.
  F  FREE WRITING (part 1 of the sheet, symbols with no message). Do people make too many half-turns by
     themselves? Statistic: half-turns, loops ignored, as a share of neighbouring pairs that are not the
     same symbol twice, pooled over volunteers. Compared with 20,000 shuffles of each person's own
     symbols. (Repeats are left out because people avoid them, which alone would raise the share.)
  M  THE MESSAGE (part 2). Do slips turn a symbol to face the one before it? Take every symbol whose
     direction is wrong and which should not have faced the last symbol drawn. Random slips
     would make it face that symbol 1 time in 7. One-sided binomial test, pooled.
     The turning rate = such turns / all symbols that could have been turned. The Dorabella needs
     about 0.17 with the notebook key (habit D of Dorabella_nextthree.py).
  Reading the result:
     F past the line   a hand with no message can make the habit: the 27 needs no cipher rule.
     M past the line, and 0.10 or more inside or below the 95% interval of the rate: habit D is real
                       and strong enough to have damaged a real message.
     M rate wholly under 0.10: careful copying does not produce it at the Dorabella's strength.
     Fewer than 5 volunteers: reported, but no verdict.
  For information only: same-loop half-turns, pairs on one axis, and "posture blocks" (the fewest
  crossings between two groups of four directions, over all 35 ways to split the eight; the Dorabella has
  18). Posture blocks were reported by christophemarc and confirmed by Frostbyrne (GitHub issue 1).
  Change of 24 December 2026, before anything had been scored: the blank-paper sheet became a printed
  form with 87 boxes for each part, because a first trial on blank paper lost count. The message, the
  tests and the line are the same. That trial is a pilot and is not scored or pooled. Drawing in boxes
  may weaken a habit that depends on flowing handwriting, so a miss here says less than a pass.
  Change of 26 December 2026, after five volunteers were scored (F p = 0.86, M p = 0.71): volunteer 1
  placed the free symbols one kind at a time, not in order, so F needs a fifth person. The next new
  volunteer fills in a corrected page 1 that asks for the boxes in order. F is then rescored once, with
  volunteer 1's free page left out and the new one in, whatever it shows. M is finished.
  Pooled results treat these volunteers as given: one person with a strong habit can carry a test, so
  each person is listed.
"""
import argparse
import datetime
import itertools
import math
import os
import random
import re
import time

import numpy as np

MESSAGE = ("WE WALKED BY THE RIVER THIS MORNING AND SAW TWO GREY HERONS "
           "STANDING IN THE SHALLOW WATER NEAR THE OLD MILL")
GROUPS = {3: 'ABC', 4: 'DEF', 5: 'GHI', 6: 'KLM', 7: 'NOP', 8: 'QRS', 1: 'TUW', 2: 'XYZ'}
KEY = {ch: (loop + 1) * 10 + d for d, g in GROUPS.items() for loop, ch in enumerate(g)}
KEY['J'], KEY['V'] = KEY['I'], KEY['U']
MEANT = [KEY[ch] for ch in MESSAGE if ch != ' ']
CODES = sorted(set(KEY.values()))
SPLITS = [c for c in itertools.combinations(range(1, 9), 4) if 1 in c]
LINE, STRONG, MIN_PEOPLE, SHUFFLES = 0.025, 0.10, 5, 20000
DORA = dict(share=27 / 82, half=27, pairs=86)          # 4 of the Dorabella's 86 pairs are a symbol twice


def iso():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')


def ptext(p):
    return 'p < 0.0001' if p < 0.0001 else f'p = {p:.4f}'


def opp(d):
    return (d + 3) % 8 + 1


# ============================================================== counting
def counts(seq):
    """Neighbour counts; pairs with an unreadable symbol (0) are skipped."""
    p = [(a, b) for a, b in zip(seq, seq[1:]) if a and b]
    half = [(a, b) for a, b in p if b % 10 == opp(a % 10)]
    differ = [x for x in p if x[0] != x[1]]
    cross = min(sum((a % 10 in s) != (b % 10 in s) for a, b in p) for s in SPLITS) if p else 0
    return dict(pairs=len(p), differ=len(differ), half=len(half), same_loop=sum(a // 10 == b // 10 for a, b in half),
                axis=sum((a % 10 - b % 10) % 4 == 0 for a, b in p), cross=cross)


def shuffled(seq, n, rng):
    """Half-turns and non-repeat pairs in n shuffles of one person's symbols."""
    s = np.array([x for x in seq if x])
    a = s[np.argsort(rng.random((n, len(s))), axis=1)]
    half = ((a[:, 1:] % 10 - a[:, :-1] % 10) % 8 == 4).sum(1)
    return half, (a[:, 1:] != a[:, :-1]).sum(1)


def free_test(people, n, rng):
    h = sum(counts(s)['half'] for s in people)
    d = sum(counts(s)['differ'] for s in people)
    sh = [shuffled(s, n, rng) for s in people]
    ref = sum(x[0] for x in sh) / np.maximum(1, sum(x[1] for x in sh))
    x = h / max(1, d)
    return dict(share=x, expected=float(ref.mean()), p=float((1 + (ref >= x - 1e-12).sum()) / (1 + n)))


# ============================================================== the message
def align(drawn, meant):
    """Pairs (place in drawn or None, place in meant or None), allowing symbols left out or added."""
    n, m = len(drawn), len(meant)

    def cost(a, b):
        return 0 if a == b else (0.5 if not a else (0.8 if a // 10 == b // 10 or a % 10 == b % 10 else 1.1))
    G = 1.3
    D = [[0.0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        for j in range(m + 1):
            if i or j:
                D[i][j] = min(D[i - 1][j - 1] + cost(drawn[i - 1], meant[j - 1]) if i and j else 1e9,
                              D[i - 1][j] + G if i else 1e9, D[i][j - 1] + G if j else 1e9)
    out, i, j = [], n, m
    while i or j:
        if i and j and abs(D[i][j] - D[i - 1][j - 1] - cost(drawn[i - 1], meant[j - 1])) < 1e-9:
            i, j = i - 1, j - 1
            out.append((i, j))
        elif i and abs(D[i][j] - D[i - 1][j] - G) < 1e-9:
            i -= 1
            out.append((i, None))
        else:
            j -= 1
            out.append((None, j))
    return out[::-1]


def slips(drawn, meant=None):
    meant = meant or MEANT
    r = dict(read=0, wrong=0, wrong_way=0, wrong_loops=0, chances=0, tested=0, turned=0, kept_loops=0, took_loops=0,
             left_out=0, added=0)
    for i, j in align(drawn, meant):
        if i is None:
            r['left_out'] += 1
            continue
        if j is None:
            r['added'] += 1
            continue
        a, b = drawn[i], meant[j]
        if not a:
            continue
        r['read'] += 1
        r['wrong'] += a != b
        way = a % 10 != b % 10
        r['wrong_way'] += way
        r['wrong_loops'] += a // 10 != b // 10
        prev = drawn[i - 1] if i else 0
        if not prev or b % 10 == opp(prev % 10):
            continue
        r['chances'] += 1
        r['tested'] += way
        if way and a % 10 == opp(prev % 10):
            r['turned'] += 1
            r['kept_loops'] += a // 10 == b // 10
            r['took_loops'] += a // 10 == prev // 10 and a // 10 != b // 10
    return r


def binom_tail(k, n, p):
    return 1.0 if k == 0 else min(1.0, sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1)))


def wilson(k, n, z=1.96):
    if not n:
        return 0.0, 1.0
    c, h = (k + z * z / 2) / (n + z * z), z / (n + z * z) * math.sqrt(k * (n - k) / n + z * z / 4)
    return max(0.0, c - h), min(1.0, c + h)


def message_test(people):
    r = [slips(s) for s in people]
    k, n, N = (sum(x[f] for x in r) for f in ('turned', 'tested', 'chances'))
    lo, hi = wilson(k, N)
    return dict(turned=k, tested=n, chances=N, p=binom_tail(k, n, 1 / 7), rate=k / N if N else 0.0, lo=lo, hi=hi, each=r)


# ============================================================== files
def parse(path):
    with open(path, encoding='utf-8-sig') as fh:
        text = '\n'.join(x.split('#')[0] for x in fh.read().upper().splitlines())
    parts = re.split(r'\b(FREE|MESSAGE)\b', text)
    out = {}
    for name, body in zip(parts[1::2], parts[2::2]):
        seq = []
        for t in re.split(r'[\s,;]+', body.strip()):
            if not t:
                continue
            if t == '?':
                seq.append(0)
            elif re.fullmatch(r'[1-3][1-8]', t):
                seq.append(int(t))
            else:
                raise SystemExit(f"{path}: '{t}' in {name} is not a code. Use 11 to 38 (second digit 1-8), or ?")
        out[name] = seq
    if not any(out.values()):
        return None
    return out


def make_templates(folder, n):
    os.makedirs(folder, exist_ok=True)
    for i in range(1, n + 1):
        p = os.path.join(folder, f'v{i:02d}.txt')
        if os.path.exists(p):
            print(f"  {p} exists, left alone")
            continue
        with open(p, 'w', encoding='utf-8') as fh:
            fh.write(f"# Volunteer {i}. Codes: loops 1-3, then opens 1 up 2 up-right 3 right 4 down-right 5 down 6 down-left 7 left 8 up-left\n"
                     "# Type what is drawn. ? = unreadable\nFREE\n\n\nMESSAGE\n\n")
        print(f"  made {p}")


# ============================================================== report
def verdicts(nf, nm, F, M):
    out = []
    if not F:
        out.append("F  no free writing entered.")
    elif nf < MIN_PEOPLE:
        out.append(f"F  no verdict: {nf} volunteers, {MIN_PEOPLE} needed.")
    elif F['p'] < LINE:
        out.append("F  PAST THE LINE: people make too many half-turns with no message at all.")
    else:
        out.append("F  Not past the line: free writing shows no clear half-turn habit.")
    if not M:
        out.append("M  no message entered.")
    elif nm < MIN_PEOPLE:
        out.append(f"M  no verdict: {nm} volunteers, {MIN_PEOPLE} needed.")
    elif M['hi'] < STRONG:
        out.append(f"M  Turning rate is under {STRONG:.2f}: careful copying does not produce the habit at the Dorabella's strength (0.17)."
                   + (" It is still more than random slips would give." if M['p'] < LINE else ""))
    elif M['p'] < LINE:
        out.append("M  PAST THE LINE: slips turn symbols to face the last one, at a rate that could have damaged a real message.")
    else:
        out.append("M  Unclear: too few slips to tell. More volunteers would help.")
    return out


def report(people, second, started, F, M):
    free = {v: p['FREE'] for v, p in people.items() if p.get('FREE')}
    mess = {v: p['MESSAGE'] for v, p in people.items() if p.get('MESSAGE')}
    L = ["DORABELLA HAND TEST (H5) REPORT", f"started {started}   written {iso()}",
         f"{len(people)} volunteers; two tests, line p < {LINE}", ""] + verdicts(len(free), len(mess), F, M)
    if F:
        L += ['', "PART 1, FREE WRITING (symbols with no message)",
              f"  half-turns are {F['share']:.1%} of pairs that differ; {F['expected']:.1%} expected from shuffles; {ptext(F['p'])}",
              f"  the Dorabella has {DORA['share']:.1%}",
              "  volunteer   pairs  half-turns   share  same-loop  one axis  posture crossings"]
        for v, s in free.items():
            c = counts(s)
            L.append(f"  {v:<10}{c['pairs']:>7}{c['half']:>12}{c['half'] / max(1, c['differ']):>8.0%}{c['same_loop']:>11}{c['axis']:>10}{c['cross']:>19}")
        L.append(f"  {'Dorabella':<10}{86:>7}{27:>12}{27 / 82:>8.0%}{13:>11}{41:>10}{18:>19}")
    if M:
        c0 = counts(MEANT)
        L += ['', "PART 2, THE MESSAGE",
              f"  wrong directions that could be tested: {M['tested']}; turned to face the last symbol: {M['turned']} "
              f"({M['tested'] / 7:.1f} expected from random slips); {ptext(M['p'])}",
              f"  turning rate {M['rate']:.3f} of {M['chances']} chances (95% interval {M['lo']:.3f} to {M['hi']:.3f}); the Dorabella needs about 0.17",
              "  volunteer    read  wrong  direction  loops  turned  kept loops  copied loops  left out  added  half-turns  crossings"]
        for (v, s), r in zip(mess.items(), M['each']):
            c = counts(s)
            L.append(f"  {v:<10}{r['read']:>7}{r['wrong']:>7}{r['wrong_way']:>11}{r['wrong_loops']:>7}{r['turned']:>8}{r['kept_loops']:>12}"
                     f"{r['took_loops']:>14}{r['left_out']:>10}{r['added']:>7}{c['half']:>12}{c['cross']:>11}")
        L.append(f"  {'as meant':<10}{len(MEANT):>7}{0:>7}{0:>11}{0:>7}{0:>8}{0:>12}{0:>14}{0:>10}{0:>7}{c0['half']:>12}{c0['cross']:>11}")
        L.append("  kept loops = habit D; copied loops = habit S")
    if second:
        L += ['', "SECOND READINGS"]
        for v, p in second.items():
            for part in ('FREE', 'MESSAGE'):
                a, b = people.get(v, {}).get(part), p.get(part)
                if a and b:
                    L.append(f"  {v} {part}: " + (f"{sum(x == y for x, y in zip(a, b))} of {len(a)} symbols agree" if len(a) == len(b)
                                                  else f"lengths differ, {len(a)} and {len(b)}: check for a missed symbol"))
    return '\n'.join(L) + '\n'


# ============================================================== self-test
def pretend(rng, habit_free, habit_message, slip=0.03):
    free = [rng.choice(CODES)]
    while len(free) < 87:
        x = rng.choice(CODES)
        if rng.random() < habit_free:
            x = x // 10 * 10 + opp(free[-1] % 10)
        if x != free[-1]:
            free.append(x)
    out = []
    for b in MEANT:
        if out and rng.random() < habit_message:
            b = b // 10 * 10 + opp(out[-1] % 10)
        elif rng.random() < slip:
            b = b // 10 * 10 + (b % 10 - 1 + rng.randrange(1, 8)) % 8 + 1
        out.append(b)
    return dict(FREE=free, MESSAGE=out)


def selftest():
    print("SELF-TEST on made-up volunteers.")
    c = counts(MEANT)
    assert len(MEANT) == 87 and len(CODES) == 24 and c['half'] == 14
    assert [opp(d) for d in range(1, 9)] == [5, 6, 7, 8, 1, 2, 3, 4]
    print(f"  the message has {len(MEANT)} letters and, written correctly, {c['half']} half-turns: ok")
    d = [int(x) for x in '11 15 21 25 33 37 32 32'.split()]
    c = counts(d)
    assert (c['pairs'], c['differ'], c['half'], c['same_loop'], c['axis']) == (7, 6, 4, 3, 5)
    clean = slips(MEANT)
    assert clean['wrong'] == clean['turned'] == clean['left_out'] == clean['added'] == 0
    s = MEANT[:]
    s[10] = MEANT[10] // 10 * 10 + opp(MEANT[9] % 10)
    r = slips(s)
    assert (r['wrong'], r['turned'], r['kept_loops']) == (1, 1, 1)
    r = slips(MEANT[:30] + MEANT[31:])
    assert (r['left_out'], r['wrong']) == (1, 0)
    r = slips(MEANT[:50] + [0] + MEANT[51:])
    assert (r['read'], r['wrong']) == (86, 0)
    print("  one turned symbol, one left out and one unreadable are each scored as such: ok")
    rng, nr = random.Random(5), np.random.default_rng(5)
    for name, hf, hm in (("no habit", 0, 0), ("habit at the Dorabella's strength", .2, .17), ("habit at half that strength", .1, .085)):
        for n in (5, 6, 10):
            f = m = under = 0
            for _ in range(200):
                g = [pretend(rng, hf, hm) for _ in range(n)]
                f += free_test([x['FREE'] for x in g], 1000, nr)['p'] < LINE
                q = message_test([x['MESSAGE'] for x in g])
                m += q['p'] < LINE and q['hi'] >= STRONG
                under += q['hi'] < STRONG
            print(f"  {name}, {n:>2} volunteers: F past the line {f / 2:.0f}%, M past the line {m / 2:.0f}%, M rate under 0.10 {under / 2:.0f}%")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--in', dest='folder', default='handtest_in')
    ap.add_argument('--out', default='handtest_out')
    ap.add_argument('--template', type=int, metavar='N', help='make N empty volunteer files')
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args()
    begin, t0 = iso(), time.time()
    print(f"START {begin}")
    if args.selftest:
        selftest()
    elif args.template:
        make_templates(args.folder, args.template)
    else:
        if not os.path.isdir(args.folder):
            raise SystemExit(f"no folder {args.folder}. Make one with --template 6")
        people, second = {}, {}
        for f in sorted(os.listdir(args.folder)):
            m = re.fullmatch(r'(v\d+)(b?)\.txt', f.lower())
            if not m:
                continue
            p = parse(os.path.join(args.folder, f))
            if p is None:
                print(f"  {f} is empty, skipped")
            else:
                (second if m[2] else people)[m[1]] = p
        if not people:
            raise SystemExit("no volunteer files filled in yet")
        free = [p['FREE'] for p in people.values() if p.get('FREE')]
        mess = [p['MESSAGE'] for p in people.values() if p.get('MESSAGE')]
        text = report(people, second, begin, free_test(free, SHUFFLES, np.random.default_rng(1897)) if free else None,
                      message_test(mess) if mess else None)
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, 'report.txt'), 'w', encoding='utf-8') as fh:
            fh.write(text)
        with open(os.path.join(args.out, 'log.txt'), 'a', encoding='utf-8') as fh:
            fh.write(f"START {begin}\n{len(people)} volunteers scored: {', '.join(people)}\nEND   {iso()}\n")
        print(text)
        print(f"report: {os.path.join(args.out, 'report.txt')}")
    print(f"START {begin}\nEND   {iso()}   ({time.time() - t0:.1f}s)")


if __name__ == '__main__':
    main()
