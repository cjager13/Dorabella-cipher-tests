#!/usr/bin/env python3
"""
Dorabella LISZT FRAGMENT: do the 18 margin glyphs on Elgar's 1886 concert programme spell
18 notes of Liszt's Les Preludes (bars 201-204), and do they share the Dorabella's half-turns?

  python Dorabella_liszt.py        # a few seconds; results in liszt_out/

Needs Dorabella_transcription_Liszt.csv and Dorabella_transcription.csv. No other packages.

PART 1, FROZEN 23 Nov 2026 before the glyph codes were seen: if a note means a glyph, the same
  note always gets the same glyph and different notes different glyphs. Statistic: how many of
  the 153 pairs of positions agree with that rule, against 10,000 random reorderings of the same
  glyphs. Pass: p < 0.01 AND at most 2 glyphs out of place.
  First run in chat on 23 Nov 2026; this script (22 Dec 2026) is the same test written up.
PART 2, EXPLORATORY (noticed after looking, so not a test): turns between neighbouring glyphs,
  against the Dorabella's half-turn rate, for two readings of a poor scan and for simulated
  one-step misreadings. The second reading was made after seeing the first, so it is not blind.
"""
import csv
import os
import random
from datetime import datetime
from functools import lru_cache
from itertools import combinations
from math import comb

OUT = 'liszt_out'
CONSENSUS = {23: 14, 32: 11, 34: 12, 85: 14, 86: 12}
SETS = {3: 'ABC', 4: 'DEF', 5: 'GHI', 6: 'KLM', 7: 'NOP', 8: 'QRS', 1: 'TUW', 2: 'XYZ'}


def rows(path):
    with open(path, encoding='utf-8-sig') as fh:
        return [r for r in csv.DictReader(fh) if (r['position'] or '').strip().isdigit()]


def turns(codes):
    c = [0] * 5
    for a, b in zip(codes, codes[1:]):
        d = (a % 10 - b % 10) % 8
        c[min(d, 8 - d)] += 1
    return c


def at_most(k, n, p):
    return sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))


def most_that_fit(notes, glyphs):
    """Most glyphs that can stay if each pitch keeps one glyph of its own."""
    ps, gs = sorted(set(notes)), sorted(set(glyphs))
    co = [[sum(n == p and g == q for n, g in zip(notes, glyphs)) for q in gs] for p in ps]

    @lru_cache(None)
    def go(i, used):
        if i == len(ps):
            return 0
        return max([go(i + 1, used)] + [co[i][j] + go(i + 1, used | 1 << j)
                                        for j in range(len(gs)) if not used >> j & 1])
    return go(0, 0)


def main():
    os.makedirs(OUT, exist_ok=True)
    log = []

    def say(s=''):
        print(s)
        log.append(s)
    say(f"started  {datetime.now().astimezone().isoformat(timespec='seconds')}")
    R = rows('Dorabella_transcription_Liszt.csv')
    notes = [r['note'] for r in R]
    g1 = [int(r['code']) for r in R]
    g2 = [int(r['claude_second_reading']) for r in R]
    dora = [CONSENSUS.get(int(r['position']), int(r['code'])) for r in rows('Dorabella_transcription.csv')]
    assert len(R) == 18 and len(dora) == 87
    pairs = list(combinations(range(18), 2))

    def agree(g):
        return sum((notes[i] == notes[j]) == (g[i] == g[j]) for i, j in pairs)
    say('LISZT FRAGMENT: 18 margin glyphs against 18 notes')
    say(f"glyphs {' '.join(map(str, g1))}")
    say(f"notes  {' '.join(notes)}")
    say('notebook key reads ' + ''.join(SETS[c % 10][c // 10 - 1] for c in g1))
    say('\nPART 1 (frozen test; pass = p < 0.01 and at most 2 glyphs out of place)')
    rng = random.Random(1)
    real, k = agree(g1), 0
    for _ in range(10000):
        s = g1[:]
        rng.shuffle(s)
        k += agree(s) >= real
    p, off = (1 + k) / 10001, 18 - most_that_fit(notes, g1)
    say(f"  {real} of {len(pairs)} pairs agree, p = {p:.4f}; glyphs out of place: {off}")
    say(f"  repeated-note pairs that share a glyph: "
        f"{sum(notes[i] == notes[j] and g1[i] == g1[j] for i, j in pairs)} of "
        f"{sum(notes[i] == notes[j] for i, j in pairs)}; {len(set(g1))} shapes for {len(set(notes))} pitches")
    say('  verdict: ' + ('PASS' if p < 0.01 and off <= 2 else 'fails'))
    say('\nPART 2 (exploratory): turns between neighbours')
    say(f"  {'':<28}{'0':>5}{'45':>5}{'90':>5}{'135':>5}{'180':>5}")
    for name, g in (('Liszt, first reading', g1), ('Liszt, second reading', g2), ('Dorabella', dora)):
        say(f"  {name:<28}" + ''.join(f"{x:>5}" for x in turns(g)))
    rate = turns(dora)[4] / 86
    say(f"  At the Dorabella's rate ({rate:.0%}), 17 pairs should hold {17 * rate:.1f} half-turns; "
        f"chance of 0: {at_most(0, 17, rate):.4f}, of 0 or 1: {at_most(1, 17, rate):.4f}")
    say(f"  At the rate of English through the notebook key (18%), chance of 0 or 1: {at_most(1, 17, 0.18):.2f}")
    for q in (0.1, 0.2, 0.3):
        tot = 0
        for _ in range(20000):
            s = [c // 10 * 10 + (c % 10 - 1 + rng.choice((-1, 1))) % 8 + 1 if rng.random() < q else c for c in g1]
            tot += turns(s)[4]
        say(f"  if {q:.0%} of glyphs were misread by one step: {tot / 20000:.1f} half-turns on average")
    say(f"\nfinished {datetime.now().astimezone().isoformat(timespec='seconds')}")
    with open(os.path.join(OUT, 'report.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(log) + '\n')


if __name__ == '__main__':
    main()
