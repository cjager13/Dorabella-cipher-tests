# Dorabella-cipher-tests

Fair statistical tests of Edward Elgar's 1897 Dorabella cipher.

**Result: no key tested turns the Dorabella into readable text.** About 30 tests in round 1, 58 pre-registered test families in round 2, 17 in the November 2026 audit, 30 in round 3 and 18 in December 2026: all but four of the key searches score no better than scrambled copies, and none of the four reads. A further 27 any-key families were rerun on the consensus reading of the symbols, and none passed. Known text put through the same tests is recovered almost every time. The four exceptions trace to local quirks of the symbols (a cluster of repeats in line 1, one symbol spaced like word gaps in line 3, and the half-turn habit below), not to a message. Each script already divides its 0.05 among its families, so about 40 script runs would be expected to give about two such passes by chance; four or more happens about 14% of the time, and two of the four are the same cluster in line 1.

![Two paths drawn step by step. The Dorabella keeps turning back along one diagonal; an English sentence in the same key wanders across the page.](map_out/dorabella_vs_english.gif)

*Each symbol as a move: the way it opens, one square per loop. The Dorabella goes back over 36% of its steps, an ordinary English sentence in Elgar's notebook key over 18%. See [The Dorabella as a map](#the-dorabella-as-a-map-26-december-2026).*

**What "chance" means here.** It means the test found no message of the kind it looks for, not that there is no message. A clean English message with one symbol per letter is ruled out. A badly garbled one is not: see [Review, 22-23 December 2026](#review-22-23-december-2026).

The cipher is not random: it has strong habits in which symbol follows which. But scrambled copies that keep those habits do as well as the real cipher in almost every test, in every language, writing style and key tried. Two habits are now established. First, neighbouring symbols are far more often the same shape turned half round than in any enciphered English (p = 0.001), which replicates Hauer et al. (2021). Round 3 tested every coding rule that could produce it (doubled letters, shape homophones, alternate symbols turned, melodic moves): none fits. That points towards the writer's hand, but a first look at another Elgar cipher (the 1886 Liszt fragment) shows almost no half-turns, so the source is still open.

Second, the eight directions fall into two groups of four, and the cipher rarely crosses from one to the other ("posture blocks", found by [christophemarc](https://github.com/christophemarc/Dorabella_Cipher) and confirmed by [Frostbyrne](https://github.com/Frostbyrne/short-cipher-ledger)); see [Results, 23 December 2026](#results-23-december-2026).

**Audit, November 2026.** A review of every file found that the tests built on "Elgar's own key" had used the wrong key (a modern reconstruction, not the key in Elgar's notebook), that symbol 32 had been read differently from every published transcription, and that two ideas (a word-gap symbol, and the cipher as a tune) had never been tested. All of these were rerun or tested; see [Audit, November 2026](#audit-november-2026). Nothing changed the conclusion.

**Round 3, November 2026.** The half-turn habit, the dot in line 3, word gaps in five languages, the languages again with symbol 32 reopened, and the cipher as a tune in three more ways; see [Results, round 3](#results-round-3-18-23-november-2026). All at chance except one result about the half-turn habit, which does not read.

**December 2026.** Keyword keys, the Union Flag as a key, and the Liszt fragment: all at chance; see [Results, December 2026](#results-december-2026).

**Review, 22-23 December 2026.** A second review of every script found no coding error that hides a solution, but corrected how several things were reported, and led to a new error-tolerant test and to reruns on the consensus reading; see [Review, 22-23 December 2026](#review-22-23-december-2026).

**23 December 2026.** Ten more families, none past its line. An English message in Elgar's notebook key, or in any of the 4,096 keys that walk the alphabet round the eight directions, is ruled out even if about a third of the symbols are one step out. An independent audit of this and other projects agrees with the main results; see [Results, 23 December 2026](#results-23-december-2026).

**25 December 2026.** All 27 consensus reruns are finished and none passes. The crib result that crossed its line in October (WELLS) is still there on the new reading, still does not read, and has a known cause in line 1; see [The crib check repeated](#the-crib-check-repeated-25-december-2026).

**26 December 2026.** Five volunteers drew the symbols by hand, with and without a message. None shows the Dorabella's half-turn habit or its posture blocks; see [The hand test](#the-hand-test-h5-26-december-2026). Later the same day, the same-loop half-turns were tried as signals to turn a cipher wheel: four families, all at chance; see [The wheel](#the-wheel-26-december-2026).

**27 December 2026.** All 27 half-turns were tried as signals for a cipher wheel (eight tests) and as decoys (five tests): no pass; see [The wheel, version 2](#the-wheel-version-2-all-the-half-turns). A search of every possible split of the alphabet shows that a simple key very probably did not make the posture blocks; see [Can a simple key make the posture blocks?](#can-a-simple-key-make-the-posture-blocks-27-december-2026)

**28-30 December 2026.** If the Dorabella is a tune Dora knew, typed one symbol per note, it should line up with that tune note for note. **Correction, 30 December 2026: the first results are withdrawn.** The "no match" reported here for *King Olaf* and *From the Bavarian Highlands* came from wrong notes, so both works are still untested; see [Known tunes](#known-tunes-27-30-december-2026).

The full write-up is [Testing the Dorabella Cipher.pdf](Testing%20the%20Dorabella%20Cipher.pdf).

## Why these tests are different

Most proposed Dorabella solutions show a decrypt that looks a bit like English and stop there. With 87 symbols and millions of possible keys, some key will always produce a few words by chance. Every test here therefore asks one question: **does the real cipher do better than scrambled copies of itself, put through exactly the same search?**

Two kinds of scrambled copy are used:

- **Plain shuffles.** The 87 symbols in random order.
- **Pair-preserving shuffles.** A random order that keeps every adjacent symbol pair exactly as in the Dorabella. These keep the writer's habits but carry no language, so beating them is the stronger test.

Each script also runs **planted text**: known text, enciphered the way that test assumes and put through the identical pipeline. That shows what a real message looks like and proves the method can find one. **Power** is the share of planted messages that stand out from the copies. Unless a table says otherwise it is measured at the copies' 95th percentile, which is easier to pass than the test's own line, and with 0 or 2 misread symbols.

Round 2 added four rules:

- **Pre-registration.** Each script's ideas, keys and texts were written into the script before any real run.
- **Bonferroni.** With several families in a script, a result counts only below 0.05 divided by the number of families.
- **Median over seeds.** The real cipher's score is the median over 5 to 9 search seeds, never the luckiest.
- **Random-key comparisons and confirmation runs.** Meaningful numbers (a date, birthdays, scales) must beat random numbers of the same size, and anything near the line gets a fresh, pre-registered confirmation run.

p-values are (1 + copies at least as good) / (copies + 1), so they can never go below 1 / (copies + 1).

## Review, 22-23 December 2026

Most p-values from round 2 on were recalculated from the saved `state.json` files, and they match this README. A separate solver, written from scratch, also puts the main any-key English test at chance (p = 0.07).

**Corrected**

- **"Chance" was worded too strongly.** Power had only been measured with 0 or 2 misread symbols, while about 10 of the 87 are uncertain. Planted *Dracula* passages (60 for each row, each misread symbol turned one step) through the ordinary any-key search:

| Misread symbols | Planted messages above the 95th percentile of the Dorabella's copies |
| --- | --- |
| 0 to 4 | 92-93% |
| 6 | 82% |
| 8 | 70% |
| 10 | 48% |
| 13 | 18% |
| 17 | 3% |

  Messages with 10 misreads also look like the Dorabella does: they beat plain shuffles easily and pair-preserving copies only weakly (median p = 0.13). A habit of the hand would look the same, so this is not evidence of a message.
- **Any-key searches and the reading.** The November audit said tests that search for any key were not affected. That is true of the key, not of the reading. T3, TB, PC, PD, PE, the any-key and transposition families of the date, scales, numbers and notes tests, homophones and circle keys were run with all five disputed symbols at the old reading. The styles, private English, crib and quotation tests had only symbol 32 wrong.
- **Expected passes.** Corrected from about five to about two (see the top of this page).
- **Power at each test's own line.** Most tests barely change. The ones that fall below 80%: homophones H2 52%, H3 55%, HF 48% (reported as 62-78%); three alphabets 2% (10%); line 3 alone 12% and 28% (15% and 32%); any key plus a period-3 shift, PC, 78% (85%). F3B stays at 72%.
- **Symbol 32.** Round 1 did try reading 11 there; round 2 did not.
- **The scoring text.** The round 2 runs started between 1 and 8 October 2026 (`Dorabella_three.py`, `Dorabella_date.py`, `Dorabella_styles.py`, `Dorabella_cribs.py` and the quotation tests) were scored with a different `english.txt` from the one in this repository. Each run was consistent wherever it could be checked, so its p-values stand, but its raw scores cannot be reproduced exactly from the files here. Runs from 9 October on can.

**New scripts.** `Dorabella_nextthree.py` and `Dorabella_tolerant.py` were each written and frozen before touching the cipher. Both runs are finished; results follow.

## Known tunes, 27-30 December 2026

The earlier melody tests asked whether the cipher behaves like folk tunes in general. This one asks something narrower: is it one particular tune that Elgar and Dora both knew? The candidates come from Elgar's own memories and Dora Penny's memoir, *Edward Elgar: Memories of a Variation*: works written or known before 14 July 1897, listed with their page counts in the project's spreadsheet.

**Withdrawn, 30 December 2026: the results for *King Olaf* and *From the Bavarian Highlands*.** This page said that both works were typed by hand and checked, and that nothing matched. That was wrong. The notes were read from scans of the scores by an AI chatbot, and they are not Elgar's. They looked believable and every bar added up, so the bar check passed them. Nobody had compared the notes with the print. When that was done:

| Work | What the comparison showed |
| --- | --- |
| Romance, Op. 1 (not published here before) | In bars 1-38, every bar with notes differs from the printed violin part, except bar 23 |
| *From the Bavarian Highlands*, Op. 27 | Against digital scores of all six songs, only 10-46% of the notes in each set of rows line up in runs of four or more |
| *The Light of Life*, Op. 29 (not published here before) | Spot check: the opening of No. 2 is wrong |
| *King Olaf*, Op. 30 | Spot checks: the openings of No. 1 and No. 13 are wrong; in No. 13 the singing starts while the printed chorus is still silent |

Op. 29 and 30 were only spot-checked, but none of their rows can be relied on. All results for these four works are withdrawn, and the works are untested. The lesson: a check that bars add up says nothing about whether the notes are right.

**How a tune is read now.** The notes come from digital scores (MusicXML files shared by users of MuseScore.com), not from a chatbot or from typing. `Dorabella_mxl2rows.py` turns each file into four rows: notes (A to G with sharps and flats, R for a rest, octave ignored), lengths in ticks (12 to a quarter note), bar numbers and time signatures. The rules, fixed on 30 December 2026 before any digital score was tested:

- **The tune is named in advance.** A list, `melody_parts.csv`, says which part has the tune in each piece, and which part to follow in bars where the first is silent. A part changed after its result has been seen makes that result exploratory.
- **A note tied across a barline is one note,** because the idea under test is one symbol for each note.
- **The print decides.** Before a piece is tested, twelve bars of its tune are compared with a printed score: the first eight that have notes, and four drawn at random from the rest, one from each quarter of it. Any bar the script flags is compared too. The draw depends only on the file name and the bar numbers, so every run gives the same four bars and nobody can choose them. All of them must agree. Only pieces marked as checked go to `Dorabella_tunematch.py`. (The four random bars were added later the same day, before Op. 27 or any other piece was checked under this rule.)
- **Repeats are written out as performed** (added on 1 January 2027, before any digital score was tested), because that is how the music is sung and heard. The first ending is used the first time and the second ending the second. Da Capo and Dal Segno are followed where the score prints the words, without taking the repeats again. The bars row then counts bars as performed, and the report gives the printed bar numbers.
- Grace notes are left out, and transposing instruments are moved to sounding pitch.

Checked against the print so far: the Romance, Op. 1, and all six songs of *From the Bavarian Highlands*, Op. 27 (72 bars compared, no differences found). No digital score has been tested against the cipher yet.

**The melody-only rule.** Each piece is read as one line: the melody, which in a part-song is almost always the soprano. Where the tune passes to another voice, the line follows it. Independent harmony voices, such as an alto or bass with its own line, are not tested. One scene, the end of *Die Walküre*, has two lines: Wotan's voice and the orchestra's tune. A hidden tune would be one Dora could recognise, and nobody hums the alto. The D8 check below also accepts any one-to-one match of directions to note names, so a voice moving in parallel with the melody fits about as well as the melody does.

**The checks.** `Dorabella_tunematch.py` slides the cipher along each line, from every starting note, in its 5 reading orders, and reports the best place:

| Check | What has to line up |
| --- | --- |
| D14 | Same direction where the tune repeats a note, different where it moves |
| S4 | The same with each symbol (direction and loops) against note and length |
| D8 | One fixed note name for each of the 8 directions (the best such match) |
| S24 | One fixed note and length for each of the 24 symbols |

**Two readings.** With rests (each rest uses a symbol) and rests out (only sounded notes use symbols). A planted tune with a rest after every fourth note scores 33% with rests and 87 of 87 with them taken out.

**Pass line.** D8 must get 95% of the overlap right, in either reading, and p must be below 0.0005 against 2,000 pair-preserving copies of the cipher, each read in all 5 orders. Fixed on 29 December 2026, and unchanged since. Planted tunes are found 87 of 87, and with 3 wrong notes 84 of 87.

**A correction to the copies, 29 December 2026.** At first the copies were plain shuffles read forward only, while the real cipher was read in all 5 orders, which made p too low. The pass line above uses the corrected copies. The fault was in the script, not in the notes, so this correction stands.

**Plan and stopping rule, fixed 30 December 2026,** after the first runs on *King Olaf* and the *Bavarian Highlands*, now withdrawn, and before any other piece. The plan and the rule are unchanged, and those works go back on the list:

1. Finish Elgar's own works on the list (*The Light of Life*, *The Black Knight*, *Froissart*, *The Wand of Youth*), from vocal or piano scores where they are shorter. **Amended 30 December 2026,** after a first run on *The Light of Life*, now withdrawn too, and before any other piece: every Elgar work from Op. 1 to Op. 35 that existed before 14 July 1897, not only those Dora's memoir names, since a memoir written in 1937 cannot list everything she and Elgar knew in 1897. Works Elgar destroyed (Op. 8 and 9) are skipped, and works with low opus numbers but later dates are kept only if composed or played before the cipher. The stopping rule in step 3 is unchanged.
2. Then only the passages Dora's memoir names, such as the *Walküre* fire music, not whole operas.
3. Stop after steps 1 and 2 and write the result up, unless some line scores 70% or more on D8 over at least 60 notes AND has p below 0.01 against the pair-preserving copies. The 60-note floor is there because No. 6 of *King Olaf* reached 59% on its 22 notes while its copies averaged 58% and the best copy reached 73%. (The notes in that example were wrong, but it still shows how easily chance fits a line that short.)
4. For any larger work beyond that (*Messiah*, Bach, Gilbert and Sullivan), use existing digital scores, where their licences allow. (Since 30 December 2026 every work is read from digital scores.)

## The Dorabella as a map, 26 December 2026

Read each symbol as a move. It goes the way the symbol opens, one square for each loop, and the page keeps count of how often each square is visited. The idea is Cooper W. Jager's; `Dorabella_map.py` draws it.

![Heat maps of the Dorabella and of an English sentence on the same scale, above a chart of 5,000 English passages.](map_out/dorabella_vs_english_heatmap.png)

| | Steps | Squares visited | Steps back over old ground | Hottest square |
| --- | --- | --- | --- | --- |
| The Dorabella | 170 | 92 | 62 (36%) | 8 visits |
| "We walked by the river..." in the notebook key | 163 | 124 | 29 (18%) | 4 visits |
| 5,000 English passages in the notebook key, average | 168 | 123 | 31 (19%) | 4.3 visits |

- **Only 7 of the 5,000 English passages double back as much as the Dorabella.**
- **This is the half-turn habit made visible, not a new finding.** A half-turn sends the path back the way it came. Copies that keep the Dorabella's neighbouring pairs cover about 101 squares, against 92 for the real cipher (p = 0.11), so there is no clear sign of a drawing beyond the pairs.
- **It is not a decipherment.** No letter or object is visible in the path, whether the three lines are drawn apart or joined. A different key would give English a different map.
- **Exploratory:** drawn after the habit was known, with no pass line.

More pictures: [the three lines](map_out/dorabella_three_lines.png) and [all 87 symbols joined](map_out/dorabella_joined_map.png).

## The hand test (H5), 26 December 2026

Do people turn these symbols round without meaning to? Five volunteers aged 25 to 81, none of whom knew of the Dorabella or the half-turns, each filled in 87 boxes with invented symbols and then enciphered an 87-letter sentence (`Dorabella_handtest.py`; codes in `handtest_in/`, report in `handtest_out/`). The rules were frozen before anyone drew. The line is 0.025 for each test.

| Test | Volunteers | Expected | The Dorabella | p | Verdict |
| --- | --- | --- | --- | --- | --- |
| F: half-turns in free writing, share of pairs that differ | 12.5% (49 of 392) | 14.3% from their own shuffles | 32.9% | 0.86 | No habit |
| M: slips that turn a symbol to face the last one, when copying a message | 1 of 8 wrong directions; rate 0.3% (95% interval 0 to 1.6%) | 1.1 of 8 | needs about 17% | 0.71 | Does not produce the habit |

- **Nobody comes close.** The five shares of half-turns run from 8% to 15%.
- **Copying was very accurate:** 10 wrong symbols in 434 (2.3%), and one volunteer made none.
- **No posture blocks either** (for information). The fewest crossings between two groups of four directions are 25 to 38 for the volunteers, about what their own shuffled symbols give, against 18 for the Dorabella.
- **What it means.** The model with a habit of the hand (ND, AD) needs about one symbol in five or six turned round by accident. Careful copying does not do that, and people inventing symbols do not do it either. That leaves a habit of Elgar's own, a design he liked, or a rule in the cipher.
- **People went their own way in the free part.** Volunteer 1 took one symbol at a time and placed a few of each around the grid, so neighbouring boxes were not drawn one after another and that person's free page cannot show a habit of the hand. Without it, test F rests on four people (39 of 310 pairs, 12.6%, p = 0.84), one short of the minimum set for a verdict. Test M is not affected. One left blanks on purpose, and one drew at loose angles. Leaving out any one volunteer gives 11.8% to 13.7% (p from 0.62 to 0.93), and using the exact angles instead of eight directions gives the same answer (p = 0.69). These checks were made afterwards.
- **Limits.** Five people, drawing in printed boxes with a chart in front of them. Elgar wrote freely and may have known his symbols by heart. A habit that needs flowing writing could be missed.
- **How it was read.** All boxes were cut out, shuffled across people and pages, and read by Claude without the position, person or letter. A computer fit of ideal shapes is the second reading (`v01b.txt` to `v05b.txt`); it agrees on 79% to 95% of each page and gives the same result for free writing (p = 0.73). Eleven boxes were left empty. An earlier trial on blank paper by a sixth person was set aside before scoring.

## The wheel, 26 December 2026

Thirteen of the 27 half-turns join two symbols with the same number of loops. Is each one a tumbler of a lock, a signal to turn the wheel that matches letters to symbols? The idea is Cooper W. Jager's; the test is `Dorabella_wheel.py`, with its rules public before the run and its report in `wheel_out/`. The 24 symbols stand round a ring in the order of Elgar's notebook. A signal moves the ring by one, two or three steps to match its loops, or by one step every time. A step is one letter or 45 degrees. The ring turns the same way each time, or one way for pairs that open towards each other and the other way for pairs that open apart. The line is p < 0.0125 against 1,000 pair-preserving copies that have 13 signals each.

| Test | Letters | p | Power (0 misread, 2 misread) | Verdict |
| --- | --- | --- | --- | --- |
| WB: any key, both symbols of a pair are signal | 61 | 0.56 | 92%, 55% | No sign |
| WS: any key, only the second symbol is signal | 74 | 0.14 | 100%, 78% | No sign |
| WL: any key, every symbol is also a letter | 87 | 0.39 | 100%, 95% | No sign |
| WN: Elgar's notebook key, all three ways of counting | 61, 74 or 87 | 0.089 | 100%, 100% | No sign |

- **None reads as English.**
- **What this speaks against:** an English message read forwards, on a wheel in notebook order, turned by the same-loop half-turns in any of these ways. Correctly read, it would have been found 92% of the time or more. WB is the weakest case: with two misread symbols it would be found only about half the time.
- **What it leaves open:** signals from all 27 half-turns, an A to Z ring sliding against jumbled symbols, and other reading orders.
- **Known before the run:** a wheel of this kind accounts for the 13 same-loop half-turns and not for the other 14. Planted WB and WS messages show about 7 of those, and 14 or more in about 1 in 100.

### The wheel, version 2: all the half-turns

`Dorabella_wheel2.py`, report in `wheel2_out/`. Every half-turn is a signal, whatever its loops. Two disks: a ring in notebook order (as above), and an A to Z ring sliding against jumbled symbols. Each also has a shift key, where the wheel jumps and then jumps back. The line is p < 0.00625.

| Test | Letters | p | Power (0 misread, 2 misread) | Verdict |
| --- | --- | --- | --- | --- |
| RS: notebook ring, second symbol is signal | 64 | 0.087 | 92%, 28% | No sign |
| RL: notebook ring, every symbol is a letter | 87 | 0.35 | 100%, 57% | No sign |
| DS: A to Z ring, second symbol is signal | 64 | 0.049 | 72%, 10% | Inconclusive |
| DL: A to Z ring, every symbol is a letter | 87 | 0.39 | 98%, 35% | No sign |
| ES: A to Z ring, 13 same-loop pairs, second symbol is signal | 74 | 0.84 | 82%, 62% | No sign |
| EL: A to Z ring, 13 same-loop pairs, every symbol is a letter | 87 | 0.74 | 95%, 78% | No sign |
| TL: two unrelated alphabets, changed at every half-turn | 87 | 0.39 | 75%, 30% | No sign |
| WN: Elgar's notebook key | 64 or 87 | 0.62 | 100%, 100% | No sign |

None reads as English. RS and DS are the only versions that could produce about 27 half-turns.

### Half-turned symbols as decoys

`Dorabella_decoy.py`, report in `decoy_out/`. It takes the turned symbols out and reads the rest with one letter for each symbol and no wheel. It was written because DS came out low, so it is a follow-up. The line is p < 0.01.

| Test | Letters | p | Power (0 misread, 2 misread) | Verdict |
| --- | --- | --- | --- | --- |
| A: second symbol of each separate pair is a decoy | 64 | 0.34 | 98%, 94% | No sign |
| B: as A, the 13 same-loop pairs only | 74 | 0.70 | 100%, 100% | No sign |
| C: every symbol that half-turns the one before | 60 | 0.18 | 100%, 76% | No sign |
| F: first symbol of each separate pair is a decoy | 64 | 0.97 | 100%, 96% | No sign |
| N: Elgar's notebook key, all four ways | 60 to 74 | 0.63 | 100%, 100% | No sign |

**What did the wheel add?** On the same 1,000 copies, turning the A to Z ring improved the cipher's score no more than it improves a scrambled copy's (p = 0.12, line 0.025), and the same goes for the notebook ring (p = 0.19). On planted messages the first check found 93% (73% with two misread symbols), so the p of 0.049 for DS is very probably chance.

## Can a simple key make the posture blocks? 27 December 2026

The Dorabella changes between the two groups of directions 18 times in 86 steps, with 26 symbols in the smaller group. All 1,024 readings of the uncertain symbols give the same 18. Each group holds 12 symbols, so in a cipher with one letter for each symbol every key splits the alphabet into two halves of 12. `Dorabella_bestsplit.py` tries all 1,352,078 splits; its report is in `bestsplit_out/`. A passage of 87 letters matches if it changes half 18 times or fewer with 26 letters or more in the smaller half.

| Language | Passages that match with the key made for that very passage | Best single key for the language |
| --- | --- | --- |
| English | 1.7% | 0.03% |
| German | 3.5% | 0.01% |
| French | 0.5% | 0.01% |
| Italian | 0.9% | 0.02% |
| Latin | 1.5% | 0.06% |

- **Verdict by the rule set before the run:** very unlikely for English, German and Latin (1% to 5%); ruled out for French and Italian (under 1%).
- **By luck:** with random keys, and allowing any of the 35 ways to divide eight directions into two fours, 3 of 200,000 English passages match. In Elgar's notebook key none of 200,000 does.
- **What it means:** one letter for each symbol, on ordinary English, does not explain the blocks. This needs no guess about the key and does not depend on the uncertain symbols. It says nothing about changing alphabets, several symbols for a letter, decoys, or a habit of the hand laid on top.

## Results, 25 December 2026: the consensus reruns

`Dorabella_tolerant.py` repeated 27 families that search for a key, this time on the consensus reading of the symbols (or, for S1-S5, E1-E3, CA and CB, with symbol 32 reopened). The line is 0.05 / 54 = 0.00093. **None passes.** A family stopped once 10 copies had done as well as the Dorabella, with at least 100 copies run.

| Family | p before | p now | Power (95th percentile, 0 to 6 misreads) | Verdict |
| --- | --- | --- | --- | --- |
| CK: Circle-and-cross keys | 0.35 | 0.76 | 100% | Chance |
| PE: Three alphabets in turn | 0.87 | 0.72 | 8% | Inconclusive: low power |
| H2: Up to 2 symbols a letter | 0.37 | 0.40 | 45% | Inconclusive: low power |
| H3: Up to 3 symbols a letter | 0.63 | 0.77 | 68% | Chance |
| HF: Homophones for common letters | 0.30 | 0.65 | 45% | Inconclusive: low power |
| ST: Scales as a transposition, any key | 0.72 | 0.41 | 98% | Chance |
| NT: Birthdays, ages: transposition, any key | 0.12 | 0.15 | 88% | Chance |
| DT: Date as a transposition, any key | 0.77 | 0.68 | 95% | Chance |
| OT: Note names: transposition, any key | 0.41 | 0.61 | 98% | Chance |
| S1: Vowels dropped | 0.88 | 0.68 | 92% | Chance |
| S2: Words backwards | 0.26 | 0.12 | 88% | Chance |
| S3: Phonetic spelling | 0.62 | 0.39 | 100% | Chance |
| S4: First letters of words | 0.66 | 0.57 | 80% | Chance |
| S5: Pig Latin | 0.33 | 0.29 | 100% | Chance |
| E1: No AND | 0.26 | 0.33 | 90% | Chance |
| E2: Elgar's shorthand | 0.36 | 0.51 | 85% | Chance |
| E3: Elgar's own voice | 0.30 | 0.088 | 92% | Chance |
| OA: Note names: shifts or turns, any key | 0.91 | 0.66 | 100% | Chance |
| SA: Scales as shifts or turns, any key | 0.86 | 0.77 | 90% | Chance |
| NA: Birthdays, ages: shifts or turns, any key | 0.048 | 0.23 | 85% | Chance |
| DA: Date as shifts or turns, any key | 0.38 | 0.61 | 70% | Chance |
| T3: Transposition, any key | 0.35 | 0.089 | 95% | Chance |
| PD: Any key plus period-3 symbol turns | 0.64 | 0.32 | 95% | Chance |
| PC: Any key plus period-3 letter shift | 0.41 | 0.0068 | 85% | Chance |
| TB: Transposition variants, any key | 0.84 | 0.81 | 100% | Chance |
| CA: Cribs, first list | 0.37 | 0.15 | 80% | Chance |
| CB: Cribs, religious words and places | 0.009 | 0.12 | 85% | Chance |

- **PC, p = 0.0068, is the lowest and is a miss.** Among 27 tests, one p-value this low turns up by chance about 17% of the time. The decrypt does not read ("FORT UND YOU ... LIE NO KEN PUTS ..."). An exploratory check afterwards found that the score needed some luck: the search reaches it in 16 of 40 tries, and about a quarter of the copies match a typical try.
- **CB did not try the crib WELLS.** *Corrected 26 December: this note first said that WELLS had gone.* Opening symbol 32 gives the copies more freedom, and nine cribs, WELLS among them, then fit too often to be allowed by the October rule (229 cribs instead of 238). So CB's 0.12 says nothing about WELLS; see [below](#the-crib-check-repeated-25-december-2026).
- **Birthdays (NA), p = 0.048 before, is now 0.23.**
- Only one of the 27 is below 0.05, about what chance gives.
- The homophone families (H2, H3, HF) are best read as untestable at this length.

The last families were finished with `Dorabella_tolerant2.py`, a compiled version that draws the same random numbers and gives the same scores; it repeated the first 56 PC copies exactly before taking over.

### The crib check repeated, 25 December 2026

`Dorabella_cribcheck2.py` asks again what a crib is worth: the score with a crib minus the score without one, on 1,000 pair-preserving copies. The line is 0.025 for D1 and DE. O1 and OE are for information.

| Test | Model | Symbol 32 | p | October | Power at the line | Best crib | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| D1 | Dracula | 18 or 11 | 0.35 | 0.034 | 52% | POWELL | No sign |
| DE | Elgar's letters | 18 or 11 | 0.023 | 0.002 | 50% | THREE | Past its line, does not read: an oddity, not a solution |
| O1 | Dracula | 18 | 0.11 | | 55% | WELLS | Information |
| OE | Elgar's letters | 18 | 0.016 | | 52% | WELLS | Information |

- **DE is a narrow pass that rests on search luck.** The best decrypt ("...HAT MON ... RAT BY TRAY ... THREE ...") does not read, so by the rule written beforehand it is a statistical oddity. Three of the five no-crib searches of the cipher stuck near -10.79 while two reached -10.67 and -10.63. Averaged over single searches p is 0.09. The best crib, THREE, is also the best crib in 462 of the 1,000 copies.
- **WELLS could not be tried in D1 or DE**, for the reason given above. That was a gap in the design, noticed only from the result.
- **WELLS with symbol 32 read as 11** (exploratory, 26 December, Dracula English, all 238 October cribs, 153 copies): WELLS is again the best crib in all five searches. Its score beats all but 1 of the 153 copies (p = 0.013), so the October score does not depend on symbol 32. The worth of the crib is ordinary (p = 0.18), and the decrypt does not read ("AMNOBO WELLS EE FEW HEMB..."). The cause found in October still stands: symbols 15-23 of line 1 have a rare pattern that falls into English as WELLSEEME.

## Results, 23 December 2026

| Idea tested | Script | p vs pair-preserving copies | Line | Power at the line | Verdict |
| --- | --- | --- | --- | --- | --- |
| W1: every half-turn is a word end | `Dorabella_nextthree.py` | 0.22 | 0.00625 | 95% | No sign; 27 breaks are also too many for English (p = 0.03) |
| W2: word ends are half-turns, some half-turns are accidents | `Dorabella_nextthree.py` | 0.25 | 0.00625 | 40% | Inconclusive |
| K1: any key with TH, AN, ER, RE, ES, IT on opposite shapes | `Dorabella_nextthree.py` | 0.58 | 0.00625 | 100% | No sign |
| K2: any key that gives English 22 or more half-turns | `Dorabella_nextthree.py` | 0.57 | 0.00625 | 88% | No sign; search sometimes stuck (seeds -12.1 to -15.6) |
| ND: notebook key, the hand turns a symbol's direction to face the last one | `Dorabella_nextthree.py` | 0.20 | 0.00625 | 100% | No sign |
| NS: notebook key, the hand redraws the last shape turned round | `Dorabella_nextthree.py` | 0.052 | 0.00625 | 100% | No sign |
| AD: as ND, any key | `Dorabella_nextthree.py` | 0.38 | 0.00625 | 52% | Weak miss |
| AS: as NS, any key | `Dorabella_nextthree.py` | 0.91 | 0.00625 | 65% | Weak miss |
| EN: notebook key, any symbol may be one step out | `Dorabella_tolerant.py` | 0.99 | 0.0125 | 100% | **Ruled out** |
| ES: 4,096 spoke-walk keys, any symbol may be one step out | `Dorabella_tolerant.py` | 0.81 | 0.0125 | 100% | **Ruled out** |

**The error-tolerant test (EN, ES).** The key is fixed and any symbol may be moved one step (45 degrees) at a price. The Dorabella scores -13.79 with the notebook key and -11.98 with the best spoke key. All 240 planted *Dracula* passages, with 0 to 25 misdrawn symbols, scored past the line. A check afterwards went to 35 misdrawn symbols out of 87: every planted message (60 for EN, 16 for ES at each level) beat all of its own scrambled copies, and none scored as low as the Dorabella. This covers English letter by letter with direction slips of one step. It does not cover other spelling, other languages or wrong loop counts.

An earlier version of this page gave ES a power of 96% with 5 misdrawn symbols falling to 43% with 20. That was measured against pooled copies of messages written in the same keys, which score unusually high, and was too low.

**Does a habit of the hand explain the cipher?** Partly. Enciphered English in which the hand turns about one symbol in five to face the one before it (habit D, 17% with the notebook key, 21% with random keys) gives 27 half-turns and matches 14 other statistics chosen in advance (p = 0.25 and 0.28). Redrawing the whole last shape (habit S) fits worse: it predicts about 20 same-loop half-turns, not 13 (p = 0.098 and 0.049 overall, line 0.0125).

**But neither explains the second habit.** Split the eight directions into up, up-left, down and down-right against the other four. The Dorabella crosses between the groups 18 times in 86 pairs. Simulated messages with habit D or S and exactly 27 half-turns cross about 32 to 34 times (p = 0.0002 to 0.0005), and allowing the best of all 35 possible splits leaves p = 0.0003 to 0.0011. This was checked after the habit had been reported by others, so it is exploratory here. A full model of the hand needs both habits.

**Independent replication ([issue 1](https://github.com/cjager13/Dorabella-cipher-tests/issues/1)).** Frostbyrne's [Short Cipher Ledger](https://github.com/Frostbyrne/short-cipher-ledger) (December 2026) reruns the main tests with separate code. Its consensus transcription is the same as this one on all 87 symbols. Figures below are that project's; apart from the posture blocks they have not been rerun here.

- The half-turn habit replicates.
- Simple substitution of clean English, French, German, Italian, Spanish or Latin is excluded. For English this does not survive misspelling: power is 83% with 5% of letters wrong and 48% with 10%, in line with the misread table above.
- A letter carried by the *turn* from one symbol to the next is excluded in English, German and Latin. That idea had not been tested here.
- Keys that rotate the symbols with a repeating pattern are excluded at periods 2 and 3, and not from period 5 up. The any-key shift tests here (PC, PD) cover period 3 only.
- Homophonic ciphers cannot be tested by this kind of search. Power here is about 50% at the line, so the homophone results on this page should be read as untestable, not as evidence against.
- Seven transcriptions compared there disagree, or have a gap, at nine symbols treated as certain here: 13, 22, 26, 29, 38, 51, 56, 57 and 69.

**Two kinds of p-value.** The p-values on this page ask whether the Dorabella beats scrambled copies of itself. The Ledger also reports how often a real message scores as badly as the Dorabella does, which is the direct measure of whether an idea is excluded. The power columns here give a rough guide to that; later scripts will report both.

## Results, December 2026

Families were written into each script before it ran on the cipher. All use the consensus reading. The keyword and flag runs were made twice, on two machines, with matching results.

| Idea tested | Script | p vs pair-preserving copies | Line | Power | Verdict |
| --- | --- | --- | --- | --- | --- |
| K1: keyword alphabets laid onto the eight directions, 106 keywords | `Dorabella_keywords.py` | 0.38 | 0.0167 | 100% | Chance |
| K2: notebook key, each symbol turned by the next keyword letter | `Dorabella_keywords.py` | 0.87 | 0.0167 | 100% | Chance |
| K3: Vigenere, Beaufort and variant Beaufort, then the notebook key | `Dorabella_keywords.py` | 0.34 | 0.0167 | 100% | Chance |
| F1: letter triples laid out by the Union Flag, cross arms and diagonals, 16 alphabets | `Dorabella_flag.py` | 0.86 | 0.01 | 100% | Chance |
| F2A, F2B: loop counts run through a red-white-blue-white cycle (notebook key; any key) | `Dorabella_flag.py` | 0.33, 0.86 | 0.01 | 100%, 100% | Chance |
| F3A, F3B: each colour turns or mirrors its symbols (notebook key; any key) | `Dorabella_flag.py` | 0.12, 0.11 | 0.01 | 100%, 72% | Chance |
| The 18 glyphs on Elgar's 1886 Liszt programme spell 18 notes of *Les Preludes*, bars 201-204 | `Dorabella_liszt.py` | 0.16 (vs reordered glyphs) | 0.01 | - | Fails: 9 of 18 glyphs out of place |

**Keywords.** The list covers Elgar's circle, all fourteen Enigma Variations, Nimrod, Jaeger and Hunter, Beethoven and the Pathetique, Mozart, and every single letter. The cipher is dated 14 July 1897. Jaeger met Elgar later that year and the Variations date from October 1898, so many of these words come after the cipher; they were included for completeness.

**What the half-turns say about cipher types.** The number of half-turns English would show in 86 neighbouring pairs:

| Cipher | Half-turns |
| --- | --- |
| Elgar's notebook key | 15 |
| Best of the keyword alphabets tested | 16 |
| An alphabet built to maximise them | 25 |
| Keyword turning, Vigenere, Beaufort | about 11 (range 10-15) |
| Transposition | about 12 |
| **The Dorabella** | **27** |

None of these explains the 27 on its own. That does not rule them out if the hand added half-turns on top of a message.

**The Liszt fragment (exploratory).** Elgar's margin note of 1886 uses the same kind of symbols. In a poor scan it holds 0 or 1 half-turns in 17 neighbouring pairs, where the Dorabella's rate would give about 5 (chance of 0 or 1: about 1.5%). This was noticed after looking, on one small sample with uncertain readings, and the second reading was not blind. It leans against the half-turns being simply how Elgar drew these symbols. A sharper scan would settle it.

## Results, round 3 (18-23 November 2026)

Every script uses the consensus reading or chooses the uncertain symbols inside the search, and Elgar's notebook key where a fixed key is needed. Each script's families were pre-registered in the script before any real run, with a Bonferroni line within the script.

| Idea tested | Script | p vs pair-preserving copies | Line | Power | Verdict |
| --- | --- | --- | --- | --- | --- |
| H4: the turn profile of neighbouring symbols (0, 45, 90, 135, 180 degrees) against English through the notebook key | `Dorabella_halfturn.py` | 0.0028 (vs 200,000 English passages) | 0.0167 | - | **Past the line: 27 half-turns (English 15), 11 quarter-turns (English 20)** |
| H1A: notebook key, every second symbol turned or mirrored (2,304 settings) | `Dorabella_halfturn.py` | 0.0018 | 0.0167 | 100% | Past the line, but unreadable; not a cipher rule (see below) |
| H1B: any key, every second symbol turned or mirrored | `Dorabella_halfturn.py` | 0.27 | 0.0167 | 90% | Chance; the search prefers no turning |
| H2: a half-turned neighbour means the same letter again (doubled letters) | `Dorabella_twins.py` | 0.19 | 0.025 | 100% | Chance |
| H3: a shape and its half-turn may share a letter (up to 6 pairs) | `Dorabella_twins.py` | 0.53 | 0.025 | 88% | Chance |
| H7: direction = melodic move (same, up or down 1-3 steps, leap); no search, any assignment, any key (IS, IP, IK) | `Dorabella_melody2.py` | 0.54, 0.20, 0.49 | 0.0167 | 100% | Chance |
| G1: word gaps in line 3 alone (any key; symbol 38 fixed as the gap) and in lines 1-2 (G1A, G1B, G1C) | `Dorabella_line3.py` | 0.077, 0.098, 0.14 | 0.0167 | 15%, 32%, 100% | Chance; line 3 alone is too short to decide |
| M1: the tune tests against about 4,200 Irish and Scottish tunes (BS, BP, BK) | `Dorabella_melody3.py` | 0.082, 0.093, 0.70 | 0.0167 | 100% | Chance |
| M2: loops as octave instead of length (OS, OP, OK) | `Dorabella_melody3.py` | 0.32, 0.16, 0.67 | 0.0167 | 100% | Chance |
| G2: one symbol as the word gap, in French, German, Italian, Latin and Elgar's own voice (WF, WD, WI, WL, WE) | `Dorabella_spaces2.py` | 0.15, 0.47, 0.40, 0.29, 0.068 | 0.005 | 100% | Chance |
| T1: French, German, Italian, Latin, Church Latin with symbol 32 reopened (TF, TD, TI, TL, TC) | `Dorabella_spaces2.py` | 0.21, 0.66, 0.16, 0.046, 0.12 | 0.005 | 95-100% | Chance |
| D1: the dot in line 3 is "&" (AND inserted), a break, or the end of the message (D1A, D1B, D1C) | `Dorabella_dot.py` | 0.25, 0.096, 0.44 | 0.0167 | 98%, 95%, 85% | Chance |

**The half-turn habit (H4).** Of the 86 neighbouring pairs, 27 are the same shape turned half round and only 11 are quarter-turns; English through the notebook key gives about 15 and 20. Across all 1,024 readings of the uncertain symbols p stays between 0.0008 and 0.012. This is a firm property of the cipher, but it is a property of the drawing, not a decryption.

**Could the cipher rule make it?** Four ideas were tested and all failed:

- **Doubled letters (H2).** Hauer et al. suggested a half-turn marks a doubled letter. That would need about 13 doubled letters in 87, against about 3 in English, and the search finds nothing (p = 0.19).
- **Shape homophones (H3).** A letter written as either a shape or its half-turn, chosen for looks: p = 0.53.
- **Every second symbol turned (H1).** With the notebook key, one setting beats the copies (p = 0.0018), but the decrypt does not read ("...DAT FE CHAD ... TAR SUN ... AIR NI NOU..."), the same setting is one of the two the copies most often pick, and a diagnostic run afterwards showed it is not a consistent cipher rule. With any key (H1B) the search prefers no turning at all (p = 0.27).
- **Melodic moves (H7).** If direction were a step of a tune, opposite directions would be up-then-down. Folk tunes do that in 16.5% of neighbouring moves; the Dorabella has 31%, and the tune tests are at chance.

What is left is mainly the hand: a writer who likes to follow a shape with the same shape turned round. Testing that needs drawings by volunteers (H5) or Elgar's other ciphers (H6); see Open threads.

**Latin again, p = 0.046 (T1).** Reopening symbol 32 left the Latin near miss where it was (0.049 twice in round 2). It is stable but weak: it misses the line by a factor of ten, about five results near 0.05 are expected among 100 families, and the decrypt does not read: "IO SIT ESDI SEU NTA RES ... REM OLLO QUE N TAM ... AQUAM...".

**Word gaps.** The English word-gap pass of the audit (p = 0.005) belongs to line 3, where symbol 38 recurs. Lines 1-2 alone have no word gaps (G1C, p = 0.14 at full power); line 3 alone is too short to test (power 15-32%). In other languages the word-gap model is at chance, and in Elgar's own voice it finds the same unreadable line 3 fragment ("ALIT HONED ABOAD ON D", p = 0.068).

**The dot.** The cipher has one dot, in line 3 between written positions 65 and 66. Read as "&" (Elgar wrote "&" for "and" about nine times in ten), as a break, or as the end of the message, it gives nothing (all p > 0.09 at 85-98% power). The two dots in the date below are ordinary punctuation.

**Melody is closed.** Twelve families over three scripts: scale steps or melodic moves, length or octave, German or Irish and Scottish tunes, fixed or any key. All are at chance.

**One pattern across round 3.** Plain shuffles are often beaten (p 0.003-0.01) while pair-preserving copies are not. That is the half-turn and pair habit again, which pair-preserving copies keep exactly; it is why they are the main comparison. The same fragments ("SEEM ET HER", "DEE DAY", "LAW", "ILL ING") turn up in the best decrypts of unrelated tests: the search keeps finding the same accidental pattern in the reversed readings.

## Audit, November 2026

### What was wrong

- **"Elgar's key" was not Elgar's key.** Rounds 1 and 2 took the key from the decrypt BLTACEIARWUNISNF... printed on Cipher Mysteries. That comes from a tidy pigpen-style reconstruction (ABC DEF GHI JKL on one cross, MNO PQR STU WXY on the other, some groups running backwards). Elgar's notebook, and the key table on `Dorabella_cipher.jpg`, write the alphabet straight round the eight directions: ABC opening right, DEF down-right, GHI down, KLM down-left, NOP left, QRS up-left, TUW up, XYZ up-right, 1 loop = first letter. That key gives the widely printed reading BPECAHTCKYFRQDRIRR... (reproduced here at 85 of 87 symbols). Every fixed-key test was affected: TE, PA, PB, the DE family of the date, scales, numbers and notes tests, tick-shift, and the main comparison of the "is it language?" test. Tests that search for ANY key were not affected by the wrong key (though several used the old reading of five symbols; see the December review), and the sets-of-three key spaces (`Dorabella_allkeys.py`, cribs C2) already contained the notebook layout.
- **Symbol 32.** It was fixed as code 18 on 1 October 2026; every published reading, including the five-transcription consensus of Hauer et al. (2025), has code 11 (one loop, opening up), and no round 2 search ever tried 11 there (round 1 tried both). The reruns use the consensus reading (symbols 23, 32, 34, 85, 86 read 14, 11, 12, 14, 12); the word-gap test treats 32 as uncertain.
- **The "is it language?" test missed the known oddity.** Its mirror features did not count neighbours that are the same shape turned half round, the excess Hauer et al. (2021) and Massey reported, and its main comparison used the wrong key.
- **Never tested:** one symbol as the gap between words, and the cipher read directly as a tune.
- **Checked and sound:** the pair-preserving shuffle, p-values, seeds, controls, and the privacy of the letters (no letters state file is in the repository). A calibration run showed planted English beats all of its own pair-preserving copies (10 of 10).

### Results

| Idea tested | Script | p vs pair-preserving copies | Power | Verdict |
| --- | --- | --- | --- | --- |
| Notebook key through every transposition, + period-3 letter shift, + period-3 symbol turns (TE, PA, PB) | `Dorabella_notebook.py three` | 0.82, 0.41, 0.29 | 100% | Chance |
| Notebook key + the date, scales, birthdays/ages/line lengths, note names (DE family of each) | `Dorabella_notebook.py date` / `scales` / `numbers` / `notes` | 0.94, 0.27, 0.50, 0.78 | 100% | Chance; random numbers do as well |
| Ticks as shifts on the notebook layout (512 keys) | `Dorabella_notebook.py tickshift` | 0.93 | 100% | Chance |
| Every walk of the alphabet round the eight directions (4,096 keys; the notebook key is one) | `Dorabella_notebook.py spokes` | 0.39 | 100% | Chance |
| Is it language? F1-F9 against English through the notebook key (P1) | `Dorabella_language2.py` | 0.033 (line 0.0167) | - | Not past the line |
| Half-turn pairs, same loops (P2) / any loops (P3), against English through the notebook key | `Dorabella_language2.py` | 0.0064 / 0.0014 (vs any key: 0.001 / 0.0002) | - | **Real habit, replicates Hauer et al. 2021** |
| The cipher as a tune: scale round the circle; any note assignment; any key (MS, MP, MK) | `Dorabella_melody.py` | 0.41, 0.19, 0.64 | 95-100% | Chance |
| One symbol is the gap between words (WS) | `Dorabella_spaces.py` | 0.005 (line 0.05) | 100% | Passes, but unreadable: one symbol in line 3 |
| Ordinary English with symbol 32 reopened (EN, reference) | `Dorabella_spaces.py` | 0.29 | 95% | Chance, as before |

Fixed-key reruns use the consensus reading; any-key searches choose the uncertain symbols inside the search.

**The word-gap pass.** The search chose symbol 38 (three loops, opening up-left) as the gap. It ends line 1 and line 2, and in line 3 it recurs every few symbols, cutting that line into "words" of 1, 2, 5, 5, 4 and 5 letters, a very English rhythm that pair-preserving copies rarely have. But lines 1 and 2 have no 38 inside them, so they would be single 28- and 30-letter words, and the decrypt does not read: "...SAUCUTELLNEEMETHESCRIPNFIDLY SURRUTH ONESEPHANDEEDIGRIPN... ALIT HONED ABOAD ON D". By the rule written into the script before the run, it is a statistical oddity, not a solution. The 38s were looked at after the run, so that explanation is exploratory.

**Half-turn pairs.** 13 neighbouring pairs have the same loop count and face opposite ways (27 face opposite ways whatever their loops), against 5.8 and 15.3 on average for English through the notebook key. These features were counted during the audit, before the script was written, so this is a replication of the published result rather than a new discovery. It is a habit of the hand or a rule of the cipher that no test here models; it is not a decryption.

## Results, round 2 (1-11 October 2026)

Rows marked * used the wrong base key ("Elgar's key" was the Cipher Mysteries reconstruction, not the notebook key); they were rerun in the audit above. The key-based verdicts stayed at chance; the "is it language?" verdict changed (see the audit).

| Idea tested | Script | p vs pair-preserving copies | Power | Verdict |
| --- | --- | --- | --- | --- |
| Transpositions built on 3, then any key (T3, TB) | `Dorabella_three.py` | 0.35, 0.84 | 98% | Chance |
| Elgar's key through transpositions or period-3 shifts and turns (TE, PA, PB) * | `Dorabella_three.py` | 0.99, 0.46, 0.47 | 100% | Chance |
| Any key plus a period-3 shift or symbol turn (PC, PD) | `Dorabella_three.py` | 0.41, 0.64 | 85% | Chance |
| Three alphabets used in turn (PE) | `Dorabella_three.py` | 0.87 | 10% | Inconclusive: too much freedom |
| Loop counts alone, read in threes: repeats, counting keys, any key (L1, L2, L3) | `Dorabella_looptrits.py` | 0.048, 0.26, 0.31 | 83%, 100%, 48% | Chance; any-key test low power |
| Is it language? Nine visual habits vs English through Elgar's key (no search) * | `Dorabella_language.py` | 0.18 vs English; 0.0002 vs random symbols | - | Looks like enciphered English, not random |
| 63 cribs (greetings, names, places), any key | `Dorabella_cribs.py` | 0.37 | 98% | Chance |
| Cribs with sets-of-three or loop-group keys | `Dorabella_cribs.py` | 1.00, 1.00 | 97-100% | Chance |
| 238 more cribs: God, Jesus, prayers, churches, homes and streets (C1, C2, C3) | `Dorabella_morecribs.py` | 0.009, 0.77, 1.00 | 95-100% | C1 passes the line; decrypt unreadable |
| Crib check: what the crib adds over no crib, Dracula English and Elgar's voice (D1, DE) | `Dorabella_cribcheck.py` | 0.034, 0.002 | 72%, 60% | DE passes; traced to one symbol cluster, decrypt unreadable |
| Quotation from words Elgar set (18 songs and cantatas) | `Dorabella_quotes.py` | 0.75 | 98% | Chance |
| Quotation from Elgar's own letters to 1897 | `Dorabella_quotes.py` | 0.48 | 97% | Chance |
| Quotation from the Psalms: Coverdale, King James, Douay | `Dorabella_quotes.py` | 0.50, 0.47, 0.51 | 95-100% | Chance |
| Quotation from the 1662 Prayer Book, full KJV, full Douay | `Dorabella_quotes.py` | 0.19, 0.66, 0.58 | 95-100% | Chance |
| Quotation from the texts appointed for 14 July 1897 | `Dorabella_quotes.py` | 0.73 | 95% | Chance |
| Playful spellings: no vowels, backwards, phonetic, initials, pig Latin | `Dorabella_styles.py` | 0.26-0.88 | 92-100% | Chance |
| Elgar's private English: no AND, his abbreviations, his own letters | `Dorabella_elgarstyle.py` | 0.26-0.36 | 99-100% | Chance |
| The date, July 14 97, as the key (Elgar's key; any key; transposition) * | `Dorabella_date.py` | 0.15, 0.38, 0.77 | 88-100% | Chance |
| French, German, Italian, Latin | `Dorabella_languages.py` | 0.14, 0.53, 0.075, 0.049 | 98-100% | Chance |
| Latin confirmation (Church Latin, pre-registered) | `Dorabella_languages.py --confirm-latin` | 0.049 | 100% | Not confirmed: decrypt unreadable |
| Musical scales as numbers * | `Dorabella_scales.py --set scales` | 0.41, 0.86, 0.72 | 90-100% | Chance |
| Birthdays, ages, line lengths 29-31-27 * | `Dorabella_scales.py --set numbers` | 0.63, 0.048, 0.12 | 90-100% | Chance: random numbers do as well |
| Note names CDEFGAB as the key * | `Dorabella_scales.py --set notes` | 0.66, 0.91, 0.41 | 95-100% | Chance |
| Every circle-and-cross key (589,824; does not include the notebook's walk-round layout, tested in the audit) | `Dorabella_circlekeys.py` | 0.35 | 100% | Chance |
| Ticks as shifts: Elgar's key with each group moved up or down by 1 or by the loop count (1,024 keys) * | `Dorabella_tickshift.py` | 0.10 | 100% | Chance |
| Homophones: several symbols for one letter | `Dorabella_homophones.py` | 0.37, 0.63, 0.30 | 62-78% | No evidence; low power |

Where a row gives several p-values, they are the row's families in the order named. The "is it language?" row is not a key search: it asks whether the cipher's visual habits (loop changes, turns, mirror pairs, doubled symbols, repeats) look like real English put through Elgar's key. They do (p = 0.18 against 200,000 English passages), and they clearly differ from random symbols. So the cipher is consistent with an enciphered message; what no test found is the key or text that makes it one. *(Audit: with Elgar's notebook key this test gives p = 0.033, and the half-turn pairs it never measured are far too many for enciphered English; see the audit.)*

**The near-misses and the one pass, and why none counts.**

- **Crib WELLS, p = 0.009, then 0.002 in the crib check.** The second crib list (238 eligible cribs) passed its line (0.0167) with WELLS: "...DORA F FAT HOUSE ... DEE DIG FIN SHE NORWAY A WELLS EE MET HER...". The follow-up `Dorabella_cribcheck.py` ran the same search with no crib on the same 1,000 copies. Without a crib the real cipher has no edge (p = 0.13); the crib simply costs it almost nothing (0.05 against 0.36 for copies). With Elgar's own voice as the scoring model that gap passes (p = 0.002, line 0.025), but the decrypt still does not read, and planted messages come back about 97% right. The cause, found by looking afterwards: line 1, symbols 15-23, has the pattern a b a a c d d a e (one symbol four times, two doubled pairs), which read backwards falls into English as WELLSEEME or EDDSEEME. Only 1 of the 1,000 pair-preserving copies has that pattern. Any search is drawn to "...SEE ME..." there, and WELLS fits it for free.
- **Latin, p = 0.049 twice.** The confirmation rule was written into the script first: confirmed only if p < 0.05 *and* the decrypt reads as Latin. The decrypt ("AORAUIC FACIS QUETICHQCTI QUI TIMOLLORSI QUEM ... ENIM ... DAT") does not read, while planted Latin came back 95-99% right.
- **Birthdays with any key, p = 0.048.** It misses the corrected line (0.0167), and random numbers of the same size did as well (p = 0.35).
- **Loop-count repeats, p = 0.048.** The 29 loop-count triples repeat a little more than copies' do (232 appears five times), but this misses the line (0.0167), and no counting key turns them into text (p = 0.26, power 100%).
- **MY DEAR DORA, p = 0.0047.** DEAR DORA fits the start of line 3 read backwards, but it was noticed by looking, so it was reported as exploratory from the start. The text completed around it does not read.
- **Homophones and three alphabets** are the two tests too weak to rule their ideas out: at 87 symbols, that much freedom lets many keys produce equally English-looking text.

## Results, round 1 (27 September - 1 October 2026)

| Idea tested | Script | p vs pair-preserving copies | Verdict |
| --- | --- | --- | --- |
| Any one-symbol-one-letter key, 160 reading configurations | `Dorabella_marathon.py` | 0.085 (1,016 copies) | Pair habits explain it |
| Loop count picks the letter group (e.g. 1 loop = A-H), direction the letter: all 24,576 keys x 160 configs | `Dorabella_loopgroups.py` | 0.30 (200 copies); words 0.995 | Chance |
| Known English through the same pipeline | `Dorabella_marathon.py` | 102 of 102 controls score above the Dorabella | Not English-like |
| All 10,321,920 "sets of three" keys from Elgar's 1920 notebook, x 160 configs | `Dorabella_allkeys.py` | 0.84 and 0.14 (vs plain shuffles, 50 copies) | Chance |
| Keypad-style keys: 287 triplet and affine layouts x 160 configs | `Dorabella_tests.py` (Part C) | 0.72 (vs plain shuffles, 300 copies) | Chance |
| Keyword or phrase alphabets (DORABELLA, MISS PENNY, TOMORROW...) | `Dorabella_phrase.py`, `Dorabella_keyword.py` | chance-level hits only | Chance |
| Rare symbols are digits (the 1896 Courage cards) | `Dorabella_numbers.py` | 0.16 (vs plain shuffles, 100 copies) | Chance |
| Rechecked transcription, 10 uncertain symbols solved in the search, English | `Dorabella_v2.py` | 0.33 (200 copies) | Chance |
| Same, German | `Dorabella_v2.py --lang de` | 0.30 (200 copies) | Chance |
| Key learned on 2 lines, scored on the 3rd, one pre-registered config, typical of 24 seeds | `Dorabella_heldout_check.py` | 0.20 (240 copies) | Chance |

The Dorabella *does* beat plain shuffles (p = 0.0020 in 1,016), so its symbol order is not random. But pair-preserving shuffles match it, and it never finds more real words than chance.

## Files

### Shared libraries and data

| File | Purpose |
| --- | --- |
| `Dorabella_transcription.csv` | The transcription: 87 symbols as loop count + direction, with alternate readings for the uncertain symbols |
| `Dorabella_hillclimb.py` | Shared library: cipher, quadgram scorer, hill-climb solver. Also runs on its own. |
| `Dorabella_tests.py` | Shared library: reading orders and uncertain readings |
| `Dorabella_marathon.py` | Round 1's main battery; also a shared library for round 2 (control texts, pair-preserving shuffle) |
| `Dorabella_three.py` | Round 2's shared engine (symbols, Elgar's key, symbol turns, annealer, resumable runs); also its own test |

### Round 2 scripts

| Script | Purpose |
| --- | --- |
| `Dorabella_three.py` | Transpositions built on 3 and keys that repeat every 3 symbols: 8 families |
| `Dorabella_cribs.py` | 63 cribs fixed in place, with any key, sets-of-three keys or loop-group keys; MY DEAR DORA reported separately |
| `Dorabella_morecribs.py` | Built on `Dorabella_cribs.py`: 343 religious, place and address cribs plus single words from multi-word cribs (238 eligible) |
| `Dorabella_cribcheck.py` | What each crib is worth over the same search with no crib, in Dracula English and in Elgar's voice; reads `morecribs_out/state.json` and rebuilds its copies |
| `Dorabella_quotes.py` | Quotation test: phrases from a folder of texts placed where they fit, the rest completed |
| `Dorabella_styles.py` | Five playful spellings and standard English, each with its own scoring model |
| `Dorabella_elgarstyle.py` | Elgar's private English: no AND, his abbreviations, his own letters (built on `Dorabella_styles.py`) |
| `Dorabella_date.py` | The date July 14 97 as the key: shifts, symbol turns, loop steps, transpositions; random-number comparison |
| `Dorabella_scales.py` | Built on `Dorabella_date.py`: `--set scales`, `--set numbers` (birthdays, ages, line lengths) or `--set notes` (note names) |
| `Dorabella_languages.py` | French, German, Italian and Latin; `--confirm-latin` runs the pre-registered Church Latin confirmation |
| `Dorabella_circlekeys.py` | All 589,824 circle-and-cross keys (no search, needs numpy) |
| `Dorabella_tickshift.py` | Elgar's key with each group's letters moved forward (ticks out) or back (ticks in), by 1 or by the loop count: 1,024 keys, no search |
| `Dorabella_homophones.py` | Keys where several symbols may share one letter |
| `Dorabella_fixtext.py`, `Dorabella_pdf2txt.py` | Helpers: extract and repair text from PDFs (ligatures, long s, split words) |
| `Dorabella_daytexts.py` | Helper: builds the folder of texts appointed for 14 July 1897 from a King James Bible and the Coverdale Psalter |

### Audit scripts (November 2026)

| Script | Purpose |
| --- | --- |
| `Dorabella_notebook.py` | Reruns every fixed-key test with Elgar's notebook key and the consensus reading: `three`, `date`, `scales`, `numbers`, `notes`, `tickshift`, plus the new `spokes` family. `--reading ours` repeats a test with this project's own readings |
| `Dorabella_language2.py` | "Is it language?" with the notebook key, half-turn pairs added, symbol 32 treated as uncertain |
| `Dorabella_spaces.py` | One symbol as the gap between words (any key), and run-together English again with symbol 32 reopened |
| `Dorabella_melody.py` | The cipher read as a tune: direction = scale step or rest, loops = note length; three families against about 8,500 folk songs |

### Round 3 scripts (November 2026)

| Script | Purpose |
| --- | --- |
| `Dorabella_halfturn.py` | H4 the turn profile against English; H1A and H1B every second symbol turned or mirrored (notebook key, any key) |
| `Dorabella_twins.py` | H2 a half-turned neighbour as a doubled letter; H3 a shape and its half-turn sharing a letter |
| `Dorabella_melody2.py` | H7 direction as a melodic move; builds `melody_steps.txt` from the Essen tunes |
| `Dorabella_line3.py` | G1 word gaps in line 3 alone and in lines 1-2 |
| `Dorabella_melody3.py` | M1 British and Irish tunes; M2 loops as octave; builds `melody_british.txt` and `melody_octave.txt` |
| `Dorabella_spaces2.py` | G2 word gaps in four languages and Elgar's voice; T1 the languages with symbol 32 reopened |
| `Dorabella_dot.py` | D1 the dot in line 3 as "&", a break, or the end of the message |

`Dorabella_melody.py` was updated in round 3 (note lengths named short, plain, long) so that `Dorabella_melody3.py` can build on it; its results are unchanged.

### December 2026 scripts

| Script | Purpose |
| --- | --- |
| `Dorabella_keywords.py` | K1-K3 keyword keys, and how many half-turns each kind of keyword cipher would leave. Not the round 1 scripts `Dorabella_keyword.py` and `Dorabella_keyword2.py` |
| `Dorabella_flag.py` | F1-F3B the Union Flag as a key layout and as a colour cycle (needs `Dorabella_keywords.py`) |
| `Dorabella_liszt.py` | The Liszt fragment against its notes, and its half-turns (needs `Dorabella_transcription_Liszt.csv`, a transcription from a low-resolution scan) |
| `Dorabella_tunematch.py` | Known tunes: the cipher against known melodies, note for note, with a bar check (needs the melody rows as CSV, made by `Dorabella_mxl2rows.py`) |
| `Dorabella_mxl2rows.py` | Turns MuseScore files (`.mxl`) into the melody rows for `Dorabella_tunematch.py`, following `melody_parts.csv`; lists the bars to check against the print. Standard library only |

### Review scripts (December 2026)

| Script | Purpose |
| --- | --- |
| `Dorabella_nextthree.py` | Half-turns as word breaks, keys built for half-turns, and a model of the hand: 8 families |
| `Dorabella_cribcheck2.py` | The October crib check repeated with symbol 32 open, a longer no-crib search and compiled code (needs `Dorabella_cribcheck.py`, `Dorabella_tolerant2.py`, numba and the private letters) |
| `Dorabella_map.py` | The Dorabella as a path with a heat map: pictures, animation and report in `map_out/` (needs matplotlib and Pillow) |
| `Dorabella_handtest.py` | H5: scores symbols drawn by volunteers, invented and enciphered, for the half-turn habit. Rules frozen before any volunteer |
| `Dorabella_wheel.py` | Same-loop half-turns as signals to turn a cipher wheel: 4 families, report in `wheel_out/` (needs numba) |
| `Dorabella_wheel2.py` | All half-turns as signals: two disks, shift keys, notebook key; 8 families, report in `wheel2_out/` (needs `Dorabella_wheel.py`) |
| `Dorabella_decoy.py` | Half-turned symbols as decoys, and what the wheel added; report in `decoy_out/` (reads `wheel2_out/state.json`) |
| `Dorabella_bestsplit.py` | Can any split of the alphabet make the posture blocks? Tries all 1,352,078; report in `bestsplit_out/` |
| `Dorabella_tolerant.py` | EN, ES: fixed keys with any symbol allowed to be one step out. Also 27 round-2 any-key families rerun on the consensus reading or with symbol 32 reopened, stopping early once the verdict is settled |
| `Dorabella_tolerant2.py` | The same run with the slow searches compiled, about 24 times faster (needs `Dorabella_tolerant.py` and the free package numba). Same results, same `tolerant_out/` folder |

### Round 1 scripts

| File | Purpose |
| --- | --- |
| `Dorabella.py` | The first test: all 24,576 loop-group keys ranked by a simple bigram score (no scrambled-copy comparison) |
| `Dorabella_loopgroups.py` | The same 24,576 loop-group keys, with fair comparisons against both kinds of shuffle |
| `Dorabella_verify.py` | 160-configuration search vs 20 identical searches on shuffles |
| `Dorabella_allkeys.py` | Every "sets of three" key (8! orders x 2^8 up/down) |
| `Dorabella_phrase.py` | Keys built from words and phrases (Victorian keyword method) |
| `Dorabella_keyword.py` | 8-letter keywords using one letter from each set, plus near misses |
| `Dorabella_numbers.py` | Rarest symbols treated as digits |
| `Dorabella_v2.py` | Rechecked transcription with uncertain symbols solved inside the search; English or German |
| `Dorabella_heldout_check.py` | Reruns one held-out configuration over many seeds and copies |
| `Dorabella_keyword2.py` | Keyword test with direction order and up/down set by the keyword's first or third letters (output `keyword_out.txt`) |
| `Dorabella_language.py` | "Is it language?": were the symbols chosen by a message or by the hand? Compares the cipher's statistics with English passages and hand-made fakes (output `language_out/`) |
| `Dorabella_looptrits.py` | Do the loop counts alone, read three at a time, spell a message? Run in round 2 (output `looptrits_out/`) |

### Outputs

| Folder | Contents |
| --- | --- |
| `*_out/` | Each run's `report.txt` and `log.txt`, with final reports also saved as `*_final_report.txt`. `state.json` (every copy's score, for auditing or resuming) is included where it fits GitHub's size limit. |
| `*_final_report_old.txt` | Reports as first written, kept where a report was later regenerated (see Notes on the logs) |
| `early_runs/` | Outputs of the first day's scripts (27 September 2026) |

## Symbol codes

Each symbol is a two-digit code: **loop count (1-3), then direction (1-8)**. Direction 1 is the opening facing up, and directions step round in 45-degree turns. The common convention's direction 1 (opening to the right) is direction 3 here.

**Elgar's notebook key** in these codes: ABC on direction 3 (opening right), DEF 4, GHI 5, KLM 6, NOP 7, QRS 8, TUW 1, XYZ 2, with 1 loop = the first letter of the group (I/J and U/V share symbols). On the consensus reading it reproduces the widely printed decrypt BPECAHTCKYFRQDRIRR... at 85 of 87 positions. The key the round 1-2 scripts call `ELGAR_SETS` (giving BLTACEIARWUNISNF...) is a modern reconstruction, not Elgar's; see the audit.

## Running it

**Requirements:** Python 3.9+ and numpy (`pip install numpy`).

Put all scripts, `Dorabella_transcription.csv` and the corpora in one folder. **Run each script's `--selftest` first:** it checks the setup, runs one planted message through the full search, and estimates the run time. Every round-2 script can be stopped with Ctrl+C and resumed with the same command; `--stop-when-done` makes it end when its pre-set number of copies is reached, so runs can be chained; `--report-only` rewrites the report from saved state.

### Corpora and text folders (included)

| File or folder | Used by | Source |
| --- | --- | --- |
| `english.txt` | all scripts | Bram Stoker, *Dracula* (1897), [Project Gutenberg #345](https://www.gutenberg.org/ebooks/345), the current release, plain text UTF-8 |
| `german.txt` | `Dorabella_v2.py --lang de`, `Dorabella_languages.py` | Fontane, *Effi Briest*, and Goethe, *Die Leiden des jungen Werthers* (both volumes), from Project Gutenberg |
| `french.txt` | `Dorabella_languages.py` | Hugo, *Les Misérables*, tome I, in French, from Project Gutenberg |
| `italian.txt` | `Dorabella_languages.py` | Manzoni, *I promessi sposi*, from Project Gutenberg |
| `latin.txt` | `Dorabella_languages.py` | Vulgate Daniel, Caesar, Cicero and Horace |
| `latin_church.txt` | `Dorabella_languages.py --confirm-latin` | Psalms and Gospels of the Clementine Vulgate ([eBible.org latVUC](https://ebible.org/find/details.php?id=latVUC)) |
| `quotes/` | `Dorabella_quotes.py` | Words of 18 songs and cantatas Elgar set |
| `Bible_KJV/`, `Bible_KJV_Psalms/` | `Dorabella_quotes.py`, `Dorabella_daytexts.py` | King James Bible, [Project Gutenberg #10](https://www.gutenberg.org/ebooks/10) |
| `Bible_Douay/`, `Bible_Douay_Psalms/` | `Dorabella_quotes.py` | Douay-Rheims Bible |
| `Bible_Psalter/`, `Bible_Psalter_Psalms/` | `Dorabella_quotes.py` | 1662 Book of Common Prayer and its Coverdale Psalter, from a scanned PDF repaired with `Dorabella_fixtext.py` |
| `Day_14July1897/` | `Dorabella_quotes.py` | Built by `Dorabella_daytexts.py` |

**Folk tunes for the melody scripts (not included).** From the music21 project: download https://github.com/cuthbertLab/music21 and copy these folders from `music21/corpus/` next to the scripts: `essenFolksong` (all three melody scripts), and `oneills1850`, `ryansMammoth` and `airdsAirs` (`Dorabella_melody3.py`, family M1). Their licences allow non-commercial use only, so neither the folders nor the files built from them (`melody.txt`, `melody_steps.txt`, `melody_british.txt`, `melody_octave.txt`, and the `*_train.tmp` files) are in this repository.

These are public-domain texts, included so runs can be reproduced. `english.txt` is the file used from 9 October 2026 on; some earlier round-2 runs used another version (see Notes on the logs). `Dorabella_languages.py` keeps every text between Project Gutenberg's START and END markers and drops the licence text. The English scorer reads `english.txt` as it is, so use the same file throughout.

### Commands and run times (8-core laptop)

| Command | Time |
| --- | --- |
| `python Dorabella_mxl2rows.py Musical_Scores` (`--selftest` first) | seconds |
| `python Dorabella_tunematch.py mxl_out/Music_CHECKED.csv --out tunematch_out_checked` (`--selftest` first) | about 1 to 2 min for each 1,000 notes on 8 cores |
| `python Dorabella_three.py --stop-when-done` | 78 h |
| `python Dorabella_cribs.py --stop-when-done` | 18.5 h |
| `python Dorabella_morecribs.py --stop-when-done` | 34 h |
| `python Dorabella_cribcheck.py --stop-when-done` (after morecribs; needs the private letters file) | 16.4 h |
| `python Dorabella_quotes.py --source <folder> --out <name>_out --stop-when-done` (add `--min-len 14` for the BCP and the full Bibles) | 2.7-11.9 h per source |
| `python Dorabella_styles.py --stop-when-done` | 18.5 h |
| `python Dorabella_elgarstyle.py --stop-when-done` | 8.3 h |
| `python Dorabella_date.py --stop-when-done` | 8.3 h |
| `python Dorabella_languages.py --stop-when-done`, then `--confirm-latin --stop-when-done` | 12.5 h, then 1.5 h |
| `python Dorabella_scales.py --set scales` (or `numbers`, `notes`) `--stop-when-done` | 6-7.5 h each |
| `python Dorabella_circlekeys.py --stop-when-done` | 38 min |
| `python Dorabella_tickshift.py --stop-when-done` | under 2 min |
| `python Dorabella_homophones.py --stop-when-done` | 3.1 h |
| `python Dorabella_looptrits.py --workers 8` (not resumable; runs a fixed number of copies) | 6 min |
| `python Dorabella_notebook.py three --stop-when-done` (or `date`, `scales`, `numbers`, `notes`, `tickshift`, `spokes`) | 20 min for `three`; about a minute each for the others |
| `python Dorabella_language2.py` | a few minutes |
| `python Dorabella_spaces.py --stop-when-done` | 3.5 h |
| `python Dorabella_melody.py --build essenFolksong`, then `python Dorabella_melody.py MS --stop-when-done` (or `MP`, `MK`) | seconds, 16 min, 1.6 h |
| `python Dorabella_halfturn.py --stop-when-done` | 42 min |
| `python Dorabella_twins.py --stop-when-done` | 54 min |
| `python Dorabella_melody2.py --build essenFolksong`, then `python Dorabella_melody2.py IS --stop-when-done` (or `IP`, `IK`) | seconds, 15 min, 1.4 h |
| `python Dorabella_line3.py --stop-when-done` | 39 min |
| `python Dorabella_melody3.py --build`, then `python Dorabella_melody3.py BS --stop-when-done` (or `BP`, `BK`, `OS`, `OP`, `OK`) | seconds; 15 min for the P families, 1.4 h for the K families |
| `python Dorabella_spaces2.py --stop-when-done` (family WE needs the private letters file; left out without it) | 14 h |
| `python Dorabella_dot.py --stop-when-done` | about 2 h for 1,000 copies; the published run went on to 10,369 copies in 17.7 h |
| `python Dorabella_keywords.py` | a few minutes |
| `python Dorabella_flag.py` | about an hour on 2 cores |
| `python Dorabella_liszt.py` | seconds |
| `python Dorabella_nextthree.py` | 20.5 h |
| `python Dorabella_tolerant.py --only EN ES` | under 2.5 h |
| `python Dorabella_tolerant.py` | 26.3 h in all, the end of it with the faster `Dorabella_tolerant2.py` |
| `python Dorabella_map.py` | under a minute |
| `python Dorabella_wheel.py` | 44 minutes |
| `python Dorabella_wheel2.py` | 2 h 23 min |
| `python Dorabella_decoy.py` | 38 minutes, after `Dorabella_wheel2.py` |
| `python Dorabella_bestsplit.py` | 9 minutes |
| `python Dorabella_cribcheck2.py` | 5.1 h |
| `python Dorabella_hillclimb.py --selftest --corpus english.txt` | 10 s |
| `python Dorabella_verify.py` | 20 min |
| `python Dorabella_numbers.py` | 1.6 h |
| `python Dorabella_v2.py` (and `--lang de`) | 45 min each |
| `python Dorabella_loopgroups.py` | about 10 min |
| `python Dorabella_phrase.py` / `python Dorabella_keyword.py` | 30 s / seconds |
| `python Dorabella_allkeys.py --all-configs --nulls 50` | 16.8 h |
| `python Dorabella_heldout_check.py` | about 25 min |
| `python Dorabella_marathon.py` (Ctrl+C to stop; the same command resumes) | 18.6 h first pass; stopped at 1,016 copies after 46.6 h |

## Private material

Three round-2 tests used Elgar's own letters before 14 July 1897, transcribed from Jerrold Northrop Moore, *Edward Elgar: Letters of a Lifetime* (Oxford, 1990), pages 1-59. **That transcription is not in this repository, for copyright reasons.** The write-up shares only derived counts (for example, "&" 429 times against "and" 50 times) and the few short phrases that appear in the reports. Without the file, `Dorabella_elgarstyle.py` runs its first three styles (`--only E0 E1 E2`), `Dorabella_spaces2.py` leaves out family WE, and the letters quotation test and `Dorabella_cribcheck.py` cannot be rerun.

**The scores and the melody rows made from them are not in this repository either:** many of the digital scores carry their makers' own rights notices, and some printed editions may still be in copyright. `melodies_template.csv` shows the format.

## Notes on the logs

- **Two transcriptions were used in round 1.** The marathon, allkeys, loopgroups, numbers, phrase and keyword runs used the first transcription. The `Dorabella_v2.py` runs and all of round 2 used the rechecked one in `Dorabella_transcription.csv`, whose `first_transcription_code` column shows the differences.
- **Position 32 was settled as 18 on 1 October 2026**, after a look at the highest-resolution scan; round 2 leaves 9 symbols uncertain and chooses them inside the search where the script allows it. Every published transcription reads 11 there; the audit reruns use 11, and reopening it changed nothing (run-together English p = 0.29).
- **`nb_*_out/` reports show only the families that were rerun.** The other families in those reports say "waiting for copies"; they search for any key, so the wrong key did not affect them. They were left on the old reading of five symbols; `Dorabella_tolerant.py` reruns them on the consensus reading.
- **Two versions of `english.txt` in round 2.** Corrected 23 December 2026: this note used to say every round-2 report was scored with the same file. The runs started between 1 and 8 October 2026 (three, date, styles, cribs and the quotation tests) used a different version. Rescoring their published decrypts with today's file changes the scores by up to about 0.9. The verdicts are not affected, since each run scored the cipher and its copies with the same file.
- **Reports regenerated for display only.** On 10 October 2026 the reports were rewritten with `--report-only` so that every "words:" line uses the large display dictionary (about 11,700 words) instead of a 309-word list. The display never affects scores. Earlier versions are kept as `*_final_report_old.txt`, and every changed line was checked by eye: only the timestamp and word lines differ.
- **Some early entries in `numbers_out/log.txt` should be ignored.** The runs before 14:15 on 2026-09-29 used an `english.txt` that had extra notes appended.
- **`numbers_out/` holds two different tests.** Round 1's `Dorabella_numbers.py` (rare symbols as digits) and round 2's `Dorabella_scales.py --set numbers` (birthdays, ages, line lengths) both wrote to this folder; the log shows which entries are which, and the round-2 report is `numbers_out_final_report.txt`.

## Open threads

- **The hand has two habits.** A model that turns symbols to face the last one gives the half-turns but not the posture blocks. Next is a model with both, and an any-key search that allows for both.
- **H5 is done:** five volunteers show neither habit. A repeat with free writing on blank paper would test whether the boxes hid it. **H6**, Elgar's other ciphertexts, would show whether they are his.
- **Base-3 readings.** Loop counts, turns and changes read in threes and as Morse, and the loops as rhythm alone.
- **Something that explains the posture blocks.** A simple key does not.
- **An unknown key with a wandering hand** (AD, AS) is only weakly tested: power 52% and 65%.
- **Symbol 38 in line 3**, spaced like word gaps, but absent inside lines 1 and 2. Line 3 alone is too short to test (power 15-32%).
- **Homophones, three alternating alphabets and any-key loop triples** cannot be tested by statistical search at this length (power at the 95th percentile 62-78%, 10% and 48%; less at their own lines).
- **A separate key for each line (L1)** would have very low power at 27-31 symbols a line; not run.
- **A blind re-reading of all 87 symbols**, by two or three people who have not seen these results. Published transcriptions differ at more places than the 10 treated as uncertain here. This is now the most useful outside help: misread symbols are the main limit on what these tests can rule out.

## Images

`Dorabella_cipher.jpg` is the 1897 cipher. The redrawings of Elgar's 1920 notebook page in the write-up are the investigator's own; the notebook itself is not reproduced here.

## Sources

- [Cipher Mysteries: Dorabella Cipher](https://ciphermysteries.com/other-ciphers/the-dorabella-cipher)
- [Cipher Mysteries: The Dorabella cipher and Elgar's other little ciphertexts](https://ciphermysteries.com/2013/10/09/elgars-little-cipher)
- [Wikipedia: Dorabella Cipher](https://en.wikipedia.org/wiki/Dorabella_Cipher)
- Frostbyrne, [Short Cipher Ledger](https://github.com/Frostbyrne/short-cipher-ledger) (2026), and christophemarc, [Dorabella_Cipher](https://github.com/christophemarc/Dorabella_Cipher) (2026)
- Hauer, Choi, Sundar, Hindle, Smallwood and Kondrak, [Experimental Analysis of the Dorabella Cipher with Statistical Language Models](https://ecp.ep.liu.se/index.php/histocrypt/article/download/159/115) (HistoCrypt 2021)
- Hauer, Choi, Hindle, Smallwood and Kondrak, [Dorabella Cipher as Musical Inspiration](https://arxiv.org/abs/2509.17950) (2025): the consensus transcription
- [Benzedrine: Clues to the Dorabella Cipher](https://www.benzedrine.ch/dorabella.html) and [dCode](https://www.dcode.fr/dorabella-cipher): the notebook-key reading
- [music21 corpus](https://github.com/cuthbertLab/music21): Essen folksong collection (ABC encodings by Seymour Shlien); O'Neill's Music of Ireland (1850), Ryan's Mammoth Collection (1883) and Aird's Airs in ABC
- Jerrold Northrop Moore, *Edward Elgar: Letters of a Lifetime* (Oxford, 1990)
- [Project Gutenberg #345: Dracula](https://www.gutenberg.org/ebooks/345) and [#10: The King James Bible](https://www.gutenberg.org/ebooks/10)
- [eBible.org: Latin Clementine Vulgate](https://ebible.org/find/details.php?id=latVUC)
