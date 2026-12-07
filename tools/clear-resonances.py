#!/usr/bin/env python3
# Moves a soundboard's resonances off a voicing's strings: a resonance within `--within` bandwidths (default 1.5) of
# a string's fundamental or second partial makes that note ring louder than its neighbours, so it moves to the middle,
# in log frequency, of the nearer of the two gaps between those pitches either side of it. Its decay and gain stay.
# Third partials lie near the same pitches, a twelfth being close to an octave and a fifth, so the gaps avoid them too.
#
#   python3 tools/clear-resonances.py board.soundboard instrument.voicing [--within 1.5]
#
# Rewrites board.soundboard in place, printing each resonance's nearest pitch before and after.
import json, math, sys

args = sys.argv[1:]
within = float(args[args.index('--within') + 1]) if '--within' in args else 1.5
board, voicing = args[0], args[1]
data = json.load(open(board))
strings = [s for r in json.load(open(voicing))['registers'] for s in r['strings']]
pitches = []
# A note's fundamental and the second partial of the note an octave below lie within a few cents: one pitch.
for f, name in sorted((s['frequency'] * k, s['name'] + ('' if k == 1 else ' 2nd')) for s in strings for k in (1, 2)):
    if pitches and f < pitches[-1][0] * 1.01:
        pitches[-1] = (math.sqrt(pitches[-1][0] * f), pitches[-1][1] + '/' + name)
    else:
        pitches.append((f, name))

def nearest(f):
    return min(pitches, key=lambda p: abs(p[0] - f))

for r in data['soundboard']['resonances']:
    f, bandwidth = r['frequency'], r['decay'] / 8.6859 / math.pi
    p = nearest(f)
    if abs(p[0] - f) < within * bandwidth:
        i = pitches.index(p)
        gaps = [math.sqrt(pitches[j][0] * pitches[j + 1][0]) for j in (i - 1, i) if 0 <= j < len(pitches) - 1]
        r['frequency'] = round(2 * min(gaps, key=lambda g: abs(g - f))) / 2
    q = nearest(r['frequency'])
    print('%5g Hz: %-14s %+5.1f Hz (%.1f bandwidths)  ->  %5g Hz: %-14s %+5.1f Hz (%.1f bandwidths)' % (
        f, p[1], p[0] - f, abs(p[0] - f) / bandwidth, r['frequency'], q[1], q[0] - r['frequency'],
        abs(q[0] - r['frequency']) / bandwidth))
with open(board, 'w') as out:
    json.dump(data, out, indent=2, sort_keys=True)
    out.write('\n')
