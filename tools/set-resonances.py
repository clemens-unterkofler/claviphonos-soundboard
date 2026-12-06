#!/usr/bin/env python3
# Replaces a .soundboard file's resonances with those of a table: a line per resonance with its frequency in Hz, its
# decay in dB/s and its gain in dB, separated by spaces or tabs; lines starting with "#" are skipped.
#
#   python3 tools/set-resonances.py board.soundboard resonances.txt
#
# Rewrites board.soundboard in place, sorted by frequency, in the layout the app exports.
import json, sys

board, table = sys.argv[1:3]
resonances = []
for line in open(table):
    if not line.strip() or line.startswith('#'):
        continue
    frequency, decay, gain = (float(x) for x in line.split()[:3])
    resonances.append({'decay': decay, 'frequency': frequency, 'gain': gain})
if len(resonances) > 16:
    sys.exit('%d resonances: the app plays at most 16' % len(resonances))
if any(r['frequency'] <= 0 for r in resonances):
    sys.exit('every resonance must lie above 0 Hz')
data = json.load(open(board))
data['soundboard']['resonances'] = sorted(resonances, key=lambda r: r['frequency'])
with open(board, 'w') as f:
    json.dump(data, f, indent=2, sort_keys=True)
    f.write('\n')
print('%d resonances: %s' % (len(resonances), ', '.join('%g Hz' % r['frequency'] for r in data['soundboard']['resonances'])))
