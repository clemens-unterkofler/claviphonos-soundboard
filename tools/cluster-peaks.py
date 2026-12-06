#!/usr/bin/env python3
# Groups the peaks BodyPeaks finds in many notes by frequency: the body's resonances recur at one frequency in many
# notes, while leakage from partials wanders with the note.
#
#   python3 tools/cluster-peaks.py 'peaks/*.tsv' [min notes, default 8]
#
# Files are named by note: the name up to its first space, "_", "-" or "." counts as the note, so "A4.tsv",
# "A4-release.tsv" and "A4 take 2.tsv" are three tables of one note. Peaks join a group within 25 Hz or 6% of its
# lowest. Prints each group seen in at least `min notes` notes: median Hz, range, notes, median level re the strongest
# peak, median decay in dB/s.
import glob, re, sys

def median(values):
    values = sorted(values)
    return values[len(values) // 2]

peaks = []
for path in sorted(glob.glob(sys.argv[1])):
    note = re.split(r'[ _.-]', path.split('/')[-1])[0]
    for line in open(path):
        if line.startswith('#'):
            continue
        hz, level, _, decay = (float(x) for x in line.split())
        peaks.append((note, hz, level, decay))
peaks.sort(key=lambda p: p[1])
groups = []
for peak in peaks:
    if groups and peak[1] - groups[-1][0][1] <= max(25, 0.06 * groups[-1][0][1]):
        groups[-1].append(peak)
    else:
        groups.append([peak])
least = int(sys.argv[2]) if len(sys.argv) > 2 else 8
print('notes with peaks', len(set(p[0] for p in peaks)))
for group in groups:
    notes = len(set(p[0] for p in group))
    if notes >= least:
        print('%6.0f Hz (%4.0f-%4.0f)  notes %2d  level %5.1f dB  decay %4.0f dB/s' % (
            median(p[1] for p in group), group[0][1], group[-1][1], notes,
            median(p[2] for p in group), median(p[3] for p in group)))
