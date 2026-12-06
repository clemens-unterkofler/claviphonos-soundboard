#!/usr/bin/env python3
# Checks .soundboard files as the app does when it imports them, and prints what each holds: its body levels per
# channel at octaves from 125 Hz to 16 kHz, interpolated between the bands as the app does, and its resonances with
# their bandwidths.
#
#   python3 tools/check-soundboard.py board.soundboard ...
#
# Exits with an error for the first file the app would refuse.
import json, math, sys

def level(levels, channel, f):
    values, low, high = levels[channel], levels['lowFrequency'], levels['highFrequency']
    x = math.log(f / low) / math.log(high / low) * (len(values) - 1)
    return sum(v * (0.5 + 0.5 * math.cos(math.pi * abs(x - i))) for i, v in enumerate(values) if abs(x - i) < 1)

for path in sys.argv[1:]:
    def refuse(reason):
        sys.exit('%s: the app refuses it: %s' % (path, reason))
    try:
        data = json.load(open(path))
        version, board = data['version'], data['soundboard']
        identifier, name, levels, resonances = board['id'], board['name'], board['levels'], board['resonances']
        left, right, low, high = levels['left'], levels['right'], levels['lowFrequency'], levels['highFrequency']
        for r in resonances:
            float(r['frequency']), float(r['decay']), float(r['gain'])
    except (ValueError, KeyError, TypeError) as e:
        refuse('it is not a soundboard file (%s)' % e)
    if not isinstance(version, int) or version > 1:
        refuse('version %s is newer than 1' % version)
    if not isinstance(identifier, str) or not isinstance(name, str):
        refuse('its id and name must be strings')
    if not 1 <= len(left) <= 512 or len(right) != len(left):
        refuse('it needs 1 to 512 levels, as many for each channel')
    if not 0 < low < high:
        refuse("its levels' frequencies must rise from above 0 Hz")
    if len(resonances) > 16 or any(r['frequency'] <= 0 for r in resonances):
        refuse('it may have at most 16 resonances, above 0 Hz')

    print('%s: "%s", id %s, version %d' % (path, name, identifier, version))
    print('  %d bands per channel from %g to %g Hz' % (len(left), low, high))
    probe = [125 * 2 ** k for k in range(8)]
    print('  Hz     ' + ''.join('%7g' % f for f in probe))
    for channel in ['left', 'right']:
        print('  %-5s dB' % channel + ''.join('%7.1f' % level(levels, channel, min(max(f, low), high)) for f in probe))
    for r in resonances:
        # The half-power bandwidth of a resonance decaying at d dB/s is d / 8.6859 / pi Hz.
        print('  resonance %6g Hz  decay %4g dB/s (bandwidth %4.1f Hz)  gain %5.1f dB' % (
            r['frequency'], r['decay'], r['decay'] / 8.6859 / math.pi, r['gain']))
    if not resonances:
        print('  no resonances')
    for r in resonances:
        if r['decay'] <= 0:
            print('  warning: the %g Hz resonance does not decay, so it adds nothing' % r['frequency'])
