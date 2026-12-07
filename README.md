# claviphonos-soundboard

Resources to create soundboards for the [Claviphonos](https://claviatura-app.appspot.com/claviphonos) app: the `.soundboard` file format, tools that fit a soundboard
to recordings of a real instrument, and the app's built-in soundboards as examples.

- [What a soundboard is](#what-a-soundboard-is)
- [The .soundboard format](#the-soundboard-format)
- [Creating a soundboard](#creating-a-soundboard)
- [Tools](#tools)
- [Examples](#examples)

## What a soundboard is

A string alone is almost silent; what is heard is its force on the bridge, radiated by the soundboard and the case
and picked up by two microphones. In Claviphonos a soundboard describes that path from the bridge to the left and
right microphone with two parts:

- **Body levels**: a smooth curve per channel of how loud the instrument sounds at each frequency, in dB. They shape
  the timbre of every note: a dip around 500 Hz makes the instrument less nasal, a rise above 4 kHz brighter.
  Differences between the left and right curves place the instrument in the stereo image.
- **Resonances**: up to 16 narrow modes of the body, each with a frequency, a decay and a gain. Each is driven by the
  bridge force alongside the body levels, so
  - partials of any string that fall near a resonance are boosted, by up to its gain, and
  - it rings by itself for a moment after every pluck and when a damper lands on its string: the short, woody knock
    of the instrument, at the same pitches whatever key is played.

A soundboard says nothing about the strings themselves (their lengths, gauges, materials, plucking points), which a
voicing describes. Any voicing can be played with any soundboard.

## The .soundboard format

A `.soundboard` file is UTF-8 JSON (UTI `claviphonos.soundboard`, conforming to `public.json`):

```json
{
  "soundboard": {
    "id": "com.example.my-harpsichord",
    "levels": {
      "highFrequency": 15000,
      "left": [0.14, 0.14, -3.47, 1.89, -4.94, -0.71, -3.87, -1.06, 3.39, 3.38, 5.83, 5.34],
      "lowFrequency": 100,
      "right": [0.14, 0.14, -5.07, 0.76, -3.64, -0.29, -2.46, -3.30, 1.91, 1.43, 6.14, 1.57]
    },
    "name": "My Harpsichord",
    "resonances": [
      { "decay": 194, "frequency": 190, "gain": 10.9 },
      { "decay": 162, "frequency": 230, "gain": 10.7 }
    ]
  },
  "version": 1
}
```

Key order does not matter and unknown keys are ignored. All fields are required.

| Field | Type | Meaning |
| --- | --- | --- |
| `version` | integer | The format's version, `1`. The app refuses files of a newer version than it reads. |
| `soundboard.id` | string | What documents refer to the soundboard by. Use a unique, stable string, such as a reverse-DNS name. |
| `soundboard.name` | string | Shown in the app's soundboard lists. Can be renamed in the app. |
| `soundboard.levels.lowFrequency` | number, Hz | Centre of the first band. Must be above 0. |
| `soundboard.levels.highFrequency` | number, Hz | Centre of the last band. Must be above `lowFrequency`. |
| `soundboard.levels.left` | array of numbers, dB | Level of each band at the left microphone. 1 to 512 values. |
| `soundboard.levels.right` | array of numbers, dB | Level of each band at the right microphone. As many values as `left`. |
| `soundboard.resonances` | array, at most 16 | The body's resonances, in any order; may be empty. |
| `resonances[].frequency` | number, Hz | Where the resonance rings. Must be above 0. |
| `resonances[].decay` | number, dB/s | How fast it dies away by itself. Must be above 0 to have any effect. |
| `resonances[].gain` | number, dB | Its peak gain relative to the body levels at its frequency. |

### Body levels

The `n` values of a channel are the levels of raised-cosine bands spaced evenly in log frequency, band `i` (from 0)
centred at

    f_i = lowFrequency · (highFrequency / lowFrequency)^(i / (n − 1))

The level at a frequency `f` is the sum of the two neighbouring bands' values, each weighted by
`0.5 + 0.5 · cos(π · d)`, where `d` is the distance from its centre in band spacings (0 to 1). The weights of
neighbouring bands sum to 1, so the curve passes through each band's value at its centre and runs smoothly between
them. Beyond the first and last band it returns to 0 dB within one band spacing, so the bands should span the whole
range the instrument sounds in: 100 Hz to 15 kHz, as the tools write them. With a single band the level is that
value everywhere.

12 bands from 100 Hz to 15 kHz, as the tools write by default, lie about two thirds of an octave apart. More bands
describe finer detail but need more recordings to fit reliably: `fit-soundboard`'s report tells how many the
recordings support. The app adds the irregular fine structure of a real room and soundboard between the microphones
itself, so the levels should be a smooth curve, not the jagged response of one measurement.

The levels are relative to an ideal string's bridge force, whose partials fall as 1/n: a flat curve at 0 dB gives
the strings' own spectrum, with their plucking points' comb but no colour of the body. Only the shape of the curves
matters, not their overall offset, as the app levels each string's plucking force to a common loudness through the
soundboard. The tools shift both channels together so that they average 0 dB over the range.

### Resonances

A resonance obeys `y' = (iω_r − σ_r) y + g σ_r x`, with `x` the bridge force, `ω_r = 2π · frequency`,
`σ_r = decay / 8.6859` per second and `g = 10^(gain / 20)`. That is:

- It peaks at `gain` dB above the body levels, exactly at `frequency`.
- Its half-power bandwidth is `decay / 8.6859 / π` Hz, about 5.5 Hz at 150 dB/s. A partial `Δf` Hz away from it
  gets about `g / √(1 + (2Δf / bandwidth)²)` from it, so a resonance only affects partials within a few bandwidths.
- Left alone it rings at `frequency` and dies away at `decay` dB/s: the knock after each pluck and each damper's
  landing. The higher its gain, the louder its knock.
- It reaches each microphone the way its own frequency does, so the body levels at its frequency colour it too.

In the built-in soundboards the resonances lie from 145 Hz to 1.6 kHz, with decays of 70 to 260 dB/s (bandwidths of
2.5 to 10 Hz) and gains of 2 to 25 dB; see [examples/](examples).

### In the app

The Soundboards window lists the built-in soundboards and the imported ones. **Import…**, or dropping files on the
list, adds `.soundboard` files; any soundboard can be exported, or duplicated to rename. A voicing document stores
only its soundboard's `id`, so:

- Importing a file whose `id` is already imported replaces that soundboard, and every document using it plays the
  new one. Iterate on a soundboard by importing it again under the same `id`.
- A file with a built-in soundboard's `id` (`claviphonos.flemish`, `claviphonos.florentine`,
  `claviphonos.neapolitan`) is imported under a new random `id`.
- A document whose soundboard was deleted plays the first built-in soundboard.

The app refuses a file that is not JSON of this form, is of a newer version, has no or more than 512 levels or
different counts per channel, band frequencies that do not rise from above 0 Hz, or more than 16 resonances or any
at 0 Hz or below. `tools/check-soundboard.py` applies the same checks.

## Creating a soundboard

The tools need macOS with the Xcode command line tools (`swiftc`) and Python 3, without further packages. Build the
Swift tools once:

```sh
mkdir -p bin
swiftc -O tools/ExtractNotes.swift -o bin/extract-notes
swiftc -O tools/FitSoundboard.swift -o bin/fit-soundboard
swiftc -O tools/BodyPeaks.swift -o bin/body-peaks
```

They read any audio file Core Audio reads (WAV, AIFF, CAF, M4A, ...), in stereo.

The steps:

1. [Get recordings](#1-get-recordings) of single notes of the instrument.
2. [Fit the body levels](#2-fit-the-body-levels) with `fit-soundboard`, which writes the `.soundboard` file.
3. [Find the resonances](#3-find-the-resonances) with `body-peaks` and `cluster-peaks.py`.
4. [Set the gains](#4-set-the-gains) by ear, write the resonances with `set-resonances.py`, and move them off the
   strings with `clear-resonances.py`.
5. [Listen and iterate](#5-listen-and-iterate) in the app.

### 1. Get recordings

The best material is single notes of the instrument to model, recorded in stereo:

- One file per note, starting just before the pluck and lasting at least 1.5 s, with nothing else sounding. A key
  held for a second and then released gives both the pluck and the damper's landing.
- Many notes across the whole compass, a few per octave at least: the body levels need partials at every frequency,
  and the resonances show between the partials of different notes. Two or three notes already give usable levels;
  20 or more give reliable ones, and are needed to find the resonances.
- One register (one set of strings) at a time, so that only one string sounds per key.
- A dry room, and the microphones where a listener would want the instrument to sound. Reverberation hides the
  resonances, and the room becomes part of the levels.
- All files at the same sample rate.

Name each file by its note in scientific pitch (`A4` is the A above middle C), followed by anything:
`A4.wav`, `C#3 take 2.wav`, `Bb2.aiff`. Recordings that start at a key's release are named the same way
(`A4 release.wav`), and kept apart from the plucks.

Without single-note recordings, `extract-notes` finds well-isolated notes in a recording of a piece played on the
instrument and writes each as a file, with an index:

```sh
bin/extract-notes recording.m4a extracted
bin/extract-notes recording.m4a extracted --solo   # sparse passages: every note, cut where the next one starts
```

It fits the pitch of A4 and names the notes on a quarter-comma meantone grid, as `A4_012.40.aiff` for an A4 plucked
12.40 s in. Pick the notes from `extracted/index.tsv` with a high explained share, few overlapping notes and no
colliding low partials, and pass the index to `fit-soundboard` with `--index extracted/index.tsv`, which then takes
their fundamentals from it. Notes in a piece overlap and are short, so expect only levels from them, not
resonances.

### 2. Fit the body levels

First run `fit-soundboard` for its report:

```sh
bin/fit-soundboard --a4 415 notes/*.wav > report.txt
```

`--a4` is the pitch of A4 the instrument is tuned to (default 440); each note's fundamental must lie within 3% of
the equal-tempered pitch at it. Add `--iron` if most of the recorded strings are iron rather than brass. The fit
separates the body from the strings: per note a level and a plucking point, whose comb it removes, and per channel
a curve of bands. The report shows:

- the energy left after the analysis, per note, channel and time window, in dB re the note: a note far above the
  others is noisy or has another note sounding in it, and is better left out;
- the error predicting each note's partial levels from a fit to all other notes, for 0 to 16 bands, with and
  without the plucking-point comb. Take the fewest bands with the comb that clearly beat 0 bands, a flat body: more
  only fit the recordings' noise;
- the full fit's plucking points as a fraction of the string length, which should lie well inside 0.05 to 0.5, and
  its curves at octaves from 125 Hz.

Then write the soundboard, with the band count the report chose:

```sh
bin/fit-soundboard --emit --a4 415 --bands 12 --name "My Harpsichord" --id com.example.my-harpsichord \
    notes/*.wav > "My Harpsichord.soundboard"
```

The file has the fitted levels and no resonances yet. Release recordings are not used here.

### 3. Find the resonances

The body's resonances ring in the first 100 ms after a pluck, between the note's partials. `body-peaks` lists the
peaks there for one note. Resonances are the peaks that recur at one frequency across many notes, while leakage from
the partials moves with the note.

```sh
mkdir -p peaks
bin/body-peaks notes/A4.wav 415 > peaks/A4.tsv
bin/body-peaks notes/C4.wav 248 > peaks/C4.tsv
...
```

The number after the file is a guess of the note's fundamental in Hz, within 6%. A table's first line holds the
fundamental and inharmonicity B it fitted. A release recording's partials are too faint to fit, so pass it those of
the same string's pluck:

```sh
head -1 peaks/A4.tsv          # f0 415.31 B 4.12e-05 ...
bin/body-peaks "notes/A4 release.wav" 415.31 4.12e-05 > peaks/A4-release.tsv
```

Then group the peaks of all tables:

```sh
python3 tools/cluster-peaks.py 'peaks/*.tsv' 8
```

The number is how many notes a group must appear in (default 8); lower it with fewer recordings. Tables of one note,
named alike up to the first space, `_`, `-` or `.`, count as one note. Each line is a candidate resonance: its median
frequency, range, how many notes show it, its median level relative to each note's strongest peak and its median
decay in dB/s.

Choose up to 16: those seen in the most notes, with a narrow range and a high level. Write them into a table, one
per line: frequency in Hz, decay in dB/s, gain in dB.

```text
# Hz   dB/s  dB
190    194   12
230    162   12
270    143   12
595    103   12
```

Take the frequency and decay from the group's medians, rounded. The decay is measured over 120 ms and is only
rough; keep it within the range the other resonances show unless the recordings clearly ring longer or shorter.

Notes taken from pieces with `extract-notes` rarely give resonances: other notes sound between their partials, and
their peaks recur across notes just as resonances do. Two signs tell them apart. They decay as slowly as strings,
under about 60 dB/s, or as fast as a damper cuts them; and their frequencies fall on the notes of the piece's tuning,
within the 5 Hz steps `body-peaks` takes. When most groups show either, take the resonances of a similar instrument's
soundboard instead, such as one in [examples/](examples), and keep the levels fitted to the recordings.

### 4. Set the gains

The tools cannot measure the gains, as they depend on how the app renders the strings. Start every resonance at 10
to 12 dB and adjust by ear, comparing the app with the recordings:

- a resonance whose knock rings too loud or too long after the pluck, or that makes the notes near it boom, needs
  less gain; one the recordings show clearly but the app barely does needs more;
- groups with a higher level in `cluster-peaks` usually need higher gains.

Write the table into the soundboard, and check it:

```sh
python3 tools/set-resonances.py "My Harpsichord.soundboard" resonances.txt
python3 tools/check-soundboard.py "My Harpsichord.soundboard"
```

Then move the resonances off the strings of the voicing the soundboard is played with. A resonance within a
bandwidth or so of a string's fundamental, or of its second partial, lifts that one note by up to its gain: levelling
its plucking force makes its attack as loud as its neighbours', but its ring stays louder. `clear-resonances.py`
moves each resonance closer than 1.5 bandwidths to such a pitch into the middle of the nearer gap between the pitches
either side, keeping its decay and gain:

```sh
python3 tools/clear-resonances.py "My Harpsichord.soundboard" "My Harpsichord.voicing"
```

It prints each resonance's nearest pitch before and after. Second partials lie an octave above the strings, near
other strings' fundamentals, and third partials near the same note grid too, so the gaps between the notes are the
only clear places. Below about 300 Hz they are narrow: a semitone there is 8–15 Hz wide, while a resonance's bandwidth
is 2.5–7 Hz, so even in the middle of a gap a strong low resonance still lifts the notes either side by 10 dB or
more. Lower the gain of such a resonance until those notes stand no more than about 5 dB above their neighbours; a
gain of 15–17 dB, against 23–25 dB, does that for typical low resonances.

The voicing is the app's `.voicing` document; the tool reads only its strings' names and frequencies. Run it again
whenever the soundboard is to be played in another tuning or at another pitch.

### 5. Listen and iterate

Import the file in the app's Soundboards window and play a voicing with it. Change the table or the levels, run
`set-resonances.py` again, and import again: the same `id` replaces the soundboard everywhere it is used.

What to listen for:

- **A single note too loud.** A resonance near a string's fundamental makes that note's ring louder than its
  neighbours' even when its plucking force is levelled. Run `clear-resonances.py`, or lower the resonance's gain.
- **Too much or too little knock.** Scale all gains together.
- **Too bright or too dull.** Lower or raise the top few bands of both channels together.
- **A lopsided stereo image.** The left and right curves differ by more than a few dB over a wide range; bring them
  closer.

## Tools

| Tool | What it does |
| --- | --- |
| [tools/ExtractNotes.swift](tools/ExtractNotes.swift) | Finds well-isolated notes in a recording of a piece and writes each, with an index. |
| [tools/FitSoundboard.swift](tools/FitSoundboard.swift) | Fits the body levels to single-note recordings, reports how well, and writes a `.soundboard` file. |
| [tools/BodyPeaks.swift](tools/BodyPeaks.swift) | Lists the peaks between a note's partials right after its pluck or release. |
| [tools/cluster-peaks.py](tools/cluster-peaks.py) | Groups the peaks of many notes into candidate resonances. |
| [tools/set-resonances.py](tools/set-resonances.py) | Writes a table of resonances into a `.soundboard` file. |
| [tools/clear-resonances.py](tools/clear-resonances.py) | Moves resonances off a voicing's string pitches, into the gaps between them. |
| [tools/check-soundboard.py](tools/check-soundboard.py) | Checks `.soundboard` files as the app does, and prints their levels and resonances. |

Each tool's header describes its method and options in detail.

## Examples

[examples/](examples) holds the app's built-in soundboards, as the app exports them: Flemish, Florentine and
Neapolitan. They are a starting point to edit by hand; give an edited copy its own `id` and `name`.
