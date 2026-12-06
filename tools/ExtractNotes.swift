// Finds well-isolated notes in a harpsichord recording and writes them as AIFF files plus an index.
//
//   swiftc -O tools/ExtractNotes.swift -o bin/extract-notes
//   bin/extract-notes recording.m4a extracted [--until seconds] [--solo] [--reference A4]
//
// --solo is for sparse passages: every note is written, cut where the next note starts.
// --reference fixes A4 in Hz instead of fitting it: the grid has both spellings of two black keys, so a
// reference a meantone semitone off can fit most notes too.
//
// Notes are named in scientific pitch (A4 = the fitted reference, between 395 and 445 Hz) on a quarter-comma meantone
// grid, as "A4_012.40.aiff" for an A4 plucked 12.40 s in; each file starts 100 ms before the onset. index.tsv lists
// per note its file, onset, name, measured f0, cents off the grid, duration, the share of the spectrum its partials
// explain, the notes overlapping it and which of its partials collide with theirs. tools/FitSoundboard.swift takes
// the index with --index.

import AVFoundation
import Accelerate

let arguments = CommandLine.arguments
let inputURL = URL(fileURLWithPath: arguments[1])
let outputURL = URL(fileURLWithPath: arguments[2], isDirectory: true)

let input = try AVAudioFile(forReading: inputURL)
let sampleRate = input.processingFormat.sampleRate
let until = arguments.firstIndex(of: "--until").map { Double(arguments[$0 + 1])! }
let fixedReference = arguments.firstIndex(of: "--reference").map { Double(arguments[$0 + 1])! }
let frames = min(input.length, until.map { AVAudioFramePosition($0 * sampleRate) } ?? input.length)
let buffer = AVAudioPCMBuffer(pcmFormat: input.processingFormat, frameCapacity: AVAudioFrameCount(frames))!
try input.read(into: buffer, frameCount: AVAudioFrameCount(frames))
let sampleCount = Int(buffer.frameLength)
let channels = (0..<2).map { Array(UnsafeBufferPointer(start: buffer.floatChannelData![$0], count: sampleCount)) }
let mono = (0..<sampleCount).map { 0.5 * (channels[0][$0] + channels[1][$0]) }

func seconds(_ s: Double) -> Int { Int(s * sampleRate) }

// MARK: - Spectra

struct Analyzer {
    let length: Int
    let size: Int
    let window: [Float]
    let dft: vDSP.DiscreteFourierTransform<Float>
    let scale: Float

    init(length: Int, size: Int) {
        self.length = length
        self.size = size
        window = vDSP.window(ofType: Float.self, usingSequence: .hanningDenormalized, count: length, isHalfWindow: false)
        dft = try! vDSP.DiscreteFourierTransform(previous: nil, count: size, direction: .forward,
                                                 transformType: .complexComplex, ofType: Float.self)
        scale = 2 / window.reduce(0, +)
    }

    var binHz: Double { sampleRate / Double(size) }

    /// Magnitudes scaled so that a sine of amplitude a peaks at a.
    func magnitudes(_ x: [Float], start: Int) -> [Float] {
        var real = [Float](repeating: 0, count: size)
        for i in 0..<length where start + i >= 0 && start + i < x.count { real[i] = x[start + i] * window[i] }
        let imaginary = [Float](repeating: 0, count: size)
        var outReal = [Float](repeating: 0, count: size), outImaginary = [Float](repeating: 0, count: size)
        dft.transform(inputReal: real, inputImaginary: imaginary, outputReal: &outReal, outputImaginary: &outImaginary)
        var result = [Float](repeating: 0, count: size / 2)
        for b in 0..<(size / 2) {
            let re: Float = outReal[b], im: Float = outImaginary[b]
            result[b] = (re * re + im * im).squareRoot() * scale
        }
        return result
    }
}

// MARK: - Onsets

let stft = Analyzer(length: 2048, size: 2048)
let hop = 256
let fluxTopBin = Int(8000 / stft.binHz)
var flux: [Float] = []
var previous = [Float](repeating: 0, count: fluxTopBin)
var frame = 0
while frame * hop + stft.length <= sampleCount {
    let m = stft.magnitudes(mono, start: frame * hop)
    var f: Float = 0
    for b in 2..<fluxTopBin {
        let v = log(1 + 1000 * m[b])
        f += max(0, v - previous[b])
        previous[b] = v
    }
    flux.append(f)
    frame += 1
}
let meanFlux = flux.reduce(0, +) / Float(flux.count)

// Sharpens a flux peak to the block where high-passed energy jumps the most.
func refineOnset(_ guess: Int) -> Int {
    let block = 64
    func energy(_ start: Int) -> Float {
        var e: Float = 0
        for i in max(2, start)..<min(sampleCount, start + block) {
            let d = mono[i] - 2 * mono[i - 1] + mono[i - 2]
            e += d * d
        }
        return e + 1e-12
    }
    var best = guess, bestRatio: Float = 0
    var s = guess - 3 * hop
    while s < guess + 2 * hop {
        let ratio = energy(s) / energy(s - block)
        if ratio > bestRatio { bestRatio = ratio; best = s }
        s += block / 2
    }
    return max(0, best)
}

var onsets: [Int] = []
for t in 1..<(flux.count - 1) {
    let lo = max(0, t - 4), hi = min(flux.count - 1, t + 4)
    guard flux[t] == flux[lo...hi].max()! else { continue }
    let neighbourhood = flux[max(0, t - 40)...min(flux.count - 1, t + 40)].sorted()
    let median = neighbourhood[neighbourhood.count / 2]
    if flux[t] > 1.5 * median + 0.5 * meanFlux {
        onsets.append(refineOnset(t * hop + stft.length / 2 - hop / 2))
    }
}
print("\(onsets.count) onsets in \(String(format: "%.1f", Double(sampleCount) / sampleRate)) s")

// MARK: - Pitches at each onset

let spectrum = Analyzer(length: 8192, size: 32768)
let binHz = spectrum.binHz
let nominalInharmonicity = 2e-5

func partialFrequency(_ f0: Double, _ k: Int) -> Double {
    let kk = Double(k)
    return kk * f0 * (1 + nominalInharmonicity * kk * kk).squareRoot()
}

func peak(_ s: [Float], near f: Double, cents: Double) -> Int {
    let tolerance = max(2.0, f * (pow(2, cents / 1200) - 1) / binHz)
    let center = f / binHz
    let lo = max(1, Int(center - tolerance)), hi = min(s.count - 2, Int(center + tolerance) + 1)
    var best = lo
    for b in lo...hi where s[b] > s[best] { best = b }
    return best
}

// Normalizing by sqrt(harmonic count) scores the octave below and the octave above equally
// when partials are of similar strength, so neither is preferred by construction.
func salience(_ s: [Float], _ f0: Double) -> Double {
    let count = max(1, min(20, Int(5000 / f0)))
    var sum = 0.0
    for k in 1...count { sum += Double(s[peak(s, near: partialFrequency(f0, k), cents: 12)]).squareRoot() }
    return sum / Double(count).squareRoot()
}

let candidates: [Double] = stride(from: 0.0, through: 1200 * log2(1400.0 / 40), by: 3).map { 40 * pow(2, $0 / 1200) }

struct Note {
    var onset: Int
    var f0: Double
    var salience: Double
    var name = ""
    var cents = 0.0
    var end = 0
    var explained = 0.0
    var overlapping: [String] = []
    var colliding: [Int] = []
}

var notes: [Note] = []
var afterSpectra: [Int: [Float]] = [:]
for onset in onsets {
    let before = spectrum.magnitudes(mono, start: onset - seconds(0.01) - spectrum.length)
    let after = spectrum.magnitudes(mono, start: onset + seconds(0.015))
    afterSpectra[onset] = after
    var fresh = zip(after, before).map { max(0, $0 - $1) }
    var first = 0.0
    var rejected: [Double] = []
    var found = 0
    for _ in 0..<12 where found < 6 {
        var best = candidates[0], bestScore = 0.0
        for f in candidates where !rejected.contains(where: { abs(1200 * log2(f / $0)) < 50 }) {
            let score = salience(fresh, f)
            if score > bestScore { bestScore = score; best = f }
        }
        for c in stride(from: -3.0, through: 3, by: 0.5) {
            let f = best * pow(2, c / 1200)
            let score = salience(fresh, f)
            if score > bestScore { bestScore = score; best = f }
        }
        // Harmonic sums also score a fraction of the true pitch; move up while the partials that
        // only the fraction has are missing.
        for divisor in [2, 3] {
            while best * Double(divisor) < 1400 {
                var own = 0.0, shared = 0.0
                for k in 1...(4 * divisor) {
                    let v = Double(fresh[peak(fresh, near: partialFrequency(best, k), cents: 12)]).squareRoot()
                    if k % divisor == 0 { shared += v / 4 } else { own += v / Double(4 * divisor - 4) }
                }
                guard own < 0.5 * shared else { break }
                best *= Double(divisor)
                bestScore = salience(fresh, best)
            }
        }
        // Chords also score the common subharmonic of their notes, which has no partial of its own at the bottom.
        let fundamental = peak(fresh, near: best, cents: 12)
        let floor = fresh[max(0, fundamental - 40)...(fundamental + 40)].sorted()[40]
        let strongest = (1...8).map { fresh[peak(fresh, near: partialFrequency(best, $0), cents: 12)] }.max()!
        guard fresh[fundamental] > 4 * floor && fresh[fundamental] > 0.03 * strongest else {
            rejected.append(best)
            continue
        }
        if first == 0 { first = bestScore }
        guard bestScore > 0.4 * first else { break }
        found += 1
        // A note mostly present before the onset is an old one leaking through the subtraction.
        let count = max(1, min(20, Int(5000 / best)))
        var freshSum: Float = 0, afterSum: Float = 0
        for k in 1...count {
            let b = peak(after, near: partialFrequency(best, k), cents: 12)
            freshSum += fresh[b]
            afterSum += after[b]
        }
        if freshSum > 0.3 * afterSum { notes.append(Note(onset: onset, f0: best, salience: bestScore)) }
        for k in 1...max(1, Int(8000 / best)) {
            let b = peak(fresh, near: partialFrequency(best, k), cents: 12)
            for i in max(0, b - 8)...min(fresh.count - 1, b + 8) { fresh[i] = 0 }
        }
    }
}
print("\(notes.count) notes detected")

// Measured fundamental: weighted median of f_k / k over the first partials, which stiffness barely shifts.
func measureFundamental(_ s: [Float], around f0: Double) -> Double {
    var estimates: [(Double, Float)] = []
    for k in 1...8 where partialFrequency(f0, k) < 8000 {
        let b = peak(s, near: partialFrequency(f0, k), cents: 12)
        let a = log(s[b - 1] + 1e-12), c = log(s[b] + 1e-12), d = log(s[b + 1] + 1e-12)
        let denominator = a - 2 * c + d
        let offset = denominator < 0 ? 0.5 * (a - d) / denominator : 0
        estimates.append(((Double(b) + Double(offset)) * binHz / Double(k), s[b]))
    }
    estimates.sort { $0.0 < $1.0 }
    let half = estimates.map(\.1).reduce(0, +) / 2
    var running: Float = 0
    for (f, w) in estimates {
        running += w
        if running >= half { return f }
    }
    return f0
}
for i in notes.indices { notes[i].f0 = measureFundamental(afterSpectra[notes[i].onset]!, around: notes[i].f0) }

// MARK: - Meantone naming

let fifth = 1200 * log2(1.5) - 1200 * log2(81.0 / 80) / 4
let pitchClasses: [(String, Int)] = [("Eb", -3), ("Bb", -2), ("F", -1), ("C", 0), ("G", 1), ("D", 2), ("A", 3),
                                     ("E", 4), ("B", 5), ("F#", 6), ("C#", 7), ("G#", 8), ("D#", 9), ("Ab", -4)]
func centsFromC(_ fifths: Int) -> Double {
    let c = Double(fifths) * fifth
    return c - 1200 * (c / 1200).rounded(.down)
}
let aFromC = centsFromC(3)

func nearestGrid(_ f: Double, reference a4: Double) -> (name: String, cents: Double) {
    let c4 = a4 * pow(2, -aFromC / 1200)
    let position = 1200 * log2(f / c4)
    var best = ("", 1e9)
    for octave in -4...4 {
        for (name, fifths) in pitchClasses {
            let target = centsFromC(fifths) + 1200 * Double(octave)
            if abs(position - target) < abs(best.1) { best = ("\(name)\(octave + 4)", position - target) }
        }
    }
    return best
}

var reference = fixedReference ?? 415.3
var bestCost = Double.infinity
for a4 in stride(from: 395.0, through: 445.0, by: 0.05) where fixedReference == nil {
    var cost = 0.0
    for note in notes { cost += note.salience * min(abs(nearestGrid(note.f0, reference: a4).cents), 30) }
    if cost < bestCost { bestCost = cost; reference = a4 }
}
for i in notes.indices {
    let grid = nearestGrid(notes[i].f0, reference: reference)
    notes[i].name = grid.name
    notes[i].cents = grid.cents
}
print(String(format: "reference A4 = %.2f Hz (%.0f cents re 440)", reference, 1200 * log2(reference / 440)))

// MARK: - Durations, overlaps and collisions

func collides(_ a: Note, _ k: Int, with b: Note, upTo maxPartial: Int) -> Bool {
    let f = partialFrequency(a.f0, k)
    let tolerance = 4 + 0.001 * f
    return (1...maxPartial).contains { abs(partialFrequency(b.f0, $0) - f) < tolerance }
}

let trackLength = 2048
let trackWindow = vDSP.window(ofType: Float.self, usingSequence: .hanningDenormalized, count: trackLength, isHalfWindow: false)
func level(_ note: Note, partials: [Int], at start: Int) -> Double {
    var energy = 0.0
    for k in partials {
        let f = partialFrequency(note.f0, k)
        var re = 0.0, im = 0.0
        for i in 0..<trackLength where start + i < sampleCount {
            let phase = 2 * Double.pi * f * Double(start + i) / sampleRate
            let x = Double(mono[start + i] * trackWindow[i])
            re += x * cos(phase)
            im += x * sin(phase)
        }
        energy += re * re + im * im
    }
    return energy
}

let maxDuration = seconds(4)
let trackHop = seconds(0.02)
for i in notes.indices {
    let note = notes[i]
    // A later note on one of the first partials takes over the bins the fits rely on.
    let takeover = notes.filter { other in
        other.onset > note.onset && (1...4).contains { collides(note, $0, with: other, upTo: 8) }
    }.map(\.onset).min() ?? Int.max
    var end = min(note.onset + maxDuration, takeover, sampleCount - trackLength)
    let earlier = notes.filter { $0.onset < note.onset && $0.onset > note.onset - maxDuration }
    let clean = (1...6).filter { k in !earlier.contains { collides(note, k, with: $0, upTo: 40) } }
    // Dampers cut the level far faster than the natural decay of a few dB per 100 ms.
    if !clean.isEmpty {
        var history: [Double] = []
        var t = note.onset + seconds(0.03)
        while t < end {
            let db = 10 * log10(level(note, partials: clean, at: t) + 1e-20)
            if history.count >= 5, db < history.suffix(5).max()! - 12 { end = t; break }
            history.append(db)
            t += trackHop
        }
    }
    notes[i].end = end
}

let collisionWindow = seconds(1)
for i in notes.indices {
    let note = notes[i]
    let windowEnd = note.onset + min(note.end - note.onset, collisionWindow)
    let others = notes.indices.filter { $0 != i && notes[$0].onset < windowEnd && notes[$0].end > note.onset }
    notes[i].overlapping = others.map { notes[$0].name }
    var colliding: [Int] = []
    for k in 1...40 where partialFrequency(note.f0, k) < 12000 {
        if others.contains(where: { collides(note, k, with: notes[$0], upTo: Int(12000 / notes[$0].f0)) }) { colliding.append(k) }
    }
    notes[i].colliding = colliding

    // Share of the spectrum just after the onset that lies on this note's partials.
    let after = afterSpectra[note.onset]!
    var onPartials = Set<Int>()
    for k in 1...40 where partialFrequency(note.f0, k) < 12000 {
        let b = peak(after, near: partialFrequency(note.f0, k), cents: 15)
        for j in max(0, b - 8)...min(after.count - 1, b + 8) { onPartials.insert(j) }
    }
    var total = 0.0, explained = 0.0
    for b in Int(30 / binHz)..<Int(12000 / binHz) {
        let e = Double(after[b] * after[b])
        total += e
        if onPartials.contains(b) { explained += e }
    }
    notes[i].explained = explained / total
}

// MARK: - Export

try FileManager.default.createDirectory(at: outputURL, withIntermediateDirectories: true)
let preRoll = seconds(0.1)
let settings: [String: Any] = [
    AVFormatIDKey: kAudioFormatLinearPCM, AVSampleRateKey: sampleRate, AVNumberOfChannelsKey: 2,
    AVLinearPCMBitDepthKey: 24, AVLinearPCMIsFloatKey: false, AVLinearPCMIsBigEndianKey: true,
]
let format = AVAudioFormat(standardFormatWithSampleRate: sampleRate, channels: 2)!

func score(_ note: Note) -> Double { note.explained * min(1, Double(note.end - note.onset) / Double(seconds(1.5))) }

var replucks: [Int: [Int]] = [:]   // by onset of the first pluck: delays of further plucks of the same key
let chosen: [Note]
if arguments.contains("--solo") {
    // The same pitch plucked again within 150 ms is the same key (another register's jack), not a new note.
    var merged: [Note] = []
    for note in notes.filter({ abs($0.cents) <= 12 && $0.explained >= 0.6 }).sorted(by: { $0.onset < $1.onset }) {
        if let i = merged.lastIndex(where: { $0.name == note.name && note.onset - $0.onset < seconds(0.15) }) {
            replucks[merged[i].onset, default: []].append(note.onset - merged[i].onset)
            merged[i].end = max(merged[i].end, note.end)
        } else {
            merged.append(note)
        }
    }
    chosen = merged.map { note in
        var cut = note
        cut.end = min(note.end, merged.map(\.onset).filter { $0 > note.onset }.min() ?? note.end)
        return cut
    }
} else {
    let eligible = notes.filter { abs($0.cents) <= 12 && $0.explained >= 0.6 && $0.end - $0.onset >= seconds(0.4) }
    chosen = Dictionary(grouping: eligible, by: \.name).values.flatMap { $0.sorted { score($0) > score($1) }.prefix(3) }
        .sorted { $0.f0 < $1.f0 }
}

var index = "# reference A4 \(String(format: "%.2f", reference)) Hz, quarter-comma meantone, scientific octave numbers\n"
index += "file\tonset s\tnote\tf0 Hz\tcents re grid\tduration s\texplained %\toverlapping notes\tcolliding partials\tre-plucks ms\n"
let fade = seconds(0.01)
for note in chosen {
    let start = max(0, note.onset - preRoll)
    let frames = note.end - start
    let name = "\(note.name)_\(String(format: "%06.2f", Double(note.onset) / sampleRate)).aiff"
    let out = AVAudioPCMBuffer(pcmFormat: format, frameCapacity: AVAudioFrameCount(frames))!
    out.frameLength = AVAudioFrameCount(frames)
    for c in 0..<2 {
        for i in 0..<frames {
            let gain = i < frames - fade ? 1 : 0.5 + 0.5 * cos(Float.pi * Float(i - (frames - fade)) / Float(fade))
            out.floatChannelData![c][i] = channels[c][start + i] * gain
        }
    }
    let file = try AVAudioFile(forWriting: outputURL.appendingPathComponent(name), settings: settings,
                               commonFormat: .pcmFormatFloat32, interleaved: false)
    try file.write(from: out)
    index += [name, String(format: "%.3f", Double(note.onset) / sampleRate), note.name, String(format: "%.2f", note.f0),
              String(format: "%+.1f", note.cents), String(format: "%.2f", Double(note.end - note.onset) / sampleRate),
              String(format: "%.0f", 100 * note.explained), note.overlapping.joined(separator: " "),
              note.colliding.map(String.init).joined(separator: " "),
              (replucks[note.onset] ?? []).map { String(format: "%.0f", Double($0) / sampleRate * 1000) }.joined(separator: " ")]
        .joined(separator: "\t") + "\n"
}
try index.write(to: outputURL.appendingPathComponent("index.tsv"), atomically: true, encoding: .utf8)
print("\(chosen.count) notes written to \(outputURL.path)")

// MARK: - Tuning report

print("\npitch class   notes  median cents re quarter-comma grid")
for (name, _) in pitchClasses {
    let mine = notes.filter { String($0.name.dropLast()) == name && $0.salience > 0 }.map(\.cents).sorted()
    guard !mine.isEmpty else { continue }
    print("\(name.padding(toLength: 12, withPad: " ", startingAt: 0)) \(String(format: "%6d  %+6.1f", mine.count, mine[mine.count / 2]))")
}
