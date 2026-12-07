// Fits a soundboard's body levels to recorded notes: how loud the instrument sounds at each frequency, per
// microphone channel, once the strings themselves are accounted for.
//
// Each partial of each note is shifted to baseband, band-limited and decimated, then decomposed with ESPRIT into a
// few damped sinusoids, giving per-component frequency, decay and complex amplitude. The partials' levels, brought
// back to the onset with the app's partial envelope and with the ideal string's 1/n slope removed, are fitted by
// per-note levels, a per-note plucking-point comb and a smooth per-channel curve of raised-cosine bands over log
// frequency, 100 Hz to 15 kHz. Leave-one-note-out validation compares curves of several band counts against a
// flat body.
//
//   swiftc -O tools/FitSoundboard.swift -o bin/fit-soundboard
//   bin/fit-soundboard notes/*.wav                                   # analysis and validation report
//   bin/fit-soundboard --emit --name "My Harpsichord" --id com.example.my-harpsichord notes/*.wav > My.soundboard
//   bin/fit-soundboard --emit --name "My Harpsichord" --id com.example.my-harpsichord \
//       --index extracted/index.tsv extracted/A4_012.40.aiff extracted/D4_015.84.aiff > My.soundboard
//
// Notes are stereo audio files of single plucked notes, all at the same sample rate. Each file's name starts with its
// note in scientific pitch, as "A4.wav", "C#3 take 2.wav" or "Bb2.aiff", taken in equal temperament at --a4 Hz
// (default 440) as a first guess of its fundamental, which must lie within 3% of it.
//
// --emit writes a .soundboard file (version 1) with the fitted levels and no resonances to standard output; --name
//        and --id name it, --bands sets the number of bands per channel (default 12).
// --index takes the fundamentals from an ExtractNotes index instead of the file names.
// --iron  takes the partial envelope of iron strings instead of brass.
// Progress goes to standard error.

import Accelerate
import AVFoundation
import Foundation

var arguments = Array(CommandLine.arguments.dropFirst())
func option(_ name: String) -> String? {
    guard let i = arguments.firstIndex(of: name) else { return nil }
    defer { arguments.removeSubrange(i...(i + 1)) }
    return arguments[i + 1]
}
func flag(_ name: String) -> Bool {
    defer { arguments.removeAll { $0 == name } }
    return arguments.contains(name)
}
let emit = flag("--emit")
let iron = flag("--iron")
let soundboardName = option("--name") ?? "Fitted Soundboard"
let soundboardID = option("--id") ?? UUID().uuidString
let bodyBands = option("--bands").map { Int($0)! } ?? 12
let a4 = option("--a4").map { Double($0)! } ?? 440
let indexPath = option("--index")
let paths = arguments

// All samples must share the first one's rate.
let sampleRate = try! AVAudioFile(forReading: URL(fileURLWithPath: paths[0])).fileFormat.sampleRate
// Energy envelope of one partial relative to its onset amplitude, as the app renders it. Must match the app.
func modelEnvelope(_ f: Double, at t: Double) -> Double {
    let level = min(12.25, 11.5 * log2(f / 810))
    let ratio = pow(10, (level < 0 ? min(level, -3) : max(level, 3)) / 20)
    let kHz = f / 1000
    let (s, q) = iron ? ((1.058, 0.438, 0.029), (1.589, 0.987, 0.0946)) : ((0.95, 0.60, 0.018), (1.35, 1.35, 0.0675))
    let slow = exp(-(s.0 + s.1 * kHz.squareRoot() + s.2 * kHz * kHz) * t) / (1 + ratio * ratio).squareRoot()
    let fast = ratio * exp(-(q.0 + q.1 * kHz.squareRoot() + q.2 * kHz * kHz) * t) / (1 + ratio * ratio).squareRoot()
    return (slow * slow + fast * fast).squareRoot()
}
// Levels are compared 100 ms after the onset, where every note's analysis window has started,
// so fast components are never extrapolated back to the onset.
let referenceTime = 0.1

// MARK: - Complex numbers

struct Complex {
    var re: Double, im: Double
    init(_ re: Double, _ im: Double = 0) { self.re = re; self.im = im }
    static func expi(_ phase: Double) -> Complex { Complex(cos(phase), sin(phase)) }
    static func exp(_ z: Complex) -> Complex { Foundation.exp(z.re) * expi(z.im) }
    var conj: Complex { Complex(re, -im) }
    var abs2: Double { re * re + im * im }
    var abs: Double { abs2.squareRoot() }
    var log: Complex { Complex(Foundation.log(abs), atan2(im, re)) }
    static func + (a: Complex, b: Complex) -> Complex { Complex(a.re + b.re, a.im + b.im) }
    static func - (a: Complex, b: Complex) -> Complex { Complex(a.re - b.re, a.im - b.im) }
    static func * (a: Complex, b: Complex) -> Complex { Complex(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re) }
    static func * (a: Double, b: Complex) -> Complex { Complex(a * b.re, a * b.im) }
    static func / (a: Complex, b: Complex) -> Complex { let d = b.abs2; return Complex((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d) }
    static func += (a: inout Complex, b: Complex) { a = a + b }
}

// MARK: - Linear algebra

/// Solves (AᵀA + λI) x = Aᵀb by Cholesky, given the normal matrix and right-hand side.
func solveNormal(_ ata: [Double], _ atb: [Double], ridge: Double) -> [Double] {
    let n = atb.count
    var l = ata
    for i in 0..<n { l[i * n + i] += ridge }
    for j in 0..<n {
        var d = l[j * n + j]
        for k in 0..<j { d -= l[j * n + k] * l[j * n + k] }
        let ljj = max(d, 1e-300).squareRoot()
        l[j * n + j] = ljj
        for i in (j + 1)..<n {
            var s = l[i * n + j]
            for k in 0..<j { s -= l[i * n + k] * l[j * n + k] }
            l[i * n + j] = s / ljj
        }
    }
    var y = atb
    for i in 0..<n { for k in 0..<i { y[i] -= l[i * n + k] * y[k] }; y[i] /= l[i * n + i] }
    for i in stride(from: n - 1, through: 0, by: -1) { for k in (i + 1)..<n { y[i] -= l[k * n + i] * y[k] }; y[i] /= l[i * n + i] }
    return y
}

/// Solves A X = B for small complex systems by Gaussian elimination with partial pivoting.
/// A is n×n and B is n×m, both row-major.
func complexSolve(_ a: [Complex], _ b: [Complex], n: Int, m: Int) -> [Complex] {
    var a = a, b = b
    for col in 0..<n {
        let pivot = (col..<n).max { a[$0 * n + col].abs2 < a[$1 * n + col].abs2 }!
        if pivot != col {
            for j in 0..<n { a.swapAt(col * n + j, pivot * n + j) }
            for j in 0..<m { b.swapAt(col * m + j, pivot * m + j) }
        }
        for row in (col + 1)..<n {
            let factor = a[row * n + col] / a[col * n + col]
            for j in col..<n { a[row * n + j] = a[row * n + j] - factor * a[col * n + j] }
            for j in 0..<m { b[row * m + j] = b[row * m + j] - factor * b[col * m + j] }
        }
    }
    var x = [Complex](repeating: Complex(0), count: n * m)
    for j in 0..<m {
        for row in stride(from: n - 1, through: 0, by: -1) {
            var s = b[row * m + j]
            for k in (row + 1)..<n { s = s - a[row * n + k] * x[k * m + j] }
            x[row * m + j] = s / a[row * n + row]
        }
    }
    return x
}

/// Eigenvectors of a Hermitian matrix given column-major, ordered by descending eigenvalue.
func hermitianEigenvectors(_ matrix: [Complex], size n: Int) -> (values: [Double], vectors: [[Complex]]) {
    var a = matrix.map { __CLPK_doublecomplex(r: $0.re, i: $0.im) }
    var jobz = CChar(UInt8(ascii: "V")), uplo = CChar(UInt8(ascii: "U"))
    var size = __CLPK_integer(n), lda = __CLPK_integer(n), info = __CLPK_integer(0)
    var values = [Double](repeating: 0, count: n)
    var rwork = [Double](repeating: 0, count: max(1, 3 * n - 2))
    var lwork = __CLPK_integer(-1)
    var query = __CLPK_doublecomplex()
    zheev_(&jobz, &uplo, &size, &a, &lda, &values, &query, &lwork, &rwork, &info)
    lwork = __CLPK_integer(query.r)
    var work = [__CLPK_doublecomplex](repeating: __CLPK_doublecomplex(), count: Int(lwork))
    zheev_(&jobz, &uplo, &size, &a, &lda, &values, &work, &lwork, &rwork, &info)
    let order = (0..<n).sorted { values[$0] > values[$1] }
    return (order.map { values[$0] }, order.map { m in (0..<n).map { Complex(a[m * n + $0].r, a[m * n + $0].i) } })
}

/// Eigenvalues of a small general complex matrix given column-major.
func eigenvalues(_ matrix: [Complex], size n: Int) -> [Complex] {
    // A singular fit gives NaNs, which LAPACK rejects with messages on standard output, into the emitted file.
    guard matrix.allSatisfy({ $0.re.isFinite && $0.im.isFinite }) else { return [] }
    var a = matrix.map { __CLPK_doublecomplex(r: $0.re, i: $0.im) }
    var jobvl = CChar(UInt8(ascii: "N")), jobvr = CChar(UInt8(ascii: "N"))
    var size = __CLPK_integer(n), lda = __CLPK_integer(n), info = __CLPK_integer(0)
    var ldvl = __CLPK_integer(1), ldvr = __CLPK_integer(1)
    var w = [__CLPK_doublecomplex](repeating: __CLPK_doublecomplex(), count: n)
    var vl = __CLPK_doublecomplex(), vr = __CLPK_doublecomplex()
    var lwork = __CLPK_integer(max(1, 4 * n))
    var work = [__CLPK_doublecomplex](repeating: __CLPK_doublecomplex(), count: Int(lwork))
    var rwork = [Double](repeating: 0, count: 2 * n)
    zgeev_(&jobvl, &jobvr, &size, &a, &lda, &w, &vl, &ldvl, &vr, &ldvr, &work, &lwork, &rwork, &info)
    return w.map { Complex($0.r, $0.i) }
}

// MARK: - Loading and locating partials

/// The equal-tempered frequency of the note a file name starts with, in scientific pitch.
func nominalFrequency(_ name: String) -> Double {
    let semitones: [Character: Int] = ["C": 0, "D": 2, "E": 4, "F": 5, "G": 7, "A": 9, "B": 11]
    var chars = Array(name)
    var semitone = semitones[chars.removeFirst()]!
    if chars.first == "#" { semitone += 1; chars.removeFirst() }
    if chars.first == "b" { semitone -= 1; chars.removeFirst() }
    let octave = Int(String(chars.prefix { $0.isNumber }))!
    return a4 * pow(2, Double(12 * octave + semitone - 57) / 12)
}

func loadChannels(_ path: String) -> [[Double]] {
    let file = try! AVAudioFile(forReading: URL(fileURLWithPath: path))
    let buffer = AVAudioPCMBuffer(pcmFormat: file.processingFormat, frameCapacity: AVAudioFrameCount(file.length))!
    try! file.read(into: buffer)
    return (0..<Int(buffer.format.channelCount)).map { c in
        (0..<Int(buffer.frameLength)).map { Double(buffer.floatChannelData![c][$0]) }
    }
}

func findOnset(_ channels: [[Double]]) -> Int {
    let peak = channels.map { $0.map(Swift.abs).max()! }.max()!
    return (0..<channels[0].count).first { i in channels.contains { Swift.abs($0[i]) > peak * 0.1 } }!
}

/// Partial frequencies from peaks of the summed channel power, following a stiff-string series.
func locatePartials(_ channels: [[Double]], onset: Int, nominal: Double, maxFrequency: Double, label: String) -> [Double] {
    // One zero-padded FFT of the Hann-windowed onset instead of a DFT per probed frequency: bins of 0.17 Hz.
    let length = min(32768, channels[0].count - onset)
    let log2Size = 18, size = 1 << log2Size, binWidth = sampleRate / Double(size)
    let setup = vDSP_create_fftsetupD(vDSP_Length(log2Size), FFTRadix(kFFTRadix2))!
    defer { vDSP_destroy_fftsetupD(setup) }
    var spectrum = [Double](repeating: 0, count: size / 2)
    for x in channels {
        var re = [Double](repeating: 0, count: size / 2), im = re
        for i in 0..<length {
            let v = (0.5 - 0.5 * cos(2 * .pi * Double(i) / Double(length))) * x[onset + i]
            if i % 2 == 0 { re[i / 2] = v } else { im[i / 2] = v }
        }
        re.withUnsafeMutableBufferPointer { r in
            im.withUnsafeMutableBufferPointer { m in
                var split = DSPDoubleSplitComplex(realp: r.baseAddress!, imagp: m.baseAddress!)
                vDSP_fft_zripD(setup, &split, 1, vDSP_Length(log2Size), FFTDirection(FFT_FORWARD))
            }
        }
        // zrip packs the Nyquist bin into im[0]; neither it nor DC is ever probed.
        for k in 1..<(size / 2) { spectrum[k] += (re[k] * re[k] + im[k] * im[k]) / 4 }
    }
    func power(_ f: Double) -> Double {
        let b = f / binWidth, i = Int(b), t = b - Double(i)
        return spectrum[i] * (1 - t) + spectrum[min(i + 1, size / 2 - 1)] * t
    }
    /// The strongest peak within the tolerance, between bins by a parabola through the log power.
    func refine(_ guess: Double, tolerance: Double) -> Double {
        let lo = Int((guess * (1 - tolerance) / binWidth).rounded(.up)), hi = Int(guess * (1 + tolerance) / binWidth)
        let m = (lo...hi).max { spectrum[$0] < spectrum[$1] }!
        guard m > lo, m < hi else { return Double(m) * binWidth }
        let (a, b, c) = (log(spectrum[m - 1]), log(spectrum[m]), log(spectrum[m + 1]))
        return (Double(m) + 0.5 * (a - c) / (a - 2 * b + c)) * binWidth
    }
    // The fundamental can be weak, so start from the frequency whose first 8 harmonics carry the most power.
    func harmonicPower(_ f: Double) -> Double {
        var total = 0.0
        for k in 1...8 { total += power(Double(k) * f) }
        return total
    }
    let candidates = Array(stride(from: nominal * 0.97, through: nominal * 1.03, by: 0.05))
    let start = candidates.map { ($0, harmonicPower($0)) }.max { $0.1 < $1.1 }!.0
    // f_k = k F sqrt(1 + B k²): (f_k / k)² is linear in k², refitted after each partial.
    var ideal = start, inharmonicity = 0.0
    var frequencies: [Double] = []
    while true {
        let k = Double(frequencies.count + 1)
        let guess = k * ideal * (1 + inharmonicity * k * k).squareRoot()
        if guess > maxFrequency { break }
        progress(String(format: "%@: locating partial %ld, %.0f of %.0f Hz", label, frequencies.count + 1, guess, maxFrequency))
        frequencies.append(refine(guess, tolerance: 0.003))
        guard frequencies.count >= 3 else { continue }
        let x = frequencies.indices.map { pow(Double($0 + 1), 2) }
        let y = frequencies.enumerated().map { pow($1 / Double($0 + 1), 2) }
        let mx = x.reduce(0, +) / Double(x.count), my = y.reduce(0, +) / Double(y.count)
        let slope = zip(x, y).map { ($0 - mx) * ($1 - my) }.reduce(0, +) / x.map { pow($0 - mx, 2) }.reduce(0, +)
        let intercept = my - slope * mx
        ideal = intercept.squareRoot()
        inharmonicity = max(0, slope / intercept)
    }
    return frequencies
}

// MARK: - Per-partial ESPRIT

struct Component {
    var frequency: Double    // Hz
    var decay: Double        // 1/s, amplitude
    var amplitude: Complex   // at the onset; the component is Re(amplitude * e^((-decay + i 2πf) t))
}

struct Partial {
    var number: Int
    var frequency: Double
    var components: [[Component]]   // per channel
    /// Combined level of a channel's components at time t after the onset, as an energy sum.
    func level(_ c: Int, at t: Double) -> Double {
        components[c].map { $0.amplitude.abs2 * exp(-2 * $0.decay * t) }.reduce(0, +).squareRoot()
    }
}

struct Note {
    var name: String
    var f1: Double
    var partials: [Partial]
}

/// Zero-phase band-limited baseband of x around f, decimated by `decimation`.
/// Returns samples and their times in seconds relative to the onset.
func baseband(_ x: [Double], around f: Double, cutoff: Double, taps: Int, decimation: Int,
              onset: Int, from start: Int, to end: Int) -> ([Complex], [Double]) {
    let half = taps / 2
    let kernel = (0...(2 * half)).map { j -> Double in
        let t = Double(j - half)
        let sinc: Double = t == 0 ? 2 * cutoff / sampleRate : sin(2 * Double.pi * cutoff * t / sampleRate) / (Double.pi * t)
        let x: Double = Double(j) / Double(2 * half)
        let blackman: Double = 0.42 - 0.5 * cos(2 * Double.pi * x) + 0.08 * cos(4 * Double.pi * x)
        return sinc * blackman
    }
    let gain = kernel.reduce(0, +)
    let lo = max(start, half), hi = min(end, x.count - half - 1)
    var samples: [Complex] = [], times: [Double] = []
    for center in stride(from: lo, through: hi, by: decimation) {
        var acc = Complex(0)
        for j in 0...(2 * half) {
            let i = center - half + j
            acc += (kernel[j] * x[i]) * Complex.expi(-2 * .pi * f * Double(i - onset) / sampleRate)
        }
        samples.append((1 / gain) * acc)
        times.append(Double(center - onset) / sampleRate)
    }
    return (samples, times)
}

/// ESPRIT poles (per-sample multipliers) of `order` damped complex exponentials in z.
func esprit(_ z: [Complex], order: Int) -> [Complex] {
    let n = z.count, rows = n / 3, cols = n - rows + 1
    // Covariance of the Hankel matrix, column-major.
    var covariance = [Complex](repeating: Complex(0), count: rows * rows)
    for i in 0..<rows {
        for j in i..<rows {
            var s = Complex(0)
            for k in 0..<cols { s += z[i + k] * z[j + k].conj }
            covariance[i + j * rows] = s
            covariance[j + i * rows] = s.conj
        }
    }
    let subspace = Array(hermitianEigenvectors(covariance, size: rows).vectors.prefix(order))
    // Shift invariance: U1 Φ = U2, solved in least squares via (U1ᴴU1) Φ = U1ᴴU2.
    var gram = [Complex](repeating: Complex(0), count: order * order)
    var cross = [Complex](repeating: Complex(0), count: order * order)
    for a in 0..<order {
        for b in 0..<order {
            var g = Complex(0), c = Complex(0)
            for r in 0..<(rows - 1) {
                g += subspace[a][r].conj * subspace[b][r]
                c += subspace[a][r].conj * subspace[b][r + 1]
            }
            gram[a * order + b] = g
            cross[a * order + b] = c
        }
    }
    let phi = complexSolve(gram, cross, n: order, m: order)
    let columnMajor = (0..<(order * order)).map { phi[($0 % order) * order + $0 / order] }
    return eigenvalues(columnMajor, size: order)
}

/// Least-squares complex amplitudes of exponentials e^(s t) at the given times; returns residual energy.
func fitAmplitudes(_ z: [Complex], times: [Double], exponents: [Complex]) -> ([Complex], Double) {
    let m = exponents.count
    let basis = times.map { t in exponents.map { Complex.exp(t * $0) } }
    var gram = [Complex](repeating: Complex(0), count: m * m), rhs = [Complex](repeating: Complex(0), count: m)
    for (row, value) in zip(basis, z) {
        for a in 0..<m {
            rhs[a] += row[a].conj * value
            for b in 0..<m { gram[a * m + b] += row[a].conj * row[b] }
        }
    }
    for a in 0..<m { gram[a * m + a] += Complex(1e-12 * gram[a * m + a].abs) }
    let amplitudes = complexSolve(gram, rhs, n: m, m: 1)
    var residual = 0.0
    for (row, value) in zip(basis, z) {
        var model = Complex(0)
        for a in 0..<m { model += amplitudes[a] * row[a] }
        residual += (value - model).abs2
    }
    return (amplitudes, residual)
}

func analyzePartial(_ x: [Double], frequency f: Double, f1: Double, onset: Int, maxOrder: Int) -> [Component] {
    // Keep ±0.3 f1 around the partial; the Blackman transition reaches the stopband by 0.7 f1,
    // where the neighbouring partial's band begins.
    let cutoff = 0.3 * f1
    let taps = Int(14 * sampleRate / f1)
    let decimation = max(1, Int(sampleRate / (0.8 * f1)))
    let rate = sampleRate / Double(decimation)
    let start = onset + max(Int(0.03 * sampleRate), taps / 2)
    let end = min(x.count, onset + Int(1.0 * sampleRate))
    let (z, times) = baseband(x, around: f, cutoff: cutoff, taps: taps, decimation: decimation, onset: onset, from: start, to: end)
    guard z.count >= 12 else { return [] }

    // Model order by minimum description length: 4 real parameters per component.
    var best: (score: Double, components: [Component]) = (.infinity, [])
    for order in 1...maxOrder {
        let exponents = esprit(z, order: order).map { rate * $0.log }
        let (amplitudes, residual) = fitAmplitudes(z, times: times, exponents: exponents)
        let score = Double(z.count) * Foundation.log(residual / Double(z.count) + 1e-300) + 4 * Double(order) * Foundation.log(Double(z.count))
        guard score < best.score else { continue }
        best = (score, zip(exponents, amplitudes).map { s, a in
            Component(frequency: f + s.im / (2 * .pi), decay: -s.re, amplitude: 2 * a)
        })
    }
    return best.components.filter { Swift.abs($0.frequency - f) < cutoff }
}

/// Overwrites the line on standard error, which stays free of the report or emitted code on standard output.
func progress(_ line: String) {
    FileHandle.standardError.write(("\r\u{1B}[K" + line).data(using: .utf8)!)
}

func analyzeNote(_ path: String, maxFrequency: Double, maxOrder: Int, label: String) -> Note {
    let name = URL(fileURLWithPath: path).deletingPathExtension().lastPathComponent
    let channels = loadChannels(path)
    let nominal = indexedPitches[URL(fileURLWithPath: path).lastPathComponent]
    // ExtractNotes puts the onset 100 ms in, often over the previous note's tail.
    let skip = nominal == nil ? 0 : Int(0.098 * sampleRate)
    let onset = skip + findOnset(channels.map { Array($0[skip...]) })
    let frequencies = locatePartials(channels, onset: onset, nominal: nominal ?? nominalFrequency(name), maxFrequency: maxFrequency, label: "\(label) \(name)")
    let partials = frequencies.enumerated().map { (k, f) in
        progress("\(label) \(name): analysing partial \(k + 1) of \(frequencies.count)")
        return Partial(number: k + 1, frequency: f, components: channels.map {
            analyzePartial($0, frequency: f, f1: frequencies[0], onset: onset, maxOrder: maxOrder)
        })
    }
    return Note(name: name, f1: frequencies[0], partials: partials)
}

/// Energy of the signal left after subtracting all components, relative to the signal, per time window.
func residualReport(_ path: String, _ note: Note) -> String {
    let channels = loadChannels(path)
    let onset = findOnset(channels)
    let windows: [(String, Double, Double)] = [("0-50ms", 0, 0.05), ("50-100ms", 0.05, 0.1), ("100-300ms", 0.1, 0.3)]
    return (0..<2).map { c in
        var signal = [Double](repeating: 0, count: windows.count), left = signal
        let components = note.partials.flatMap { $0.components[c] }
        for i in 0..<Int(0.3 * sampleRate) where onset + i < channels[c].count {
            let t = Double(i) / sampleRate
            var model = 0.0
            for p in components {
                let e = exp(-p.decay * t), phase = 2 * .pi * p.frequency * t
                model += e * (p.amplitude.re * cos(phase) - p.amplitude.im * sin(phase))
            }
            let w = windows.firstIndex { t >= $0.1 && t < $0.2 }!
            signal[w] += pow(channels[c][onset + i], 2)
            left[w] += pow(channels[c][onset + i] - model, 2)
        }
        return (c == 0 ? "L " : "R ") + windows.indices.map {
            String(format: "%@ %5.1f dB", windows[$0].0, 10 * log10(left[$0] / signal[$0]))
        }.joined(separator: "  ")
    }.joined(separator: "   ")
}

// MARK: - Body level fit

struct LevelPoint { var note: Int; var number: Int; var frequency: Double; var channel: Int; var db: Double }

/// Partial levels in dB at the onset, within 50 dB of each note's loudest, with the ideal string's 1/n
/// slope removed. Measured at the reference time and brought back with the synthesizer's two-mode envelope.
func levelPoints(_ notes: [Note]) -> [LevelPoint] {
    notes.enumerated().flatMap { (j, note) -> [LevelPoint] in
        let loudest = note.partials.flatMap { p in (0..<2).map { p.level($0, at: referenceTime) } }.max()!
        return note.partials.flatMap { p in
            (0..<2).compactMap { c -> LevelPoint? in
                let level = p.level(c, at: referenceTime)
                guard level > loudest * pow(10, -50.0 / 20) else { return nil }
                let db = 20 * log10(level / modelEnvelope(p.frequency, at: referenceTime)) + 20 * log10(Double(p.number))
                return LevelPoint(note: j, number: p.number, frequency: p.frequency, channel: c, db: db)
            }
        }
    }
}

/// Raised-cosine bumps over log frequency, 100 Hz to 15 kHz.
func bumps(_ f: Double, _ count: Int) -> [Double] {
    guard count > 0 else { return [] }
    let x = log(f / 100) / log(15000 / 100) * Double(count - 1)
    return (0..<count).map { i in let d = Swift.abs(x - Double(i)); return d < 1 ? 0.5 + 0.5 * cos(.pi * d) : 0 }
}

/// Pluck-position comb, floored at -20 dB since real plectra never cancel a partial completely.
func notch(_ number: Int, _ ratio: Double?) -> Double {
    guard let ratio else { return 0 }
    return 20 * log10(max(Swift.abs(sin(Double(number) * .pi * ratio)), 0.1))
}

struct LevelModel {
    var bumpCount: Int
    var noteLevels: [Double]
    var curves: [[Double]]           // per channel bump weights
    var ratios: [Double?]

    func curve(_ f: Double, channel c: Int) -> Double { zip(bumps(f, bumpCount), curves[c]).map(*).reduce(0, +) }
    func predict(_ p: LevelPoint) -> Double { noteLevels[p.note] + notch(p.number, ratios[p.note]) + curve(p.frequency, channel: p.channel) }
}

let ratioGrid = Array(stride(from: 0.05, through: 0.5, by: 0.0025))

/// Robust (Huber) fit of per-note levels, optional per-note pluck ratios, and per-channel curves.
func fitLevels(_ points: [LevelPoint], noteCount: Int, bumpCount: Int, ridge: Double, withNotch: Bool) -> LevelModel {
    let n = noteCount + 2 * bumpCount
    var model = LevelModel(bumpCount: bumpCount, noteLevels: Array(repeating: 0, count: noteCount),
                           curves: [Array(repeating: 0, count: bumpCount), Array(repeating: 0, count: bumpCount)],
                           ratios: Array(repeating: nil, count: noteCount))
    var weights = [Double](repeating: 1, count: points.count)
    for iteration in 0..<10 {
        if withNotch && iteration > 0 {
            for j in 0..<noteCount {
                let mine = points.indices.filter { points[$0].note == j }
                model.ratios[j] = ratioGrid.min { a, b in
                    func cost(_ r: Double) -> Double {
                        var m = model; m.ratios[j] = r
                        return mine.map { weights[$0] * pow(points[$0].db - m.predict(points[$0]), 2) }.reduce(0, +)
                    }
                    return cost(a) < cost(b)
                }
            }
        }
        var ata = [Double](repeating: 0, count: n * n), atb = [Double](repeating: 0, count: n)
        for (i, p) in points.enumerated() {
            var row = [Double](repeating: 0, count: n)
            row[p.note] = 1
            for (b, v) in bumps(p.frequency, bumpCount).enumerated() { row[noteCount + p.channel * bumpCount + b] = v }
            let target = p.db - notch(p.number, model.ratios[p.note])
            for a in 0..<n where row[a] != 0 {
                atb[a] += weights[i] * row[a] * target
                for b in 0..<n where row[b] != 0 { ata[a * n + b] += weights[i] * row[a] * row[b] }
            }
        }
        for a in noteCount..<n { ata[a * n + a] += ridge }
        let theta = solveNormal(ata, atb, ridge: 1e-9)
        model.noteLevels = Array(theta[0..<noteCount])
        model.curves = (0..<2).map { c in Array(theta[(noteCount + c * bumpCount)..<(noteCount + (c + 1) * bumpCount)]) }
        for (i, p) in points.enumerated() {
            let e = Swift.abs(p.db - model.predict(p))
            weights[i] = e < 6 ? 1 : 6 / e
        }
    }
    return model
}

/// Held-out errors for one note: only its level (and pluck ratio, if used) is fitted, the curve is fixed.
func heldOutErrors(_ points: [LevelPoint], model: LevelModel, withNotch: Bool) -> [Double] {
    var best: [Double] = [], bestCost = Double.infinity
    let ratios: [Double?] = withNotch ? ratioGrid.map(Optional.init) : [nil]
    for ratio in ratios {
        let offsets = points.map { $0.db - notch($0.number, ratio) - model.curve($0.frequency, channel: $0.channel) }.sorted()
        let level = offsets[offsets.count / 2]
        let errors = points.map { Swift.abs($0.db - notch($0.number, ratio) - model.curve($0.frequency, channel: $0.channel) - level) }
        let cost = errors.reduce(0, +)
        if cost < bestCost { bestCost = cost; best = errors }
    }
    return best
}

// MARK: - Main

var indexedPitches: [String: Double] = [:]
if let indexPath {
    let lines = try! String(contentsOfFile: indexPath, encoding: .utf8).split(separator: "\n").dropFirst(2)
    for line in lines {
        let fields = line.split(separator: "\t", omittingEmptySubsequences: false)
        indexedPitches[String(fields[0])] = Double(fields[3])!
    }
}
let notes = paths.enumerated().map { analyzeNote($1, maxFrequency: 15000, maxOrder: 4, label: "note \($0 + 1) of \(paths.count)") }
progress("fitting body levels\n")

if emit {
    let model = fitLevels(levelPoints(notes), noteCount: notes.count, bumpCount: bodyBands, ridge: 1, withNotch: true)
    // The bands sum to one between the first and last band, so subtracting the mean level of both
    // channels from every weight shifts both curves to 0 dB on average without changing their shape.
    let grid = (0..<200).map { 100 * pow(150, Double($0) / 199) }
    let mean = (0..<2).flatMap { c in grid.map { model.curve($0, channel: c) } }.reduce(0, +) / Double(2 * grid.count)
    func list(_ c: Int) -> String { model.curves[c].map { String(format: "%.2f", $0 - mean) }.joined(separator: ", ") }
    func quoted(_ text: String) -> String { String(data: try! JSONEncoder().encode(text), encoding: .utf8)! }
    let json = """
    {
      "soundboard": {
        "id": \(quoted(soundboardID)),
        "levels": {
          "highFrequency": 15000,
          "left": [\(list(0))],
          "lowFrequency": 100,
          "right": [\(list(1))]
        },
        "name": \(quoted(soundboardName)),
        "resonances": []
      },
      "version": 1
    }
    """
    print(json)
    exit(0)
}

print("Energy left after subtracting all ESPRIT components:")
let nameWidth = notes.map(\.name.count).max()! + 1
for (path, note) in zip(paths, notes) {
    print(note.name.padding(toLength: nameWidth, withPad: " ", startingAt: 0) + residualReport(path, note))
}

let points = levelPoints(notes)
print("\nLeave-one-note-out level error on the held-out note (dB): rms / median abs")
for withNotch in [false, true] {
    for bumpCount in [0, 4, 8, 12, 16] {
        for ridge in bumpCount == 0 ? [0.0] : [1, 10] {
            var line = String(format: "%@ %2d bands ridge %4.1f ", withNotch ? "notch" : "     ", bumpCount, ridge)
            var all: [Double] = []
            for held in notes.indices {
                let training = points.filter { $0.note != held }.map { p -> LevelPoint in
                    var q = p; q.note = p.note > held ? p.note - 1 : p.note; return q
                }
                let model = fitLevels(training, noteCount: notes.count - 1, bumpCount: bumpCount, ridge: ridge, withNotch: withNotch)
                let errors = heldOutErrors(points.filter { $0.note == held }, model: model, withNotch: withNotch)
                all += errors
                line += String(format: " %@ %4.1f/%4.1f", notes[held].name,
                               (errors.map { $0 * $0 }.reduce(0, +) / Double(errors.count)).squareRoot(), errors.sorted()[errors.count / 2])
            }
            print(line + String(format: "   all %4.1f/%4.1f", (all.map { $0 * $0 }.reduce(0, +) / Double(all.count)).squareRoot(), all.sorted()[all.count / 2]))
        }
    }
}

let final = fitLevels(points, noteCount: notes.count, bumpCount: bodyBands, ridge: 1, withNotch: true)
print("\nFull fit (plucking-point comb, \(bodyBands) bands, ridge 1):")
print("  plucking points as a fraction of the length: " + zip(notes, final.ratios).map { "\($0.name) \(String(format: "%.3f", $1!))" }.joined(separator: ", "))
let probe = [125.0, 250, 500, 1000, 2000, 4000, 8000, 12000]
let reference = final.curve(1000, channel: 0)
print("  body level re L at 1 kHz (dB):  " + probe.map { String(format: "%6.0f", $0) }.joined())
for c in 0..<2 {
    print("  " + (c == 0 ? "L" : "R") + "                                " + probe.map { String(format: "%6.1f", final.curve($0, channel: c) - reference) }.joined())
}
