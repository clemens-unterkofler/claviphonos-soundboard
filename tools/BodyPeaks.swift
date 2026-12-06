// Finds the soundboard's own resonances in a note: peaks in the spectrum between its partials, 5-125 ms after
// the onset, where the body rings by itself after the pluck or the damper's landing.
//
//   swiftc -O tools/BodyPeaks.swift -o bin/body-peaks
//   bin/body-peaks A4.wav 440 > peaks/A4.tsv                          # fits f0 and B from the note
//   bin/body-peaks "A4 release.wav" 440.3 4.1e-5 > peaks/A4-release.tsv  # takes them, as a release's partials are faint
//
// Takes a stereo recording of one note, from just before its pluck or its key's release, and a guess of its
// fundamental in Hz, or the fundamental and the inharmonicity B that a pluck of the same string gave (the header
// line of its table).
//
// Masks 60 Hz around each partial below 4 kHz, as the 40 ms Hann windows' main lobe is 50 Hz wide, and lists the
// local maxima from 100 Hz to 3 kHz within 15 dB of the strongest: Hz, dB re the strongest, dB re the
// fundamental, and the decay in dB/s from the 5-45 to the 85-125 ms window. Body resonances are the peaks that
// recur at one frequency across many notes; tools/cluster-peaks.py groups them.

import AVFoundation
import Accelerate
let a = CommandLine.arguments
let file = try! AVAudioFile(forReading: URL(fileURLWithPath: a[1]))
let sr = file.processingFormat.sampleRate
let buf = AVAudioPCMBuffer(pcmFormat: file.processingFormat, frameCapacity: AVAudioFrameCount(file.length))!
try! file.read(into: buf)
let count = Int(buf.frameLength)
let x = (0..<count).map { Double(buf.floatChannelData![0][$0] + buf.floatChannelData![1][$0]) / 2 }
let onset: Int = { let p = x.map(abs).max()!; return x.firstIndex { abs($0) > 0.1 * p }! }()
// f0 and B over 12 partials from a 1 s window 50 ms in.
let N = 1 << 19, log2n = vDSP_Length(19)
let setup = vDSP_create_fftsetupD(log2n, FFTRadix(kFFTRadix2))!
var w = [Double](repeating: 0, count: N)
let len = min(Int(1.0 * sr), count - onset - Int(0.05 * sr))
for i in 0..<len { w[i] = x[onset + Int(0.05 * sr) + i] * (0.5 - 0.5 * cos(2 * .pi * Double(i) / Double(len - 1))) }
var re = [Double](repeating: 0, count: N / 2), im = re, power = re
re.withUnsafeMutableBufferPointer { r in im.withUnsafeMutableBufferPointer { i in
    var split = DSPDoubleSplitComplex(realp: r.baseAddress!, imagp: i.baseAddress!)
    w.withUnsafeBufferPointer { wp in wp.baseAddress!.withMemoryRebound(to: DSPDoubleComplex.self, capacity: N / 2) { vDSP_ctozD($0, 2, &split, 1, vDSP_Length(N / 2)) } }
    vDSP_fft_zripD(setup, &split, 1, log2n, FFTDirection(FFT_FORWARD))
    vDSP_zvmagsD(&split, 1, &power, 1, vDSP_Length(N / 2))
}}
let df = sr / Double(N)
func peak(near f: Double, width: Double) -> Double {
    let lo = max(1, Int((f - width) / df)), hi = min(N / 2 - 2, Int((f + width) / df))
    var best = lo
    for k in lo...hi where power[k] > power[best] { best = k }
    let (p, q, r) = (log(power[best - 1] + 1e-30), log(power[best] + 1e-30), log(power[best + 1] + 1e-30))
    return (Double(best) + 0.5 * (p - r) / (p - 2 * q + r)) * df
}
let guess = Double(a[2])!
var f0 = peak(near: guess, width: guess * 0.06), B = 0.0
if a.count > 3 { f0 = guess; B = Double(a[3])! }
for _ in 0..<(a.count > 3 ? 0 : 3) {
    var pts: [(Double, Double)] = []
    for n in 1...12 { let n2 = Double(n * n); let f = peak(near: Double(n) * f0 * (1 + B * n2).squareRoot(), width: min(f0 * 0.2, 30)); pts.append((n2, f * f / n2)) }
    let m = Double(pts.count), sx = pts.reduce(0) { $0 + $1.0 }, sy = pts.reduce(0) { $0 + $1.1 }
    let sxx = pts.reduce(0) { $0 + $1.0 * $1.0 }, sxy = pts.reduce(0) { $0 + $1.0 * $1.1 }
    let slope = (m * sxy - sx * sy) / (m * sxx - sx * sx), icpt = (sy - slope * sx) / m
    f0 = icpt.squareRoot(); B = max(0, slope / icpt)
}
var masked: [Double] = []
for k in 1...200 { let kk = Double(k); let f = kk * f0 * (1 + B * kk * kk).squareRoot(); if f > 4000 { break }; masked.append(f) }
func levelDB(_ t0: Double, _ t1: Double, _ f: Double) -> Double {
    let s = onset + Int(t0 * sr), n = Int((t1 - t0) * sr)
    var re = 0.0, im = 0.0
    for i in 0..<n {
        let w = 0.5 - 0.5 * cos(2 * Double.pi * Double(i) / Double(n))
        let p = 2 * Double.pi * f * Double(i) / sr
        re += x[s + i] * w * cos(p); im += x[s + i] * w * sin(p)
    }
    return 10 * log10(re * re + im * im + 1e-30)
}
let windows: [(Double, Double)] = [(0.005, 0.045), (0.045, 0.085), (0.085, 0.125)]
var rows: [(Double, [Double])] = []
var f = 100.0
while f < 3000 {
    if !masked.contains(where: { abs($0 - f) < 60 }) { rows.append((f, windows.map { levelDB($0.0, $0.1, f) })) }
    f += 5
}
let fundamental = levelDB(0.005, 0.045, f0)
print(String(format: "# f0 %.2f B %.2e fundamental %.1f", f0, B, fundamental))
guard rows.count > 2 else { exit(0) }
let top = rows.map { $0.1[0] }.max()!
for i in 1..<(rows.count - 1) where rows[i].1[0] > rows[i - 1].1[0] && rows[i].1[0] >= rows[i + 1].1[0] && rows[i].1[0] > top - 15
    && rows[i].0 - rows[i - 1].0 < 6 && rows[i + 1].0 - rows[i].0 < 6 {
    let (fr, v) = rows[i]
    print(String(format: "%.0f\t%.1f\t%.1f\t%.0f", fr, v[0] - top, v[0] - fundamental, -(v[2] - v[0]) / 0.08))
}
