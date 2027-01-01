(* demo.sml

   A tiny tour of the `Fft` library: transform a small real signal, print the
   per-bin magnitudes, and confirm the round-trip `ifft (fft x)` recovers the
   input. Build and run with `make example`. *)

structure C = Complex
structure F = Fft

val pi = Math.pi

fun line s = print (s ^ "\n")

(* Fixed-width-ish real formatting, identical across compilers. *)
fun fmt x =
  let
    val s = Real.fmt (StringCvt.FIX (SOME 4)) x
  in
    s
  end

(* A length-8 signal: DC offset + a cosine at bin 1 + a cosine at bin 3. *)
val n = 8
val signal =
  Array.tabulate
    (n, fn j =>
      let val t = real j
      in 1.0
         + 2.0 * Math.cos (2.0 * pi * 1.0 * t / real n)
         + 1.0 * Math.cos (2.0 * pi * 3.0 * t / real n)
      end)

val () = line "Input signal (real):"
val () =
  Array.appi
    (fn (j, v) => line ("  x[" ^ Int.toString j ^ "] = " ^ fmt v))
    signal

val spectrum = F.rfft signal

val () = line ""
val () = line "Spectrum magnitudes |X[k]|:"
val () =
  Array.appi
    (fn (k, z) => line ("  |X[" ^ Int.toString k ^ "]| = " ^ fmt (C.abs z)))
    spectrum

(* Round-trip back to the time domain. *)
val recovered = F.ifft spectrum
val maxErr =
  Array.foldli
    (fn (j, z, acc) =>
       Real.max (acc, Real.abs (C.re z - Array.sub (signal, j))))
    0.0
    recovered

val () = line ""
val () = line ("Round-trip max error (ifft (fft x) vs x): " ^ fmt maxErr)

(* A small linear convolution via the FFT: a moving sum of width 3. *)
val a = Array.fromList [1.0, 2.0, 3.0, 4.0, 5.0]
val box = Array.fromList [1.0, 1.0, 1.0]
val conv = F.convolve (a, box)

val () = line ""
val () = line "convolve([1,2,3,4,5], [1,1,1]) (moving sum, width 3):"
val () =
  line
    ("  ["
     ^ String.concatWith ", "
         (List.map fmt (Array.foldr (op ::) [] conv))
     ^ "]")

(* ---- Half spectrum, frequency axis and a reusable plan ---- *)

(* A 40 Hz sine sampled at 256 Hz. `rfftHalf` returns only the n/2 + 1
   non-redundant bins, and `rfftfreq` names the frequency of each. *)
val rate = 256.0
val tone =
  Array.tabulate (64, fn j => Math.sin (2.0 * pi * 40.0 * real j / rate))
val half = F.rfftHalf tone
val pw = F.power half
val freqs = F.rfftfreq (64, 1.0 / rate)
val (peak, _) =
  Array.foldli
    (fn (i, v, (bi, bv)) => if v > bv then (i, v) else (bi, bv))
    (0, Array.sub (pw, 0)) pw

val () = line ""
val () = line ("rfftHalf of 64 samples has " ^ Int.toString (Array.length half) ^ " bins")
val () =
  line ("  strongest bin: " ^ Int.toString peak ^ " = "
        ^ fmt (Array.sub (freqs, peak)) ^ " Hz")
val backTone = F.irfftHalf (64, half)
val toneErr =
  Array.foldli
    (fn (j, v, acc) => Real.max (acc, Real.abs (v - Array.sub (tone, j))))
    0.0 backTone
val () = line ("  irfftHalf round-trip max error: " ^ fmt toneErr)

(* One plan, many transforms of the same length: the tables are built once. *)
val p = F.plan 12
val frames =
  List.tabulate
    (3, fn f => Array.tabulate (12, fn j => C.complex (real ((f + 1) * j), 0.0)))
val () = line ""
val () = line ("Plan for length " ^ Int.toString (F.planSize p) ^ ", DC bin of three frames:")
val () =
  List.app
    (fn frame =>
       line ("  X[0] = " ^ fmt (C.re (Array.sub (F.fftWith p frame, 0)))))
    frames

(* ---- Correlation ---- *)

(* Where does the pattern [1, 3, 2] occur in the signal? The peak of the
   cross-correlation sits at lag = index - (length pattern - 1). *)
val pattern = Array.fromList [1.0, 3.0, 2.0]
val haystack = Array.fromList [0.0, 0.0, 0.0, 0.0, 1.0, 3.0, 2.0, 0.0, 0.0]
val xc = F.correlate (haystack, pattern)
val (best, _) =
  Array.foldli
    (fn (i, v, (bi, bv)) => if v > bv then (i, v) else (bi, bv))
    (0, Array.sub (xc, 0)) xc
val () = line ""
val () =
  line ("correlate: pattern found at lag "
        ^ Int.toString (best - (Array.length pattern - 1)))
val () =
  line
    ("autocorrelate([1,2,3]) = ["
     ^ String.concatWith ", "
         (List.map fmt (Array.foldr (op ::) [] (F.autocorrelate (Array.fromList [1.0, 2.0, 3.0]))))
     ^ "]")

(* ---- Helpers ---- *)

val () = line ""
val () =
  line
    ("fftshift (fftfreq (8, 1/8)) = ["
     ^ String.concatWith ", "
         (List.map (Real.fmt (StringCvt.FIX (SOME 0)))
            (Array.foldr (op ::) [] (F.fftshift (F.fftfreq (8, 0.125)))))
     ^ "]")
val () = line ("nextFastLen 1000 = " ^ Int.toString (F.nextFastLen 1000))

(* The orthonormal scaling keeps the signal energy unchanged. *)
fun energy xs = Array.foldl (fn (z, acc) => acc + C.re z * C.re z + C.im z * C.im z) 0.0 xs
val ramp = Array.fromList (List.map (fn x => C.complex (x, 0.0)) [1.0, 2.0, 3.0, 4.0])
val () =
  line ("energy before / after fftNorm Ortho: " ^ fmt (energy ramp) ^ " / "
        ^ fmt (energy (F.fftNorm F.Ortho ramp)))

(* ---- Accurate and fast variants ---- *)

(* `fft` builds its twiddle factors with a running product, so its error
   grows with the length; `fftAccurate` (and `fftWith`) read them from a
   table. An impulse at j = 1 transforms to exp(-2 pi i k / n) exactly, which
   measures both. *)
val big = 4096
val spike =
  Array.tabulate (big, fn j => C.complex (if j = 1 then 1.0 else 0.0, 0.0))
fun impulseError (out : C.t array) =
  Array.foldli
    (fn (k, z, acc) =>
       let val ang = ~2.0 * pi * real k / real big
       in
         Real.max (acc, Real.max (Real.abs (C.re z - Math.cos ang),
                                  Real.abs (C.im z - Math.sin ang)))
       end)
    0.0 out
val () = line ""
val () = line "Impulse at n = 4096, largest error in any bin:"
val () =
  line ("  fft          below 1e-10: "
        ^ Bool.toString (impulseError (F.fft spike) < 1E~10)
        ^ ", below 1e-14: " ^ Bool.toString (impulseError (F.fft spike) < 1E~14))
val () =
  line ("  fftAccurate  below 1e-10: "
        ^ Bool.toString (impulseError (F.fftAccurate spike) < 1E~10)
        ^ ", below 1e-14: "
        ^ Bool.toString (impulseError (F.fftAccurate spike) < 1E~14))

(* `convolveFast` sums short operands directly, so integers stay integers;
   `convolve` always goes through the FFT. *)
val exactSum = F.convolveFast (a, box)
val () =
  line ("convolveFast([1,2,3,4,5], [1,1,1]) is exactly [1,3,6,9,12,9,5]: "
        ^ Bool.toString
            (List.all Real.==
               (ListPair.zip (Array.foldr (op ::) [] exactSum,
                              [1.0, 3.0, 6.0, 9.0, 12.0, 9.0, 5.0]))))

(* `dctFast`/`idctFast` are the O(n log n) forms of `dct`/`idct`. *)
val ramp8 = Array.tabulate (8, fn j => real (j + 1))
val backRamp = F.idctFast (F.dctFast ramp8)
val () =
  line
    ("idctFast (dctFast [1..8]) = ["
     ^ String.concatWith ", " (List.map fmt (Array.foldr (op ::) [] backRamp))
     ^ "]")
