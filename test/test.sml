(* test.sml

   Strict-TDD suite for `Fft`. The transform is built on floating-point
   `real`/`Complex.t`, so every comparison goes through an explicit epsilon
   tolerance (`approx`/`approxC` and their array lifts) rather than string or
   structural equality -- `Real.toString` differs between MLton and Poly/ML,
   and FFT round-trips only recover the input up to rounding. The same `eps`
   is shared by every check so failures are legible and identical across both
   compilers.

   The oracle for correctness is a naive O(n^2) DFT (`naiveDft`) and a naive
   O(n*m) linear convolution (`naiveConv`); the fast transform is required to
   agree with them within `eps`. *)

structure Tests =
struct

  structure C = Complex
  structure F = Fft

  val eps = 1E~9
  val pi  = Math.pi

  (* ---- tolerance helpers ---- *)
  fun approx (a, b) = Real.abs (a - b) <= eps
  fun approxC (z, w) =
    approx (C.re z, C.re w) andalso approx (C.im z, C.im w)

  (* Elementwise complex-array comparison within eps (lengths must match). *)
  fun approxArrC (xs, ys) =
    Array.length xs = Array.length ys andalso
    let
      fun loop i =
        i >= Array.length xs orelse
        (approxC (Array.sub (xs, i), Array.sub (ys, i)) andalso loop (i + 1))
    in
      loop 0
    end

  (* Elementwise real-array comparison within eps (lengths must match). *)
  fun approxArrR (xs, ys) =
    Array.length xs = Array.length ys andalso
    let
      fun loop i =
        i >= Array.length xs orelse
        (approx (Array.sub (xs, i), Array.sub (ys, i)) andalso loop (i + 1))
    in
      loop 0
    end

  (* ---- builders ---- *)
  fun carr xs = Array.fromList (List.map (fn (a, b) => C.complex (a, b)) xs)
  fun rcarr xs = Array.fromList (List.map (fn a => C.complex (a, 0.0)) xs)
  fun rarr xs = Array.fromList (xs : real list)

  (* ---- oracles ---- *)

  (* Naive O(n^2) forward DFT: X[k] = sum_j x[j] * exp(-2*pi*i*k*j/n). *)
  fun naiveDft (x : C.t array) =
    let
      val n = Array.length x
      fun bin k =
        let
          fun loop (j, acc) =
            if j >= n then acc
            else
              let
                val ang = ~2.0 * pi * real (k * j) / real n
                val w = C.complex (Math.cos ang, Math.sin ang)
              in
                loop (j + 1, C.add (acc, C.mul (Array.sub (x, j), w)))
              end
        in
          loop (0, C.complex (0.0, 0.0))
        end
    in
      Array.tabulate (n, bin)
    end

  (* Naive linear convolution of two real sequences (length la+lb-1). *)
  fun naiveConv (a : real array, b : real array) =
    let
      val la = Array.length a
      val lb = Array.length b
      val outLen = la + lb - 1
      fun out k =
        let
          fun loop (j, acc) =
            if j >= la then acc
            else
              let val kj = k - j
              in
                if kj >= 0 andalso kj < lb
                then loop (j + 1, acc + Array.sub (a, j) * Array.sub (b, kj))
                else loop (j + 1, acc)
              end
        in
          loop (0, 0.0)
        end
    in
      Array.tabulate (outLen, out)
    end

  (* Naive separable 2D DFT oracle: naive DFT along rows, then columns. *)
  fun naiveDft2 (m : C.t array array) =
    let
      val rows = Array.length m
    in
      if rows = 0 then Array.fromList []
      else
        let
          val cols = Array.length (Array.sub (m, 0))
        in
          if cols = 0 then Array.tabulate (rows, fn _ => Array.fromList [])
          else
            let
              val rowT = Array.tabulate (rows, fn r => naiveDft (Array.sub (m, r)))
              val result =
                Array.tabulate (rows, fn _ =>
                  Array.array (cols, C.complex (0.0, 0.0)))
              fun doCol c =
                if c >= cols then ()
                else
                  let
                    val col =
                      naiveDft (Array.tabulate (rows, fn r =>
                        Array.sub (Array.sub (rowT, r), c)))
                    fun writeBack r =
                      if r >= rows then ()
                      else
                        (Array.update (Array.sub (result, r), c,
                                       Array.sub (col, r));
                         writeBack (r + 1))
                  in
                    writeBack 0;
                    doCol (c + 1)
                  end
            in
              doCol 0;
              result
            end
        end
    end

  (* Elementwise comparison of two matrices (array of rows) within eps. *)
  fun approxArrArrC (xs, ys) =
    Array.length xs = Array.length ys andalso
    let
      fun loop i =
        i >= Array.length xs orelse
        (approxArrC (Array.sub (xs, i), Array.sub (ys, i)) andalso loop (i + 1))
    in
      loop 0
    end

  (* Naive DCT-II oracle (direct sum): X[k] = sum_j x[j] cos(pi*(2j+1)*k/(2n)). *)
  fun naiveDct (x : real array) =
    let
      val n = Array.length x
      fun bin k =
        let
          fun loop (j, acc) =
            if j >= n then acc
            else
              let
                val ang = pi * real (2 * j + 1) * real k / real (2 * n)
              in
                loop (j + 1, acc + Array.sub (x, j) * Math.cos ang)
              end
        in
          loop (0, 0.0)
        end
    in
      Array.tabulate (n, bin)
    end

  (* Energy helpers for Parseval. *)
  fun energyR (x : real array) =
    Array.foldl (fn (v, acc) => acc + v * v) 0.0 x
  fun energyC (x : C.t array) =
    Array.foldl (fn (z, acc) => acc + C.re z * C.re z + C.im z * C.im z) 0.0 x

  (* A fixed, deterministic real test signal of length n. *)
  fun signal n =
    Array.tabulate
      (n, fn j =>
        let val t = real j
        in 0.5 + Math.sin (0.7 * t) + 0.3 * Math.cos (1.9 * t + 0.4) end)

  fun runAll () =
    let
      (* ---- fft == naive DFT, several sizes incl. non-power-of-two ---- *)
      val () = Harness.section "fft equals naive DFT (within eps)"
      val () =
        List.app
          (fn n =>
            let
              val x = signal n
              val xc = Array.tabulate (n, fn j => C.complex (Array.sub (x, j), 0.0))
            in
              Harness.check
                ("n = " ^ Int.toString n)
                (approxArrC (F.fft xc, naiveDft xc))
            end)
          [1, 2, 3, 4, 5, 6, 7, 8, 12, 16]

      (* ---- ifft (fft x) ~= x ---- *)
      val () = Harness.section "ifft (fft x) = x (within eps)"
      val () =
        List.app
          (fn n =>
            let
              val xc = Array.tabulate (n, fn j =>
                         C.complex (Array.sub (signal n, j),
                                    Math.cos (0.3 * real j)))
            in
              Harness.check
                ("round-trip n = " ^ Int.toString n)
                (approxArrC (F.ifft (F.fft xc), xc))
            end)
          [1, 2, 3, 4, 6, 8, 9, 16]

      (* ---- fft (ifft X) ~= X as well ---- *)
      val () =
        let
          val xc = carr [(1.0, 0.0), (2.0, ~1.0), (0.0, 3.0), (~1.0, 0.5),
                         (2.0, 2.0), (0.5, ~0.5)]
        in
          Harness.check "fft (ifft X) = X (n = 6)"
            (approxArrC (F.fft (F.ifft xc), xc))
        end

      (* ---- linearity: fft(a*x + y) = a*fft(x) + fft(y) ---- *)
      val () = Harness.section "Linearity"
      val () =
        let
          val n = 8
          val a = 2.5
          val x = Array.tabulate (n, fn j => C.complex (Math.sin (0.6 * real j),
                                                        Math.cos (0.2 * real j)))
          val y = Array.tabulate (n, fn j => C.complex (real j - 3.0,
                                                        Math.sin (1.1 * real j)))
          val combined =
            Array.tabulate (n, fn j =>
              C.add (C.scale (a, Array.sub (x, j)), Array.sub (y, j)))
          val lhs = F.fft combined
          val fx = F.fft x
          val fy = F.fft y
          val rhs =
            Array.tabulate (n, fn k =>
              C.add (C.scale (a, Array.sub (fx, k)), Array.sub (fy, k)))
        in
          Harness.check "fft(a*x + y) = a*fft(x) + fft(y)" (approxArrC (lhs, rhs))
        end

      (* ---- known transform: constant signal -> delta at bin 0 ---- *)
      val () = Harness.section "Known transforms"
      val () =
        let
          val n = 8
          val ones = Array.tabulate (n, fn _ => C.complex (1.0, 0.0))
          val X = F.fft ones
          val bin0 = approxC (Array.sub (X, 0), C.complex (real n, 0.0))
          fun restZero () =
            let
              fun loop k =
                k >= n orelse
                (approxC (Array.sub (X, k), C.complex (0.0, 0.0)) andalso loop (k + 1))
            in
              loop 1
            end
        in
          Harness.check "constant -> delta at bin 0" (bin0 andalso restZero ())
        end

      val () =
        let
          (* A pure cosine cos(2*pi*k0*j/n) has peaks of magnitude n/2 at
             bins k0 and n-k0, and ~0 elsewhere. *)
          val n = 16
          val k0 = 3
          val cosine =
            Array.tabulate
              (n, fn j => C.complex (Math.cos (2.0 * pi * real k0 * real j / real n), 0.0))
          val X = F.fft cosine
          val peakLo = approx (C.abs (Array.sub (X, k0)), real n / 2.0)
          val peakHi = approx (C.abs (Array.sub (X, n - k0)), real n / 2.0)
          fun othersZero () =
            let
              fun loop k =
                k >= n orelse
                (if k = k0 orelse k = n - k0 then loop (k + 1)
                 else approx (C.abs (Array.sub (X, k)), 0.0) andalso loop (k + 1))
            in
              loop 0
            end
        in
          Harness.check "single cosine -> peaks at +/-k0"
            (peakLo andalso peakHi andalso othersZero ())
        end

      (* ---- Parseval's theorem: sum|x|^2 = (1/n) sum|X|^2 ---- *)
      val () = Harness.section "Parseval's theorem"
      val () =
        List.app
          (fn n =>
            let
              val x = signal n
              val xc = Array.tabulate (n, fn j => C.complex (Array.sub (x, j), 0.0))
              val X = F.fft xc
            in
              Harness.check
                ("n = " ^ Int.toString n)
                (approx (energyC xc, energyC X / real n))
            end)
          [4, 6, 8, 12]

      val () =
        Harness.check "Parseval (real energy form, n = 8)"
          (let
             val x = signal 8
             val xc = Array.tabulate (8, fn j => C.complex (Array.sub (x, j), 0.0))
           in
             approx (energyR x, energyC (F.fft xc) / 8.0)
           end)

      (* ---- rfft matches fft of the real-embedded signal ---- *)
      val () = Harness.section "rfft (real input)"
      val () =
        let
          val xs = [1.0, 2.0, 3.0, 4.0, 5.0, 0.0, ~1.0]   (* length 7 *)
          val x = rarr xs
          val xc = rcarr xs
        in
          Harness.check "rfft x = fft (embed x)" (approxArrC (F.rfft x, F.fft xc))
        end

      (* ---- convolution theorem: convolve = naive linear convolution ---- *)
      val () = Harness.section "Convolution theorem"
      val () =
        let
          val a = rarr [1.0, 2.0, 3.0]
          val b = rarr [0.0, 1.0, 0.5, ~2.0]
        in
          Harness.check "convolve(a,b) = naive (3 x 4)"
            (approxArrR (F.convolve (a, b), naiveConv (a, b)))
        end
      val () =
        let
          val a = rarr [2.0, ~1.0, 0.0, 4.0, 3.0]
          val b = rarr [1.0, 1.0, 1.0]   (* boxcar / moving sum *)
        in
          Harness.check "convolve(a,b) = naive (5 x 3)"
            (approxArrR (F.convolve (a, b), naiveConv (a, b)))
        end
      val () =
        let
          (* Equal, power-of-two-ish lengths landing on a non-trivial pad. *)
          val a = signal 6
          val b = signal 6
        in
          Harness.check "convolve(a,b) = naive (6 x 6)"
            (approxArrR (F.convolve (a, b), naiveConv (a, b)))
        end
      val () =
        let
          val a = rarr [1.0, ~2.0, 3.0, 4.0, ~1.0, 2.0, 0.5, ~0.5]
          val b = rarr [0.5, 0.25]
        in
          Harness.check "convolve(a,b) = naive (8 x 2)"
            (approxArrR (F.convolve (a, b), naiveConv (a, b)))
        end

      (* ---- irfft recovers a real signal ---- *)
      val () = Harness.section "irfft (inverse real FFT)"
      val () =
        List.app
          (fn n =>
            let
              val x = signal n
            in
              Harness.check
                ("irfft (rfft x) = x, n = " ^ Int.toString n)
                (approxArrR (F.irfft (F.rfft x), x))
            end)
          [1, 2, 3, 4, 5, 6, 8, 9, 16]

      (* ---- 2D transforms: fft2 == naive separable DFT, and round-trip ---- *)
      val () = Harness.section "fft2 / ifft2 (separable 2D)"
      val () =
        List.app
          (fn (rows, cols) =>
            let
              val m =
                Array.tabulate (rows, fn r =>
                  Array.tabulate (cols, fn c =>
                    C.complex (0.5 + Math.sin (0.7 * real r + 0.3 * real c),
                               Math.cos (0.2 * real r - 0.5 * real c))))
            in
              Harness.check
                ("fft2 = naive 2D DFT, " ^ Int.toString rows ^ "x"
                 ^ Int.toString cols)
                (approxArrArrC (F.fft2 m, naiveDft2 m));
              Harness.check
                ("ifft2 (fft2 m) = m, " ^ Int.toString rows ^ "x"
                 ^ Int.toString cols)
                (approxArrArrC (F.ifft2 (F.fft2 m), m))
            end)
          [(1, 1), (2, 3), (3, 2), (4, 4), (2, 5), (6, 3)]
      val () =
        Harness.check "fft2 of empty matrix is empty"
          (Array.length (F.fft2 (Array.fromList [])) = 0)

      val ragged1 = Array.fromList [rcarr [1.0, 2.0, 3.0], rcarr [4.0, 5.0]]
      val ragged2 = Array.fromList [rcarr [1.0, 2.0], rcarr [3.0, 4.0, 5.0]]
      val ragged3 = Array.fromList [rcarr [], rcarr [1.0]]
      fun checkShape name (f, m) =
        Harness.check name
          ((ignore (f m); false) handle F.Shape _ => true | _ => false)
      val () = checkShape "fft2 rejects a short row" (F.fft2, ragged1)
      val () = checkShape "fft2 rejects a long row" (F.fft2, ragged2)
      val () = checkShape "fft2 rejects a row after an empty one" (F.fft2, ragged3)
      val () = checkShape "ifft2 rejects a short row" (F.ifft2, ragged1)
      val () = checkShape "ifft2 rejects a long row" (F.ifft2, ragged2)

      (* ---- DCT-II / DCT-III ---- *)
      val () = Harness.section "dct / idct"
      val () =
        List.app
          (fn n =>
            let
              val x = signal n
            in
              Harness.check
                ("dct = naive DCT-II, n = " ^ Int.toString n)
                (approxArrR (F.dct x, naiveDct x));
              Harness.check
                ("idct (dct x) = x, n = " ^ Int.toString n)
                (approxArrR (F.idct (F.dct x), x))
            end)
          [1, 2, 3, 4, 5, 6, 8, 12]
      val () =
        Harness.check "dct [1,1,1,1] = [4,0,0,0]"
          (approxArrR (F.dct (rarr [1.0, 1.0, 1.0, 1.0]),
                       rarr [4.0, 0.0, 0.0, 0.0]))

      (* ---- edge cases ---- *)
      val () = Harness.section "Edge cases"
      val () =
        Harness.check "fft of empty array is empty"
          (Array.length (F.fft (Array.fromList [])) = 0)
      val () =
        Harness.check "fft of singleton is identity"
          (approxArrC (F.fft (carr [(7.0, ~3.0)]), carr [(7.0, ~3.0)]))

      (* ---- large Bluestein lengths ----
         From n = 46342 the chirp index squared exceeds a 32-bit int. A unit
         impulse at j = 1 transforms to X[k] = exp(-2*pi*i*k/n), an O(n)
         oracle. *)
      val () = Harness.section "Large non-power-of-two length"
      fun approxLoose (a, b) = Real.abs (a - b) <= 1E~6
      val () =
        Harness.check "fft of an impulse, n = 46342"
          (let
             val n = 46342
             val out =
               F.fft (Array.tabulate (n, fn i =>
                        C.complex (if i = 1 then 1.0 else 0.0, 0.0)))
             fun loop k =
               k >= n orelse
               let
                 val ang = ~2.0 * pi * real k / real n
                 val z = Array.sub (out, k)
               in
                 approxLoose (C.re z, Math.cos ang) andalso
                 approxLoose (C.im z, Math.sin ang) andalso loop (k + 1)
               end
           in
             Array.length out = n andalso loop 0
           end
           handle Overflow => false)
    in
      ()
    end

  (* ====================================================================
     Second suite: wider coverage of the original nine functions, and the
     plan / split-array / half-spectrum / correlation / helper additions.

     Comparisons here are relative: `closeR`/`closeC` accept a maximum
     elementwise error of `tol * max (1, largest expected magnitude)`, because
     an absolute 1e-9 is the wrong yardstick once sums reach 1e5 or more.
     ==================================================================== *)

  val tol = 1E~9

  fun maxAbsR (xs : real array) =
    Array.foldl (fn (x, m) => Real.max (Real.abs x, m)) 0.0 xs
  fun maxAbsC (xs : C.t array) =
    Array.foldl
      (fn (z, m) => Real.max (Real.max (Real.abs (C.re z), Real.abs (C.im z)), m))
      0.0 xs

  fun closeRTol tol (got : real array, want : real array) =
    Array.length got = Array.length want andalso
    let
      val bound = tol * Real.max (1.0, maxAbsR want)
      fun loop i =
        i >= Array.length want orelse
        (Real.abs (Array.sub (got, i) - Array.sub (want, i)) <= bound
         andalso loop (i + 1))
    in
      loop 0
    end

  fun closeCTol tol (got : C.t array, want : C.t array) =
    Array.length got = Array.length want andalso
    let
      val bound = tol * Real.max (1.0, maxAbsC want)
      fun loop i =
        i >= Array.length want orelse
        let
          val g = Array.sub (got, i)
          val w = Array.sub (want, i)
        in
          Real.abs (C.re g - C.re w) <= bound andalso
          Real.abs (C.im g - C.im w) <= bound andalso loop (i + 1)
        end
    in
      loop 0
    end

  val closeR = closeRTol tol
  val closeC = closeCTol tol

  (* The plan kernel is accurate to a few ulps per stage, so its results are
     also held to a bound a thousand times tighter than `tol`. *)
  val tight = 1E~12
  val tightR = closeRTol tight
  val tightC = closeCTol tight

  (* Bit-for-bit equality of real arrays (no tolerance). *)
  fun sameR (xs : real array, ys : real array) =
    Array.length xs = Array.length ys andalso
    let
      fun loop i =
        i >= Array.length xs orelse
        (Real.== (Array.sub (xs, i), Array.sub (ys, i)) andalso loop (i + 1))
    in
      loop 0
    end

  fun sameC (xs : C.t array, ys : C.t array) =
    Array.length xs = Array.length ys andalso
    let
      fun loop i =
        i >= Array.length xs orelse
        (Real.== (C.re (Array.sub (xs, i)), C.re (Array.sub (ys, i))) andalso
         Real.== (C.im (Array.sub (xs, i)), C.im (Array.sub (ys, i))) andalso
         loop (i + 1))
    in
      loop 0
    end

  fun allOf (xs : int list) (p : int -> bool) = List.all p xs
  fun range (lo, hi) = List.tabulate (hi - lo + 1, fn i => lo + i)

  fun raisesShape (f : unit -> 'a) =
    (ignore (f ()); false) handle F.Shape _ => true | _ => false

  (* Deterministic pseudo-random reals in [-1, 1): the ZX81 generator
     x' = 75 x + 74 mod 65537, whose products stay far below 2^31. *)
  fun noise (seed, n) =
    let
      val state = ref (seed mod 65537)
      fun next () =
        (state := (!state * 75 + 74) mod 65537;
         real (!state) / 32768.5 - 1.0)
    in
      Array.tabulate (n, fn _ => next ())
    end

  fun noiseC (seed, n) =
    let
      val re = noise (seed, n)
      val im = noise (seed + 7919, n)
    in
      Array.tabulate (n, fn i => C.complex (Array.sub (re, i), Array.sub (im, i)))
    end

  fun toC (xs : real array) =
    Array.tabulate (Array.length xs, fn i => C.complex (Array.sub (xs, i), 0.0))
  fun copyC (xs : C.t array) = Array.tabulate (Array.length xs, fn i => Array.sub (xs, i))
  fun copyRe (xs : real array) = Array.tabulate (Array.length xs, fn i => Array.sub (xs, i))
  fun reOf (xs : C.t array) = Array.tabulate (Array.length xs, fn i => C.re (Array.sub (xs, i)))
  fun imOf (xs : C.t array) = Array.tabulate (Array.length xs, fn i => C.im (Array.sub (xs, i)))
  val emptyR : real array = Array.fromList []
  fun emptyC () : C.t array = Array.fromList []

  (* exp(-2 pi i t / n) with the index reduced first, so the angle stays in
     [0, 2 pi) however large j * k gets. *)
  fun root (t, n) =
    let val ang = ~2.0 * pi * real (t mod n) / real n
    in C.complex (Math.cos ang, Math.sin ang)
    end

  (* Direct O(n^2) DFT; j * k <= 1023^2 fits a 32-bit int. *)
  fun dft (x : C.t array) =
    let
      val n = Array.length x
      fun bin k =
        let
          fun loop (j, acc) =
            if j >= n then acc
            else loop (j + 1, C.add (acc, C.mul (Array.sub (x, j), root (j * k, n))))
        in
          loop (0, C.complex (0.0, 0.0))
        end
    in
      Array.tabulate (n, bin)
    end

  (* Direct DCT-III scaled by 1/n, straight from the definition in fft.sig. *)
  fun naiveIdct (capX : real array) =
    let
      val n = Array.length capX
      fun out j =
        let
          fun loop (k, acc) =
            if k >= n then acc
            else
              loop (k + 1,
                    acc + Array.sub (capX, k)
                          * Math.cos (pi * real ((2 * j + 1) * k) / real (2 * n)))
        in
          (Array.sub (capX, 0) + 2.0 * loop (1, 0.0)) / real n
        end
    in
      Array.tabulate (n, out)
    end

  fun naiveConvC (a : C.t array, b : C.t array) =
    let
      val la = Array.length a
      val lb = Array.length b
      val out = Array.array (la + lb - 1, C.complex (0.0, 0.0))
    in
      Array.appi
        (fn (i, x) =>
          Array.appi
            (fn (j, y) =>
              Array.update (out, i + j, C.add (Array.sub (out, i + j), C.mul (x, y))))
            b)
        a;
      out
    end

  fun naiveCircular (a : real array, b : real array) =
    let
      val n = Array.length a
      fun out i =
        let
          fun loop (j, acc) =
            if j >= n then acc
            else loop (j + 1, acc + Array.sub (a, j) * Array.sub (b, (i - j + n) mod n))
        in
          loop (0, 0.0)
        end
    in
      Array.tabulate (n, out)
    end

  (* c[i] = sum_j a[j + L] * b[j], L = i - (lb - 1). *)
  fun naiveCorrelate (a : real array, b : real array) =
    let
      val la = Array.length a
      val lb = Array.length b
      fun out i =
        let
          val lag = i - (lb - 1)
          fun loop (j, acc) =
            if j >= lb then acc
            else if j + lag >= 0 andalso j + lag < la
            then loop (j + 1, acc + Array.sub (a, j + lag) * Array.sub (b, j))
            else loop (j + 1, acc)
        in
          loop (0, 0.0)
        end
    in
      if la = 0 orelse lb = 0 then emptyR else Array.tabulate (la + lb - 1, out)
    end

  (* Full spectrum from a half spectrum: X[n-k] = conj X[k]. *)
  fun hermitian (n, half : C.t array) =
    Array.tabulate
      (n, fn k =>
        if k < Array.length half then Array.sub (half, k)
        else C.conj (Array.sub (half, n - k)))

  val sizes = range (1, 64) @ [97, 127, 257, 1000, 1024]

  fun coverageTests () =
    let
      val () = Harness.section "fft against the direct DFT, n = 1..64 and larger"
      val () =
        List.app
          (fn n =>
            let val x = noiseC (n, n)
            in
              Harness.check ("fft = direct DFT, n = " ^ Int.toString n)
                (closeC (F.fft x, dft x))
            end)
          sizes
      val () =
        Harness.check "ifft (fft x) = x for every size above"
          (allOf sizes (fn n =>
             let val x = noiseC (n + 1, n) in closeC (F.ifft (F.fft x), x) end))
      val () =
        Harness.check "fft (ifft X) = X for every size above"
          (allOf sizes (fn n =>
             let val x = noiseC (n + 2, n) in closeC (F.fft (F.ifft x), x) end))

      val () = Harness.section "Transform identities"
      val idSizes = [1, 2, 3, 5, 8, 12, 17, 31, 32, 45, 64, 100, 128]
      val () =
        Harness.check "impulse at j0 transforms to exp(-2 pi i j0 k / n)"
          (allOf idSizes (fn n =>
             let
               val j0 = n div 3
               val x = Array.tabulate (n, fn j =>
                         C.complex (if j = j0 then 1.0 else 0.0, 0.0))
             in
               closeC (F.fft x, Array.tabulate (n, fn k => root (j0 * k, n)))
             end))
      val () =
        Harness.check "shift theorem: fft (rotate x by s) = fft x * exp(-2 pi i s k / n)"
          (allOf idSizes (fn n =>
             let
               val s = (n + 1) div 2
               val x = noiseC (n + 3, n)
               val shifted = Array.tabulate (n, fn j => Array.sub (x, (j - s + n) mod n))
               val fx = F.fft x
             in
               closeC (F.fft shifted,
                       Array.tabulate (n, fn k =>
                         C.mul (Array.sub (fx, k), root (s * k, n))))
             end))
      val () =
        Harness.check "rfft is conjugate-symmetric: X[n-k] = conj X[k]"
          (allOf idSizes (fn n =>
             let
               val fx = F.rfft (noise (n + 4, n))
             in
               closeC (Array.tabulate (n, fn k => C.conj (Array.sub (fx, (n - k) mod n))),
                       fx)
             end))
      val () =
        Harness.check "rfft x = fft (x + 0i)"
          (allOf idSizes (fn n =>
             let val x = noise (n + 5, n) in sameC (F.rfft x, F.fft (toC x)) end))
      val () =
        Harness.check "irfft of a non-Hermitian spectrum = real part of ifft"
          (allOf idSizes (fn n =>
             let val s = noiseC (n + 6, n) in sameR (F.irfft s, reOf (F.ifft s)) end))
      val () =
        Harness.check "Parseval at n = 1000 and n = 1024"
          (allOf [1000, 1024] (fn n =>
             let
               val x = noiseC (n, n)
               val e = energyC x
             in
               Real.abs (energyC (F.fft x) / real n - e) <= tol * e
             end))

      val () = Harness.section "Long transforms"
      (* An impulse at j = 1 transforms to exp(-2 pi i k / n). *)
      fun impulseError (out : C.t array, n) =
        let
          fun loop (k, worst) =
            if k >= n then worst
            else
              let
                val w = root (k, n)
                val z = Array.sub (out, k)
              in
                loop (k + 1,
                      Real.max (worst,
                                Real.max (Real.abs (C.re z - C.re w),
                                          Real.abs (C.im z - C.im w))))
              end
        in
          loop (0, 0.0)
        end
      fun impulse n =
        Array.tabulate (n, fn j => C.complex (if j = 1 then 1.0 else 0.0, 0.0))
      val () =
        Harness.check "fft round trip, n = 4096 (radix-2) and n = 5000 (Bluestein)"
          (allOf [4096, 5000] (fn n =>
             let val x = noiseC (11, n) in closeC (F.ifft (F.fft x), x) end))
      val () =
        Harness.check "fft of an impulse, n = 131072: every bin within 1e-6"
          (let val n = 131072 in impulseError (F.fft (impulse n), n) <= 1E~6 end)
      val () =
        Harness.check "fftWith round trip through one plan, n = 65536 (radix-2)"
          (let
             val p = F.plan 65536
             val x = noiseC (11, 65536)
           in
             closeCTol 1E~12 (F.ifftWith p (F.fftWith p x), x)
           end)
      val () =
        Harness.check "fftWith round trip through one plan, n = 50000 (Bluestein)"
          (let
             val p = F.plan 50000
             val x = noiseC (12, 50000)
           in
             closeCTol 1E~12 (F.ifftWith p (F.fftWith p x), x)
           end)
      val () =
        Harness.check "fftWith of an impulse, n = 131072: every bin within 1e-12"
          (let val n = 131072
           in impulseError (F.fftWith (F.plan n) (impulse n), n) <= 1E~12
           end)
      val () =
        Harness.check "fftWith of an impulse, n = 46342: every bin within 1e-12"
          (let val n = 46342
           in impulseError (F.fftWith (F.plan n) (impulse n), n) <= 1E~12
           end)

      val () = Harness.section "dct / idct against direct sums, n = 1..64"
      val dctSizes = range (1, 64) @ [100, 127, 256]
      val () =
        List.app
          (fn n =>
            let val x = noise (n + 20, n)
            in
              Harness.check ("dct = direct DCT-II, n = " ^ Int.toString n)
                (closeR (F.dct x, naiveDct x))
            end)
          dctSizes
      val () =
        List.app
          (fn n =>
            let val x = noise (n + 21, n)
            in
              Harness.check ("idct = direct DCT-III / n, n = " ^ Int.toString n)
                (closeR (F.idct x, naiveIdct x))
            end)
          dctSizes
      val () =
        Harness.check "idct (dct x) = x and dct (idct X) = X for those sizes"
          (allOf dctSizes (fn n =>
             let val x = noise (n + 22, n)
             in closeR (F.idct (F.dct x), x) andalso closeR (F.dct (F.idct x), x)
             end))
      val () =
        Harness.check "round trip, n = 4096 and n = 5000"
          (allOf [4096, 5000] (fn n =>
             let val x = noise (n, n) in closeR (F.idct (F.dct x), x) end))

      val () = Harness.section "convolve: more cases"
      val convPairs =
        [(1, 1), (1, 5), (5, 1), (1, 40), (40, 1), (2, 2), (8, 8), (8, 9),
         (9, 8), (9, 9), (9, 10), (16, 16), (17, 40), (33, 31), (100, 64),
         (3, 200), (200, 3), (250, 250)]
      val () =
        List.app
          (fn (la, lb) =>
            let
              val a = noise (la, la)
              val b = noise (lb + 50, lb)
              val name = Int.toString la ^ " * " ^ Int.toString lb
            in
              Harness.check ("convolve = direct sum, lengths " ^ name)
                (closeR (F.convolve (a, b), naiveConv (a, b)))
            end)
          convPairs
      val () =
        Harness.check "convolve is commutative (within tolerance)"
          (List.all
             (fn (la, lb) =>
               let
                 val a = noise (la + 1, la)
                 val b = noise (lb + 51, lb)
               in
                 closeR (F.convolve (a, b), F.convolve (b, a))
               end)
             convPairs)
      val () =
        Harness.check "convolving with [c] scales"
          (let val a = noise (5, 30)
           in
             closeR (F.convolve (a, rarr [2.5]),
                     Array.tabulate (30, fn i => 2.5 * Array.sub (a, i)))
             andalso
             closeR (F.convolve (rarr [2.5], a),
                     Array.tabulate (30, fn i => 2.5 * Array.sub (a, i)))
           end)
      val () =
        Harness.check "short operands convolve within rounding for integer values"
          (closeR (F.convolve (rarr [1.0, 2.0, 3.0, 4.0, 5.0], rarr [1.0, 1.0, 1.0]),
                   rarr [1.0, 3.0, 6.0, 9.0, 12.0, 9.0, 5.0])
           andalso
           closeR (F.convolve (rarr [1.0, 2.0, 3.0], rarr [0.0, 1.0, 0.5]),
                   rarr [0.0, 1.0, 2.5, 4.0, 1.5]))
      val () =
        Harness.check "convolve (a, a) with one shared array = with a copy"
          (allOf [1, 4, 9, 20, 100] (fn n =>
             let val a = noise (n + 2, n)
             in
               closeR (F.convolve (a, a), naiveConv (a, a)) andalso
               closeR (F.convolve (a, a), F.convolve (a, copyRe a))
             end))

      val () = Harness.section "Empty inputs"
      val () = Harness.checkInt "ifft []" (0, Array.length (F.ifft (emptyC ())))
      val () = Harness.checkInt "rfft []" (0, Array.length (F.rfft emptyR))
      val () = Harness.checkInt "irfft []" (0, Array.length (F.irfft (emptyC ())))
      val () = Harness.checkInt "dct []" (0, Array.length (F.dct emptyR))
      val () = Harness.checkInt "idct []" (0, Array.length (F.idct emptyR))
      val () =
        Harness.checkInt "convolve ([], [])" (0, Array.length (F.convolve (emptyR, emptyR)))
      val () =
        Harness.checkInt "convolve ([], b)"
          (0, Array.length (F.convolve (emptyR, rarr [1.0, 2.0])))
      val () =
        Harness.checkInt "convolve (a, [])"
          (0, Array.length (F.convolve (rarr [1.0, 2.0], emptyR)))
      val () =
        Harness.check "fft2 of three empty rows keeps the shape"
          (let
             val out = F.fft2 (Array.tabulate (3, fn _ => emptyC ()))
           in
             Array.length out = 3 andalso
             Array.all (fn row => Array.length row = 0) out
           end)
      val () =
        Harness.check "ifft2 of three empty rows keeps the shape"
          (let
             val out = F.ifft2 (Array.tabulate (3, fn _ => emptyC ()))
           in
             Array.length out = 3 andalso
             Array.all (fn row => Array.length row = 0) out
           end)
      val () = Harness.checkInt "fft2 of no rows" (0, Array.length (F.fft2 (Array.fromList [])))
      val () =
        Harness.check "singletons: ifft, rfft, irfft, dct, idct are the identity"
          (sameC (F.ifft (carr [(7.0, ~3.0)]), carr [(7.0, ~3.0)]) andalso
           sameC (F.rfft (rarr [4.5]), carr [(4.5, 0.0)]) andalso
           sameR (F.irfft (carr [(4.5, 9.0)]), rarr [4.5]) andalso
           sameR (F.dct (rarr [4.5]), rarr [4.5]) andalso
           sameR (F.idct (rarr [4.5]), rarr [4.5]))

      val () = Harness.section "Inputs are never mutated"
      fun untouchedC (n, f : C.t array -> unit) =
        let
          val x = noiseC (n, n)
          val keep = copyC x
        in
          f x; sameC (x, keep)
        end
      fun untouchedR (n, f : real array -> unit) =
        let
          val x = noise (n, n)
          val keep = copyRe x
        in
          f x; sameR (x, keep)
        end
      val bothKinds = [8, 12]
      val () =
        Harness.check "fft" (allOf bothKinds (fn n => untouchedC (n, ignore o F.fft)))
      val () =
        Harness.check "ifft" (allOf bothKinds (fn n => untouchedC (n, ignore o F.ifft)))
      val () =
        Harness.check "rfft" (allOf bothKinds (fn n => untouchedR (n, ignore o F.rfft)))
      val () =
        Harness.check "irfft" (allOf bothKinds (fn n => untouchedC (n, ignore o F.irfft)))
      val () =
        Harness.check "dct" (allOf bothKinds (fn n => untouchedR (n, ignore o F.dct)))
      val () =
        Harness.check "idct" (allOf bothKinds (fn n => untouchedR (n, ignore o F.idct)))
      val () =
        Harness.check "convolve (both operands, short and long)"
          (allOf [4, 20] (fn n =>
             untouchedR (n, fn a =>
               ignore (untouchedR (n + 1, fn b => ignore (F.convolve (a, b)))))
             andalso
             untouchedR (n, fn b =>
               ignore (F.convolve (noise (3, n + 2), b)))
             andalso untouchedR (n, fn a => ignore (F.convolve (a, a)))))
      val () =
        Harness.check "fft2 / ifft2 (every row)"
          (let
             val m = Array.tabulate (3, fn r => noiseC (r + 1, 5))
             val keep = Array.tabulate (3, fn r => copyC (Array.sub (m, r)))
             val _ = F.fft2 m
             val _ = F.ifft2 m
           in
             allOf [0, 1, 2] (fn r => sameC (Array.sub (m, r), Array.sub (keep, r)))
           end)
      val () =
        Harness.check "the result is a fresh array even for n = 1"
          (let
             val x = carr [(1.0, 2.0)]
             val y = F.fft x
             val () = Array.update (y, 0, C.complex (0.0, 0.0))
           in
             sameC (x, carr [(1.0, 2.0)])
           end)

      val () = Harness.section "fft2 against the direct 2D DFT"
      val () =
        List.app
          (fn (r, c) =>
            let
              val m = Array.tabulate (r, fn i => noiseC (i + 31, c))
              val name = Int.toString r ^ " x " ^ Int.toString c
              val got = F.fft2 m
              val want = naiveDft2 m
              val back = F.ifft2 got
              fun rowsClose (a, b) =
                Array.length a = Array.length b andalso
                allOf (range (0, r - 1))
                  (fn i => closeC (Array.sub (a, i), Array.sub (b, i)))
            in
              Harness.check ("fft2 = direct, " ^ name) (rowsClose (got, want));
              Harness.check ("ifft2 (fft2 m) = m, " ^ name) (rowsClose (back, m))
            end)
          [(1, 1), (1, 7), (7, 1), (3, 5), (4, 8), (8, 4), (6, 10), (16, 16), (5, 32)]
    in
      ()
    end

  fun planTests () =
    let
      val () = Harness.section "Plans"
      val planSizes = [0, 1, 2, 3, 4, 5, 7, 8, 12, 16, 30, 64, 100, 127, 256]
      val () =
        Harness.check "planSize (plan n) = n"
          (allOf planSizes (fn n => F.planSize (F.plan n) = n))
      val () =
        Harness.check "fftWith (plan n) x = fftAccurate x, bit for bit"
          (allOf planSizes (fn n =>
             let val x = noiseC (n + 40, n)
             in sameC (F.fftWith (F.plan n) x, F.fftAccurate x)
             end))
      val () =
        Harness.check "fftWith (plan n) x = fft x within rounding"
          (allOf planSizes (fn n =>
             let val x = noiseC (n + 40, n)
             in closeC (F.fftWith (F.plan n) x, F.fft x)
             end))
      val () =
        Harness.check "ifftWith (plan n) x = ifftAccurate x, bit for bit"
          (allOf planSizes (fn n =>
             let val x = noiseC (n + 41, n)
             in sameC (F.ifftWith (F.plan n) x, F.ifftAccurate x)
             end))
      val () =
        Harness.check "ifftWith (plan n) x = ifft x within rounding"
          (allOf planSizes (fn n =>
             let val x = noiseC (n + 41, n)
             in closeC (F.ifftWith (F.plan n) x, F.ifft x)
             end))
      val () =
        Harness.check "a plan gives the same answer every time it is used"
          (allOf [8, 12, 100] (fn n =>
             let
               val p = F.plan n
               val x = noiseC (n + 42, n)
               val y = noiseC (n + 43, n)
               val first = F.fftWith p x
               val _ = F.fftWith p y
               val _ = F.ifftWith p y
             in
               sameC (F.fftWith p x, first) andalso
               closeC (F.ifftWith p first, x)
             end))
      val () =
        Harness.check "fftWith on the wrong length raises Shape"
          (raisesShape (fn () => F.fftWith (F.plan 8) (noiseC (1, 7))) andalso
           raisesShape (fn () => F.fftWith (F.plan 12) (noiseC (1, 16))) andalso
           raisesShape (fn () => F.fftWith (F.plan 0) (noiseC (1, 1))) andalso
           raisesShape (fn () => F.fftWith (F.plan 4) (emptyC ())))
      val () =
        Harness.check "ifftWith on the wrong length raises Shape"
          (raisesShape (fn () => F.ifftWith (F.plan 8) (noiseC (1, 9))) andalso
           raisesShape (fn () => F.ifftWith (F.plan 5) (noiseC (1, 4))))
      val () =
        Harness.check "plan of a negative length raises Shape"
          (raisesShape (fn () => F.plan ~1) andalso raisesShape (fn () => F.plan ~1024))
      val () =
        Harness.check "twiddles on the axes are exact: fftAccurate [0,1,0,0] = [1,-i,-1,i]"
          (sameC (F.fftAccurate (rcarr [0.0, 1.0, 0.0, 0.0]),
                  carr [(1.0, 0.0), (0.0, ~1.0), (~1.0, 0.0), (0.0, 1.0)]))
      val () =
        Harness.check "integer input to a power-of-two fftAccurate of length 8 sums exactly at bin 0 and n/2"
          (let
             val out = F.fftAccurate (rcarr [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0])
           in
             Real.== (C.re (Array.sub (out, 0)), 36.0) andalso
             Real.== (C.im (Array.sub (out, 0)), 0.0) andalso
             Real.== (C.re (Array.sub (out, 4)), ~4.0) andalso
             Real.== (C.im (Array.sub (out, 4)), 0.0)
           end)

      val () = Harness.section "Split real/imaginary arrays"
      val () =
        Harness.check "fftRI = fftAccurate on the zipped input, bit for bit, and fft within rounding"
          (allOf planSizes (fn n =>
             let
               val x = noiseC (n + 44, n)
               val (re, im) = F.fftRI (reOf x, imOf x)
               val want = F.fftAccurate x
               val old = F.fft x
             in
               sameR (re, reOf want) andalso sameR (im, imOf want) andalso
               closeR (re, reOf old) andalso closeR (im, imOf old)
             end))
      val () =
        Harness.check "ifftRI = ifftAccurate on the zipped input, bit for bit, and ifft within rounding"
          (allOf planSizes (fn n =>
             let
               val x = noiseC (n + 45, n)
               val (re, im) = F.ifftRI (reOf x, imOf x)
               val want = F.ifftAccurate x
               val old = F.ifft x
             in
               sameR (re, reOf want) andalso sameR (im, imOf want) andalso
               closeR (re, reOf old) andalso closeR (im, imOf old)
             end))
      val () =
        Harness.check "fftRIWith / ifftRIWith agree with fftRI / ifftRI"
          (allOf planSizes (fn n =>
             let
               val p = F.plan n
               val re = noise (n + 46, n)
               val im = noise (n + 47, n)
               val (a, b) = F.fftRIWith p (re, im)
               val (c, d) = F.fftRI (re, im)
               val (e, f) = F.ifftRIWith p (re, im)
               val (g, h) = F.ifftRI (re, im)
             in
               sameR (a, c) andalso sameR (b, d) andalso
               sameR (e, g) andalso sameR (f, h)
             end))
      val () =
        Harness.check "ifftRI (fftRI x) = x, n = 1..40"
          (allOf (range (1, 40)) (fn n =>
             let
               val re = noise (n + 48, n)
               val im = noise (n + 49, n)
               val (a, b) = F.ifftRI (F.fftRI (re, im))
             in
               closeR (a, re) andalso closeR (b, im)
             end))
      val () =
        Harness.check "fftRI leaves its arguments alone and returns fresh arrays"
          (allOf [0, 1, 8, 12] (fn n =>
             let
               val re = noise (n + 50, n)
               val im = noise (n + 51, n)
               val keepRe = copyRe re
               val keepIm = copyRe im
               val (a, b) = F.fftRI (re, im)
               val (c, d) = F.ifftRI (re, im)
               val () = Array.modify (fn _ => 99.0) a
               val () = Array.modify (fn _ => 99.0) b
               val () = Array.modify (fn _ => 99.0) c
               val () = Array.modify (fn _ => 99.0) d
             in
               sameR (re, keepRe) andalso sameR (im, keepIm)
             end))
      val () =
        Harness.check "the same array may be passed as both parts"
          (let
             val x = noise (3, 16)
             val (a, b) = F.fftRI (x, x)
             val want = F.fftAccurate (Array.tabulate (16, fn i =>
                          C.complex (Array.sub (x, i), Array.sub (x, i))))
           in
             sameR (a, reOf want) andalso sameR (b, imOf want)
           end)
      val () =
        Harness.check "unequal lengths raise Shape"
          (raisesShape (fn () => F.fftRI (noise (1, 4), noise (1, 5))) andalso
           raisesShape (fn () => F.ifftRI (noise (1, 5), noise (1, 4))) andalso
           raisesShape (fn () => F.fftRIWith (F.plan 4) (noise (1, 4), emptyR)) andalso
           raisesShape (fn () => F.ifftRIWith (F.plan 4) (emptyR, noise (1, 4))))
      val () =
        Harness.check "a plan of the wrong length raises Shape"
          (raisesShape (fn () => F.fftRIWith (F.plan 4) (noise (1, 8), noise (2, 8))) andalso
           raisesShape (fn () => F.ifftRIWith (F.plan 9) (noise (1, 8), noise (2, 8))))
    in
      ()
    end

  fun halfTests () =
    let
      val () = Harness.section "rfftHalf / irfftHalf"
      val halfSizes = range (1, 33) @ [64, 100, 127, 256, 1000]
      fun firstBins (n, full : C.t array) =
        Array.tabulate (n div 2 + 1, fn k => Array.sub (full, k))
      val () =
        List.app
          (fn n =>
            let val x = noise (n + 60, n)
            in
              Harness.check
                ("rfftHalf = bins 0.." ^ Int.toString (n div 2) ^ " of rfft, n = "
                 ^ Int.toString n)
                (closeC (F.rfftHalf x, firstBins (n, F.rfft x)))
            end)
          halfSizes
      val () =
        List.app
          (fn n =>
            let val x = noise (n + 61, n)
            in
              Harness.check ("irfftHalf (n, rfftHalf x) = x, n = " ^ Int.toString n)
                (closeR (F.irfftHalf (n, F.rfftHalf x), x))
            end)
          halfSizes
      val () =
        Harness.check "irfftHalf = irfft of the Hermitian extension"
          (allOf halfSizes (fn n =>
             let
               val half = firstBins (n, F.rfft (noise (n + 62, n)))
             in
               closeR (F.irfftHalf (n, half), F.irfft (hermitian (n, half)))
             end))
      val () =
        Harness.check "irfftHalf ignores the imaginary part of bin 0 and of bin n/2"
          (allOf halfSizes (fn n =>
             let
               val half = firstBins (n, F.rfft (noise (n + 63, n)))
               val dirty =
                 Array.tabulate
                   (Array.length half, fn k =>
                     let val z = Array.sub (half, k)
                     in
                       if k = 0 orelse (n mod 2 = 0 andalso k = n div 2)
                       then C.complex (C.re z, 3.0)
                       else z
                     end)
             in
               sameR (F.irfftHalf (n, dirty), F.irfftHalf (n, half))
             end))
      val () =
        Harness.check "bin 0 and the Nyquist bin are exactly real"
          (allOf [2, 4, 6, 8, 10, 16, 30, 64, 100] (fn n =>
             let val s = F.rfftHalf (noise (n + 64, n))
             in
               Real.== (C.im (Array.sub (s, 0)), 0.0) andalso
               Real.== (C.im (Array.sub (s, n div 2)), 0.0)
             end))
      val () =
        Harness.check "rfftHalf [1,2,3,4] = [10, -2+2i, -2]"
          (closeC (F.rfftHalf (rarr [1.0, 2.0, 3.0, 4.0]),
                   carr [(10.0, 0.0), (~2.0, 2.0), (~2.0, 0.0)]))
      val () =
        Harness.check "a cosine at bin 3 of 16 is a single peak of height n/2"
          (let
             val n = 16
             val x = Array.tabulate (n, fn j =>
                       Math.cos (2.0 * pi * 3.0 * real j / real n))
           in
             closeC (F.rfftHalf x,
                     Array.tabulate (9, fn k =>
                       C.complex (if k = 3 then 8.0 else 0.0, 0.0)))
           end)
      val () = Harness.checkInt "rfftHalf [] is empty" (0, Array.length (F.rfftHalf emptyR))
      val () =
        Harness.checkInt "irfftHalf (0, []) is empty"
          (0, Array.length (F.irfftHalf (0, emptyC ())))
      val () =
        Harness.check "bin counts: n div 2 + 1"
          (allOf (range (1, 20)) (fn n =>
             Array.length (F.rfftHalf (noise (1, n))) = n div 2 + 1))
      val () =
        Harness.check "even and odd lengths share a bin count but invert differently"
          (let
             val half = carr [(6.0, 0.0), (1.0, ~2.0), (0.5, 0.25)]
           in
             Array.length (F.irfftHalf (4, half)) = 4 andalso
             Array.length (F.irfftHalf (5, half)) = 5
           end)
      val () =
        Harness.check "irfftHalf with the wrong number of bins raises Shape"
          (raisesShape (fn () => F.irfftHalf (8, noiseC (1, 4))) andalso
           raisesShape (fn () => F.irfftHalf (8, noiseC (1, 8))) andalso
           raisesShape (fn () => F.irfftHalf (7, noiseC (1, 5))) andalso
           raisesShape (fn () => F.irfftHalf (1, emptyC ())) andalso
           raisesShape (fn () => F.irfftHalf (0, noiseC (1, 1))))
      val () =
        Harness.check "irfftHalf with a negative length raises Shape"
          (raisesShape (fn () => F.irfftHalf (~1, emptyC ())) andalso
           raisesShape (fn () => F.irfftHalf (~4, noiseC (1, 1))))
      val () =
        Harness.check "rfftHalf and irfftHalf leave their inputs alone"
          (allOf [8, 9] (fn n =>
             let
               val x = noise (n, n)
               val keep = copyRe x
               val s = F.rfftHalf x
               val keepS = copyC s
               val _ = F.irfftHalf (n, s)
             in
               sameR (x, keep) andalso sameC (s, keepS)
             end))
    in
      ()
    end

  fun correlationTests () =
    let
      val () = Harness.section "convolveC"
      val pairs =
        [(1, 1), (1, 6), (6, 1), (8, 8), (9, 9), (9, 30), (30, 9), (17, 17),
         (64, 65), (120, 40)]
      val () =
        List.app
          (fn (la, lb) =>
            let
              val a = noiseC (la + 70, la)
              val b = noiseC (lb + 71, lb)
            in
              Harness.check
                ("convolveC = direct sum, lengths " ^ Int.toString la ^ " * "
                 ^ Int.toString lb)
                (closeC (F.convolveC (a, b), naiveConvC (a, b)))
            end)
          pairs
      val () =
        Harness.check "convolveC on real-valued input = convolve"
          (allOf [3, 12, 50] (fn n =>
             let
               val a = noise (n + 72, n)
               val b = noise (n + 73, n + 4)
             in
               closeC (F.convolveC (toC a, toC b), toC (F.convolve (a, b)))
             end))
      val () =
        Harness.check "convolveC (a, a) with one shared array"
          (allOf [5, 40] (fn n =>
             let val a = noiseC (n + 74, n)
             in closeC (F.convolveC (a, a), naiveConvC (a, a))
             end))
      val () =
        Harness.check "(1 + i) * (1 - i) = 2, exactly"
          (sameC (F.convolveC (carr [(1.0, 1.0)], carr [(1.0, ~1.0)]), carr [(2.0, 0.0)]))
      val () =
        Harness.check "convolveC with an empty operand is empty"
          (Array.length (F.convolveC (emptyC (), noiseC (1, 3))) = 0 andalso
           Array.length (F.convolveC (noiseC (1, 3), emptyC ())) = 0 andalso
           Array.length (F.convolveC (emptyC (), emptyC ())) = 0)

      val () = Harness.section "circularConvolve"
      val () =
        List.app
          (fn n =>
            let
              val a = noise (n + 75, n)
              val b = noise (n + 76, n)
            in
              Harness.check ("circularConvolve = direct sum, n = " ^ Int.toString n)
                (closeR (F.circularConvolve (a, b), naiveCircular (a, b)))
            end)
          (range (1, 20) @ [32, 45, 100, 128])
      val () =
        Harness.check "convolving with a unit impulse at s rotates by s"
          (allOf [5, 8, 9, 16, 21] (fn n =>
             let
               val a = noise (n + 77, n)
               val s = 2
               val delta = Array.tabulate (n, fn i => if i = s then 1.0 else 0.0)
             in
               closeR (F.circularConvolve (a, delta),
                       Array.tabulate (n, fn i => Array.sub (a, (i - s + n) mod n)))
             end))
      val () =
        Harness.check "circularConvolve [1,2,3] [1,1,0] = [4,3,5], exactly"
          (sameR (F.circularConvolve (rarr [1.0, 2.0, 3.0], rarr [1.0, 1.0, 0.0]),
                  rarr [4.0, 3.0, 5.0]))
      val () =
        Harness.check "circularConvolve (a, a) with one shared array"
          (allOf [4, 12, 64] (fn n =>
             let val a = noise (n + 78, n)
             in closeR (F.circularConvolve (a, a), naiveCircular (a, a))
             end))
      val () =
        Harness.check "circularConvolve of unequal lengths raises Shape"
          (raisesShape (fn () => F.circularConvolve (noise (1, 4), noise (1, 5))) andalso
           raisesShape (fn () => F.circularConvolve (noise (1, 20), noise (1, 16))) andalso
           raisesShape (fn () => F.circularConvolve (emptyR, noise (1, 1))))
      val () =
        Harness.checkInt "circularConvolve ([], []) is empty"
          (0, Array.length (F.circularConvolve (emptyR, emptyR)))

      val () = Harness.section "correlate / autocorrelate"
      val () =
        List.app
          (fn (la, lb) =>
            let
              val a = noise (la + 79, la)
              val b = noise (lb + 80, lb)
            in
              Harness.check
                ("correlate = direct sum, lengths " ^ Int.toString la ^ ", "
                 ^ Int.toString lb)
                (closeR (F.correlate (a, b), naiveCorrelate (a, b)))
            end)
          [(1, 1), (1, 4), (4, 1), (3, 5), (5, 3), (8, 8), (9, 9), (9, 40),
           (40, 9), (50, 50), (100, 31)]
      val () =
        Harness.check "correlate [1,2,3] [0,1,0.5] = [0.5, 2, 3.5, 3, 0], exactly"
          (sameR (F.correlate (rarr [1.0, 2.0, 3.0], rarr [0.0, 1.0, 0.5]),
                  rarr [0.5, 2.0, 3.5, 3.0, 0.0]))
      val () =
        Harness.check "correlate (a, b) is correlate (b, a) reversed"
          (allOf [4, 30] (fn n =>
             let
               val a = noise (n + 81, n)
               val b = noise (n + 82, n + 3)
               val ab = F.correlate (a, b)
               val ba = F.correlate (b, a)
               val len = Array.length ab
             in
               closeR (ab, Array.tabulate (len, fn i => Array.sub (ba, len - 1 - i)))
             end))
      val () =
        Harness.check "a delayed copy peaks at the delay"
          (let
             val b = noise (83, 40)
             val delay = 7
             val a = Array.tabulate (60, fn i =>
                       if i >= delay andalso i < delay + 40
                       then Array.sub (b, i - delay) else 0.0)
             val c = F.correlate (a, b)
             val (best, _) =
               Array.foldli
                 (fn (i, v, (bi, bv)) => if v > bv then (i, v) else (bi, bv))
                 (0, Array.sub (c, 0)) c
           in
             best - (Array.length b - 1) = delay
           end)
      val () =
        Harness.check "correlate with an empty operand is empty"
          (Array.length (F.correlate (emptyR, noise (1, 3))) = 0 andalso
           Array.length (F.correlate (noise (1, 3), emptyR)) = 0)
      val acSizes = [1, 2, 3, 8, 9, 10, 31, 64, 100]
      val () =
        List.app
          (fn n =>
            let val x = noise (n + 84, n)
            in
              Harness.check ("autocorrelate = direct sum, n = " ^ Int.toString n)
                (closeR (F.autocorrelate x, naiveCorrelate (x, x)))
            end)
          acSizes
      val () =
        Harness.check "autocorrelate is exactly symmetric about lag 0"
          (allOf acSizes (fn n =>
             let
               val c = F.autocorrelate (noise (n + 85, n))
               val len = Array.length c
             in
               len = 2 * n - 1 andalso
               sameR (c, Array.tabulate (len, fn i => Array.sub (c, len - 1 - i)))
             end))
      val () =
        Harness.check "lag 0 is the signal energy and the largest entry"
          (allOf acSizes (fn n =>
             let
               val x = noise (n + 86, n)
               val c = F.autocorrelate x
               val e = energyR x
               val mid = Array.sub (c, n - 1)
             in
               Real.abs (mid - e) <= tol * Real.max (1.0, e) andalso
               Array.all (fn v => v <= mid + tol) c
             end))
      val () =
        Harness.check "autocorrelate [1,2,3] = [3,8,14,8,3], exactly"
          (sameR (F.autocorrelate (rarr [1.0, 2.0, 3.0]),
                  rarr [3.0, 8.0, 14.0, 8.0, 3.0]))
      val () =
        Harness.checkInt "autocorrelate [] is empty" (0, Array.length (F.autocorrelate emptyR))
      val () =
        Harness.check "correlate and autocorrelate leave their inputs alone"
          (allOf [5, 30] (fn n =>
             let
               val a = noise (n, n)
               val b = noise (n + 1, n)
               val keepA = copyRe a
               val keepB = copyRe b
               val _ = F.correlate (a, b)
               val _ = F.autocorrelate a
               val _ = F.circularConvolve (a, b)
             in
               sameR (a, keepA) andalso sameR (b, keepB)
             end))
    in
      ()
    end

  fun helperTests () =
    let
      val () = Harness.section "fftshift / ifftshift"
      fun ints xs = Array.foldr (op ::) [] xs
      val () =
        Harness.checkIntList "fftshift, n = 6"
          ([3, 4, 5, 0, 1, 2], ints (F.fftshift (Array.fromList [0, 1, 2, 3, 4, 5])))
      val () =
        Harness.checkIntList "fftshift, n = 5"
          ([3, 4, 0, 1, 2], ints (F.fftshift (Array.fromList [0, 1, 2, 3, 4])))
      val () =
        Harness.checkIntList "ifftshift, n = 6"
          ([3, 4, 5, 0, 1, 2], ints (F.ifftshift (Array.fromList [0, 1, 2, 3, 4, 5])))
      val () =
        Harness.checkIntList "ifftshift, n = 5"
          ([2, 3, 4, 0, 1], ints (F.ifftshift (Array.fromList [0, 1, 2, 3, 4])))
      val () =
        Harness.check "ifftshift (fftshift a) = a = fftshift (ifftshift a), n = 0..12"
          (allOf (range (0, 12)) (fn n =>
             let val a = Array.tabulate (n, fn i => i)
             in
               ints (F.ifftshift (F.fftshift a)) = ints a andalso
               ints (F.fftshift (F.ifftshift a)) = ints a
             end))
      val () =
        Harness.checkStringList "fftshift works on any element type"
          (["c", "a", "b"], Array.foldr (op ::) [] (F.fftshift (Array.fromList ["a", "b", "c"])))
      val () =
        Harness.check "fftshift puts the zero frequency at index n div 2"
          (allOf (range (1, 12)) (fn n =>
             let val f = F.fftshift (F.fftfreq (n, 1.0))
             in
               Real.== (Array.sub (f, n div 2), 0.0) andalso
               allOf (range (1, n - 1)) (fn i => Array.sub (f, i) > Array.sub (f, i - 1))
             end))
      val () =
        Harness.check "fftshift returns a fresh array"
          (let
             val a = Array.fromList [1, 2, 3]
             val b = F.fftshift a
             val () = Array.update (b, 0, 9)
           in
             ints a = [1, 2, 3]
           end)

      val () = Harness.section "fftfreq / rfftfreq"
      val () =
        Harness.check "fftfreq (8, 0.125) = [0,1,2,3,-4,-3,-2,-1]"
          (sameR (F.fftfreq (8, 0.125),
                  rarr [0.0, 1.0, 2.0, 3.0, ~4.0, ~3.0, ~2.0, ~1.0]))
      val () =
        Harness.check "fftfreq (5, 0.2) = [0,1,2,-2,-1]"
          (closeR (F.fftfreq (5, 0.2), rarr [0.0, 1.0, 2.0, ~2.0, ~1.0]))
      val () =
        Harness.check "fftfreq (4, 1.0) = [0, 0.25, -0.5, -0.25]"
          (sameR (F.fftfreq (4, 1.0), rarr [0.0, 0.25, ~0.5, ~0.25]))
      val () =
        Harness.check "rfftfreq (8, 0.125) = [0,1,2,3,4]"
          (sameR (F.rfftfreq (8, 0.125), rarr [0.0, 1.0, 2.0, 3.0, 4.0]))
      val () =
        Harness.check "rfftfreq (5, 0.2) = [0,1,2]"
          (closeR (F.rfftfreq (5, 0.2), rarr [0.0, 1.0, 2.0]))
      val () =
        Harness.check "rfftfreq has one entry per rfftHalf bin, n = 0..20"
          (allOf (range (0, 20)) (fn n =>
             Array.length (F.rfftfreq (n, 1.0))
             = Array.length (F.rfftHalf (noise (1, n)))))
      val () =
        Harness.check "rfftfreq agrees with fftfreq up to the sign of the Nyquist bin"
          (allOf (range (1, 20)) (fn n =>
             let
               val full = F.fftfreq (n, 0.5)
               val half = F.rfftfreq (n, 0.5)
             in
               allOf (range (0, n div 2)) (fn k =>
                 Real.== (Real.abs (Array.sub (full, k)), Array.sub (half, k)))
             end))
      val () =
        Harness.check "the peak of a sampled sine sits at its frequency"
          (let
             val n = 64
             val rate = 256.0
             val x = Array.tabulate (n, fn j =>
                       Math.sin (2.0 * pi * 40.0 * real j / rate))
             val p = F.power (F.rfftHalf x)
             val freqs = F.rfftfreq (n, 1.0 / rate)
             val (best, _) =
               Array.foldli
                 (fn (i, v, (bi, bv)) => if v > bv then (i, v) else (bi, bv))
                 (0, Array.sub (p, 0)) p
           in
             Real.abs (Array.sub (freqs, best) - 40.0) <= 1E~9
           end)
      val () = Harness.checkInt "fftfreq (0, 1.0) is empty" (0, Array.length (F.fftfreq (0, 1.0)))
      val () =
        Harness.check "negative lengths raise Shape"
          (raisesShape (fn () => F.fftfreq (~1, 1.0)) andalso
           raisesShape (fn () => F.rfftfreq (~1, 1.0)))

      val () = Harness.section "nextFastLen / zeroPad"
      val () =
        Harness.checkIntList "nextFastLen of 0,1,2,3,4,5,8,9,1000,1024,1025"
          ([1, 1, 2, 4, 4, 8, 8, 16, 1024, 1024, 2048],
           List.map F.nextFastLen [0, 1, 2, 3, 4, 5, 8, 9, 1000, 1024, 1025])
      val () = Harness.checkInt "nextFastLen of a negative number is 1" (1, F.nextFastLen ~5)
      val big = ref 1073741824
      val () =
        Harness.checkInt "nextFastLen 2^30 = 2^30" (!big, F.nextFastLen (!big))
      val () =
        Harness.checkInt "nextFastLen (2^29 + 1) = 2^30" (!big, F.nextFastLen (!big div 2 + 1))
      val () =
        Harness.check "nextFastLen above 2^30 raises Shape rather than Overflow"
          (raisesShape (fn () => F.nextFastLen (!big + 1)))
      val () =
        Harness.check "zeroPad 5 [a, b] = [a, b, 0, 0, 0]"
          (sameC (F.zeroPad 5 (carr [(1.0, 2.0), (3.0, 4.0)]),
                  carr [(1.0, 2.0), (3.0, 4.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0)]))
      val () =
        Harness.check "zeroPad to the same length is a fresh copy"
          (let
             val a = carr [(1.0, 2.0), (3.0, 4.0)]
             val b = F.zeroPad 2 a
             val () = Array.update (b, 0, C.complex (0.0, 0.0))
           in
             sameC (a, carr [(1.0, 2.0), (3.0, 4.0)])
           end)
      val () =
        Harness.check "zeroPad 3 [] = three zeros; zeroPad 0 [] = []"
          (sameC (F.zeroPad 3 (emptyC ()), carr [(0.0, 0.0), (0.0, 0.0), (0.0, 0.0)])
           andalso Array.length (F.zeroPad 0 (emptyC ())) = 0)
      val () =
        Harness.check "zeroPad to a shorter length raises Shape"
          (raisesShape (fn () => F.zeroPad 1 (noiseC (1, 2))) andalso
           raisesShape (fn () => F.zeroPad ~1 (emptyC ())))
      val () =
        Harness.check "padding to nextFastLen interpolates the spectrum: every second bin is the original"
          (let
             val x = noiseC (90, 8)
             val fx = F.fft x
             val fp = F.fft (F.zeroPad 16 x)
           in
             closeC (Array.tabulate (8, fn k => Array.sub (fp, 2 * k)), fx)
           end)

      val () = Harness.section "fftNorm / ifftNorm"
      val normSizes = [1, 2, 5, 8, 12, 33, 64]
      fun scaled (s, xs : C.t array) =
        Array.tabulate (Array.length xs, fn i => C.scale (s, Array.sub (xs, i)))
      val () =
        Harness.check "Backward is fftAccurate / ifftAccurate, bit for bit, and fft / ifft within rounding"
          (allOf normSizes (fn n =>
             let val x = noiseC (n + 91, n)
             in
               sameC (F.fftNorm F.Backward x, F.fftAccurate x) andalso
               sameC (F.ifftNorm F.Backward x, F.ifftAccurate x) andalso
               closeC (F.fftNorm F.Backward x, F.fft x) andalso
               closeC (F.ifftNorm F.Backward x, F.ifft x)
             end))
      val () =
        Harness.check "Ortho is fft / sqrt n and ifft * sqrt n"
          (allOf normSizes (fn n =>
             let
               val x = noiseC (n + 92, n)
               val r = Math.sqrt (real n)
             in
               closeC (F.fftNorm F.Ortho x, scaled (1.0 / r, F.fft x)) andalso
               closeC (F.ifftNorm F.Ortho x, scaled (r, F.ifft x))
             end))
      val () =
        Harness.check "Forward is fft / n and ifft * n"
          (allOf normSizes (fn n =>
             let val x = noiseC (n + 93, n)
             in
               closeC (F.fftNorm F.Forward x, scaled (1.0 / real n, F.fft x)) andalso
               closeC (F.ifftNorm F.Forward x, scaled (real n, F.ifft x))
             end))
      val () =
        Harness.check "ifftNorm m (fftNorm m x) = x for each m"
          (allOf normSizes (fn n =>
             let val x = noiseC (n + 94, n)
             in
               List.all (fn m => closeC (F.ifftNorm m (F.fftNorm m x), x))
                 [F.Backward, F.Ortho, F.Forward]
             end))
      val () =
        Harness.check "Ortho preserves energy"
          (allOf normSizes (fn n =>
             let
               val x = noiseC (n + 95, n)
               val e = energyC x
             in
               Real.abs (energyC (F.fftNorm F.Ortho x) - e) <= tol * Real.max (1.0, e)
             end))
      val () =
        Harness.check "Forward of a constant c is c at bin 0"
          (closeC (F.fftNorm F.Forward (rcarr [3.0, 3.0, 3.0, 3.0, 3.0, 3.0]),
                   rcarr [3.0, 0.0, 0.0, 0.0, 0.0, 0.0]))
      val () =
        Harness.check "every norm maps [] to []"
          (List.all
             (fn m =>
               Array.length (F.fftNorm m (emptyC ())) = 0 andalso
               Array.length (F.ifftNorm m (emptyC ())) = 0)
             [F.Backward, F.Ortho, F.Forward])

      val () = Harness.section "power / phase"
      val () =
        Harness.check "power [3+4i, -1, 0, 2i] = [25, 1, 0, 4]"
          (sameR (F.power (carr [(3.0, 4.0), (~1.0, 0.0), (0.0, 0.0), (0.0, 2.0)]),
                  rarr [25.0, 1.0, 0.0, 4.0]))
      val () =
        Harness.check "phase [1, i, -1, -i, 0] = [0, pi/2, pi, -pi/2, 0]"
          (closeR (F.phase (carr [(1.0, 0.0), (0.0, 1.0), (~1.0, 0.0), (0.0, ~1.0),
                                  (0.0, 0.0)]),
                   rarr [0.0, pi / 2.0, pi, ~pi / 2.0, 0.0]))
      val () =
        Harness.check "power = |z|^2 and phase = arg z"
          (let
             val x = noiseC (96, 50)
           in
             closeR (F.power x,
                     Array.tabulate (50, fn i =>
                       let val a = C.abs (Array.sub (x, i)) in a * a end))
             andalso
             closeR (F.phase x, Array.tabulate (50, fn i => C.arg (Array.sub (x, i))))
           end)
      val () =
        Harness.check "sqrt power * exp (i phase) rebuilds the spectrum"
          (let
             val x = noiseC (97, 40)
             val p = F.power x
             val ph = F.phase x
           in
             closeC (Array.tabulate (40, fn i =>
                       C.fromPolar {r = Math.sqrt (Array.sub (p, i)),
                                    theta = Array.sub (ph, i)}),
                     x)
           end)
      val () =
        Harness.check "power and phase of [] are empty"
          (Array.length (F.power (emptyC ())) = 0 andalso
           Array.length (F.phase (emptyC ())) = 0)
    in
      ()
    end

  (* ====================================================================
     Third suite, added after review.

     `frozenTests`: the nine original functions return what the first release
     returned. Only values that do not depend on the platform's libm are
     pinned (transforms of length <= 4, whose twiddles are cos/sin of
     multiples of pi/2, plus signed zeros and NaN propagation); the full
     bit-for-bit comparison against the first release is a separate
     differential run, not part of this suite.

     `variantTests`: the plan-kernel variants of those nine functions.

     `reviewTests`: one regression test per review finding.
     ==================================================================== *)

  fun isNegZero x = Real.== (x, 0.0) andalso Real.signBit x
  fun isPosZero x = Real.== (x, 0.0) andalso not (Real.signBit x)
  fun allNaN (xs : real array) = Array.all Real.isNan xs

  fun frozenTests () =
    let
      val () = Harness.section "Original functions keep the first release's results"
      val nan = Real.posInf - Real.posInf
      val spec4 = carr [(1.0, 2.0), (~3.0, 0.5), (0.25, ~1.0), (7.0, 7.0)]
      val () =
        Harness.check "ifft [1,0,0,0]: 0.25 everywhere, imaginary zeros signed -, +, -, -"
          (let
             val out = F.ifft (rcarr [1.0, 0.0, 0.0, 0.0])
             fun im k = C.im (Array.sub (out, k))
           in
             Array.all (fn z => Real.== (C.re z, 0.25)) out andalso
             isNegZero (im 0) andalso isPosZero (im 1) andalso
             isNegZero (im 2) andalso isNegZero (im 3)
           end)
      val () =
        Harness.check "fft [0,1,0,0] keeps cos (pi/2) = 6.1e-17 in bins 1 and 3"
          (sameC (F.fft (rcarr [0.0, 1.0, 0.0, 0.0]),
                  carr [(1.0, 0.0), (6.123233995736766E~17, ~1.0), (~1.0, 0.0),
                        (~6.123233995736766E~17, 1.0)]))
      val () =
        Harness.check "rfft [-2,5,1,-3] = [1, -2.9999999999999996-8i, -3, -3.0000000000000004+8i]"
          (sameC (F.rfft (rarr [~2.0, 5.0, 1.0, ~3.0]),
                  carr [(1.0, 0.0), (~2.9999999999999996, ~8.0), (~3.0, 0.0),
                        (~3.0000000000000004, 8.0)]))
      val () =
        Harness.check "ifft of a 4-point spectrum, bit for bit"
          (sameC (F.ifft spec4,
                  carr [(1.3125, 2.125), (1.8124999999999998, ~1.75),
                        (~0.6875, ~1.625), (~1.4374999999999998, 3.25)]))
      val () =
        Harness.check "irfft of the same spectrum is its real part, bit for bit"
          (sameR (F.irfft spec4,
                  rarr [1.3125, 1.8124999999999998, ~0.6875, ~1.4374999999999998]))
      val () =
        Harness.check "fft2 of a 2 x 2 matrix, bit for bit"
          (let
             val out =
               F.fft2 (Array.fromList
                         [carr [(1.0, 2.0), (~3.0, 0.5)], carr [(0.25, ~1.0), (7.0, 7.0)]])
           in
             sameC (Array.sub (out, 0), carr [(5.25, 8.5), (~2.75, ~6.5)]) andalso
             sameC (Array.sub (out, 1), carr [(~9.25, ~3.5), (10.75, 9.5)])
           end)
      val () =
        Harness.check "convolve ([0.1,0.2], [0.3,0.4,0.5]) keeps the FFT path's rounding"
          (sameR (F.convolve (rarr [0.1, 0.2], rarr [0.3, 0.4, 0.5]),
                  rarr [0.030000000000000006, 0.10000000000000003,
                        0.13000000000000003, 0.10000000000000003]))
      val () =
        Harness.check "convolve with a NaN in a short operand is NaN in every output"
          (allNaN (F.convolve (rarr [nan, 1.0], rarr [~2.0, 5.0])) andalso
           allNaN (F.convolve (rarr [1.0, 2.0, nan], rarr [~2.0, 5.0, 1.0])))
      val () =
        Harness.check "dct [inf,1,1,1] is NaN in every output"
          (allNaN (F.dct (rarr [Real.posInf, 1.0, 1.0, 1.0])))
      val () =
        Harness.check "fft [0,0,0]: bin 0 is +0 - 0i"
          (let val z = Array.sub (F.fft (rcarr [0.0, 0.0, 0.0]), 0)
           in isPosZero (C.re z) andalso isNegZero (C.im z)
           end)
      val () =
        Harness.check "rfft x = fft (x + 0i) and irfft X = Re (ifft X), bit for bit, n = 1..40"
          (allOf (range (1, 40)) (fn n =>
             let
               val x = noise (n + 5, n)
               val s = noiseC (n + 6, n)
             in
               sameC (F.rfft x, F.fft (toC x)) andalso
               sameR (F.irfft s, reOf (F.ifft s))
             end))
    in
      ()
    end

  fun variantTests () =
    let
      val () = Harness.section "fftAccurate / ifftAccurate / rfftAccurate / irfftAccurate"
      val () =
        List.app
          (fn n =>
            let val x = noiseC (n, n)
            in
              Harness.check ("fftAccurate = direct DFT within 1e-12, n = " ^ Int.toString n)
                (tightC (F.fftAccurate x, dft x))
            end)
          sizes
      val () =
        Harness.check "fftAccurate = fft and ifftAccurate = ifft within rounding, every size above"
          (allOf sizes (fn n =>
             let val x = noiseC (n + 1, n)
             in
               closeC (F.fftAccurate x, F.fft x) andalso
               closeC (F.ifftAccurate x, F.ifft x)
             end))
      val () =
        Harness.check "ifftAccurate (fftAccurate x) = x within 1e-12, every size above"
          (allOf sizes (fn n =>
             let val x = noiseC (n + 2, n)
             in tightC (F.ifftAccurate (F.fftAccurate x), x)
             end))
      val () =
        Harness.check "rfftAccurate x = fftAccurate (x + 0i), bit for bit"
          (allOf sizes (fn n =>
             let val x = noise (n + 5, n)
             in sameC (F.rfftAccurate x, F.fftAccurate (toC x))
             end))
      val () =
        Harness.check "irfftAccurate X = Re (ifftAccurate X), bit for bit"
          (allOf sizes (fn n =>
             let val s = noiseC (n + 6, n)
             in sameR (F.irfftAccurate s, reOf (F.ifftAccurate s))
             end))
      val () =
        Harness.check "rfftAccurate = rfft and irfftAccurate = irfft within rounding"
          (allOf sizes (fn n =>
             let
               val x = noise (n + 7, n)
               val s = noiseC (n + 8, n)
             in
               closeC (F.rfftAccurate x, F.rfft x) andalso
               closeR (F.irfftAccurate s, F.irfft s)
             end))
      val () =
        Harness.check "rfftAccurate [-2,5,1,-3] = [1, -3-8i, -3, -3+8i], exactly"
          (sameC (F.rfftAccurate (rarr [~2.0, 5.0, 1.0, ~3.0]),
                  carr [(1.0, 0.0), (~3.0, ~8.0), (~3.0, 0.0), (~3.0, 8.0)]))
      val () =
        Harness.check "empty and singleton inputs"
          (Array.length (F.fftAccurate (emptyC ())) = 0 andalso
           Array.length (F.ifftAccurate (emptyC ())) = 0 andalso
           Array.length (F.rfftAccurate emptyR) = 0 andalso
           Array.length (F.irfftAccurate (emptyC ())) = 0 andalso
           sameC (F.fftAccurate (carr [(7.0, ~3.0)]), carr [(7.0, ~3.0)]) andalso
           sameC (F.ifftAccurate (carr [(7.0, ~3.0)]), carr [(7.0, ~3.0)]) andalso
           sameC (F.rfftAccurate (rarr [4.5]), carr [(4.5, 0.0)]) andalso
           sameR (F.irfftAccurate (carr [(4.5, 9.0)]), rarr [4.5]))
      val () =
        Harness.check "inputs are left alone and results are fresh"
          (allOf [1, 8, 12] (fn n =>
             let
               val x = noiseC (n, n)
               val keep = copyC x
               val r = noise (n, n)
               val keepR = copyRe r
               val y = F.fftAccurate x
               val () = Array.modify (fn _ => C.complex (9.0, 9.0)) y
               val _ = F.ifftAccurate x
               val _ = F.irfftAccurate x
               val _ = F.rfftAccurate r
             in
               sameC (x, keep) andalso sameR (r, keepR)
             end))

      val () = Harness.section "fft2Accurate / ifft2Accurate"
      val () =
        List.app
          (fn (r, c) =>
            let
              val m = Array.tabulate (r, fn i => noiseC (i + 31, c))
              val name = Int.toString r ^ " x " ^ Int.toString c
              val got = F.fft2Accurate m
              fun rows cmp (a, b) =
                Array.length a = Array.length b andalso
                allOf (range (0, r - 1))
                  (fn i => cmp (Array.sub (a, i), Array.sub (b, i)))
            in
              Harness.check ("fft2Accurate = direct within 1e-12, and fft2 within rounding, " ^ name)
                (rows tightC (got, naiveDft2 m) andalso rows closeC (got, F.fft2 m));
              Harness.check ("ifft2Accurate (fft2Accurate m) = m, " ^ name)
                (rows tightC (F.ifft2Accurate got, m))
            end)
          [(1, 1), (1, 7), (7, 1), (3, 5), (4, 8), (8, 4), (6, 10), (16, 16), (5, 32)]
      val () =
        Harness.check "ragged rows raise Shape; empty shapes are kept"
          (raisesShape (fn () =>
             F.fft2Accurate (Array.fromList [noiseC (1, 3), noiseC (2, 2)])) andalso
           raisesShape (fn () =>
             F.ifft2Accurate (Array.fromList [noiseC (1, 3), noiseC (2, 4)])) andalso
           Array.length (F.fft2Accurate (Array.fromList [])) = 0 andalso
           Array.length (F.ifft2Accurate (Array.fromList [])) = 0 andalso
           (let val out = F.fft2Accurate (Array.tabulate (3, fn _ => emptyC ()))
            in Array.length out = 3 andalso Array.all (fn r => Array.length r = 0) out
            end))

      val () = Harness.section "dctFast / idctFast"
      val dctSizes = range (1, 64) @ [100, 127, 256, 1000]
      val () =
        List.app
          (fn n =>
            let val x = noise (n + 20, n)
            in
              Harness.check ("dctFast = direct DCT-II within 1e-12, n = " ^ Int.toString n)
                (tightR (F.dctFast x, naiveDct x))
            end)
          dctSizes
      val () =
        List.app
          (fn n =>
            let val x = noise (n + 21, n)
            in
              Harness.check ("idctFast = direct DCT-III / n within 1e-12, n = " ^ Int.toString n)
                (tightR (F.idctFast x, naiveIdct x))
            end)
          dctSizes
      val () =
        Harness.check "dctFast = dct and idctFast = idct within rounding"
          (allOf dctSizes (fn n =>
             let val x = noise (n + 22, n)
             in closeR (F.dctFast x, F.dct x) andalso closeR (F.idctFast x, F.idct x)
             end))
      val () =
        Harness.check "idctFast (dctFast x) = x and dctFast (idctFast X) = X within 1e-12"
          (allOf (dctSizes @ [4096, 5000]) (fn n =>
             let val x = noise (n + 23, n)
             in
               tightR (F.idctFast (F.dctFast x), x) andalso
               tightR (F.dctFast (F.idctFast x), x)
             end))
      val () =
        Harness.check "the two families invert each other: idct (dctFast x) = x = idctFast (dct x)"
          (allOf [1, 2, 7, 8, 30, 64] (fn n =>
             let val x = noise (n + 24, n)
             in closeR (F.idct (F.dctFast x), x) andalso closeR (F.idctFast (F.dct x), x)
             end))
      val () =
        Harness.check "empty, singleton, untouched input"
          (Array.length (F.dctFast emptyR) = 0 andalso
           Array.length (F.idctFast emptyR) = 0 andalso
           sameR (F.dctFast (rarr [4.5]), rarr [4.5]) andalso
           sameR (F.idctFast (rarr [4.5]), rarr [4.5]) andalso
           allOf [8, 12] (fn n =>
             let
               val x = noise (n, n)
               val keep = copyRe x
               val _ = F.dctFast x
               val _ = F.idctFast x
             in
               sameR (x, keep)
             end))
      val () =
        Harness.check "dctFast [inf,1,1,1] is infinite, not NaN (dct gives NaN)"
          (Array.all (fn v => Real.== (v, Real.posInf))
             (F.dctFast (rarr [Real.posInf, 1.0, 1.0, 1.0])))

      val () = Harness.section "convolveFast"
      val convPairs =
        [(1, 1), (1, 5), (5, 1), (1, 40), (40, 1), (2, 2), (8, 8), (8, 9),
         (9, 8), (9, 9), (9, 10), (16, 16), (17, 40), (33, 31), (100, 64),
         (3, 200), (200, 3), (250, 250)]
      val () =
        List.app
          (fn (la, lb) =>
            let
              val a = noise (la, la)
              val b = noise (lb + 50, lb)
              val name = Int.toString la ^ " * " ^ Int.toString lb
            in
              Harness.check ("convolveFast = direct sum within 1e-12, lengths " ^ name)
                (tightR (F.convolveFast (a, b), naiveConv (a, b)))
            end)
          convPairs
      val () =
        Harness.check "convolveFast = convolve within rounding, and is commutative"
          (List.all
             (fn (la, lb) =>
               let
                 val a = noise (la + 1, la)
                 val b = noise (lb + 51, lb)
               in
                 closeR (F.convolveFast (a, b), F.convolve (a, b)) andalso
                 tightR (F.convolveFast (a, b), F.convolveFast (b, a))
               end)
             convPairs)
      val () =
        Harness.check "short operands convolve exactly for integer values"
          (sameR (F.convolveFast (rarr [1.0, 2.0, 3.0, 4.0, 5.0], rarr [1.0, 1.0, 1.0]),
                  rarr [1.0, 3.0, 6.0, 9.0, 12.0, 9.0, 5.0])
           andalso
           sameR (F.convolveFast (rarr [~2.0, 5.0, 1.0, ~3.0, 4.0], rarr [1.0, 2.0, 3.0]),
                  rarr [~2.0, 1.0, 5.0, 14.0, 1.0, ~1.0, 12.0])
           andalso
           sameR (F.convolveFast (rarr [1.0, 2.0, 3.0], rarr [0.0, 1.0, 0.5]),
                  rarr [0.0, 1.0, 2.5, 4.0, 1.5]))
      val () =
        Harness.check "a NaN in a short operand stays where it takes part: [nan, nan, 5]"
          (let
             val nan = Real.posInf - Real.posInf
             val out = F.convolveFast (rarr [nan, 1.0], rarr [~2.0, 5.0])
           in
             Real.isNan (Array.sub (out, 0)) andalso Real.isNan (Array.sub (out, 1))
             andalso Real.== (Array.sub (out, 2), 5.0)
           end)
      val () =
        Harness.check "convolveFast (a, a) with one shared array = with a copy"
          (allOf [1, 4, 9, 20, 100] (fn n =>
             let val a = noise (n + 2, n)
             in
               tightR (F.convolveFast (a, a), naiveConv (a, a)) andalso
               tightR (F.convolveFast (a, a), F.convolveFast (a, copyRe a))
             end))
      val () =
        Harness.check "empty operands give an empty result; operands are left alone"
          (Array.length (F.convolveFast (emptyR, emptyR)) = 0 andalso
           Array.length (F.convolveFast (emptyR, rarr [1.0, 2.0])) = 0 andalso
           Array.length (F.convolveFast (rarr [1.0, 2.0], emptyR)) = 0 andalso
           allOf [4, 20] (fn n =>
             let
               val a = noise (n, n)
               val b = noise (n + 1, n + 1)
               val keepA = copyRe a
               val keepB = copyRe b
               val _ = F.convolveFast (a, b)
               val _ = F.convolveFast (a, a)
             in
               sameR (a, keepA) andalso sameR (b, keepB)
             end))
    in
      ()
    end

  (* FNV-1a over the big-endian IEEE-754 bytes of each value: a fingerprint
     of a result's exact bits, printed as eight hex digits. *)
  fun bitsHash (feed : (real -> unit) -> unit) =
    let
      val h = ref (0wx811C9DC5 : Word32.word)
      fun byte (b : Word8.word) =
        h := Word32.* (Word32.xorb (!h, Word32.fromInt (Word8.toInt b)), 0w16777619)
      val () = feed (fn x => Word8Vector.app byte (PackRealBig.toBytes x))
    in
      StringCvt.padLeft #"0" 8 (Word32.fmt StringCvt.HEX (!h))
    end
  fun hashR (xs : real array) = bitsHash (fn put => Array.app put xs)
  fun hashC (xs : C.t array) =
    bitsHash (fn put => Array.app (fn z => (put (C.re z); put (C.im z))) xs)

  fun reviewTests () =
    let
      (* S1. The test names below carry a fingerprint of the result's bits, so
         `make verify-identical` fails if MLton and Poly/ML ever disagree in a
         single bit of a plan-kernel result. The sizes include tables of 1024
         entries and more, where a merged sin/cos call first showed. The
         fingerprints are not compared with fixed values: they depend on the
         platform's libm, and only agreement between the two compilers is
         claimed. *)
      val () = Harness.section "Plan kernel: both compilers produce the same bits"
      fun stamp (name, h) = Harness.check (name ^ " [" ^ h ^ "]") (String.size h mod 8 = 0)
      val () =
        List.app
          (fn n =>
            let
              val tag = ", n = " ^ Int.toString n
              val x = noiseC (n + 3, n)
              val r = noise (n + 4, n)
              val (a, b) = F.ifftRI (r, r)
            in
              stamp ("fftAccurate" ^ tag, hashC (F.fftAccurate x));
              stamp ("ifftRI" ^ tag, hashR a ^ hashR b);
              stamp ("rfftHalf" ^ tag, hashC (F.rfftHalf r));
              stamp ("irfftHalf" ^ tag,
                     hashR (F.irfftHalf (n, Array.tabulate (n div 2 + 1, fn k =>
                                               Array.sub (x, k)))));
              stamp ("dctFast" ^ tag, hashR (F.dctFast r));
              stamp ("idctFast" ^ tag, hashR (F.idctFast r));
              stamp ("autocorrelate" ^ tag, hashR (F.autocorrelate r));
              stamp ("circularConvolve" ^ tag, hashR (F.circularConvolve (r, reOf x)));
              stamp ("fftNorm Ortho" ^ tag, hashC (F.fftNorm F.Ortho x))
            end)
          [8, 100, 1000, 1024, 3000, 4096, 16384]
      val () =
        List.app
          (fn (la, lb) =>
            let
              val tag = ", " ^ Int.toString la ^ " * " ^ Int.toString lb
              val a = noise (la, la)
              val b = noise (lb + 50, lb)
            in
              stamp ("convolveFast" ^ tag, hashR (F.convolveFast (a, b)));
              stamp ("correlate" ^ tag, hashR (F.correlate (a, b)));
              stamp ("convolveC" ^ tag, hashC (F.convolveC (toC a, noiseC (lb, lb))))
            end)
          [(3, 200), (128, 1000), (1024, 1024), (3000, 9)]
      val () =
        stamp ("fft2Accurate, 3 x 1024",
               String.concat
                 (Array.foldr (fn (row, acc) => hashC row :: acc) []
                    (F.fft2Accurate (Array.tabulate (3, fn i => noiseC (i + 31, 1024))))))

      (* S2. *)
      val () = Harness.section "plan: lengths too large raise Shape, never Overflow"
      val big = ref 1073741824
      val maxInt = ref (case Int.maxInt of SOME m => m | NONE => 2147483647)
      val () =
        Harness.check "plan (2^29 + 1), plan (2^30 + 1), plan 2147483647 raise Shape"
          (raisesShape (fn () => F.plan (!big div 2 + 1)) andalso
           raisesShape (fn () => F.plan (!big + 1)) andalso
           raisesShape (fn () => F.plan 2147483647))
      val () =
        Harness.check "plan of the largest int raises Shape"
          (raisesShape (fn () => F.plan (!maxInt)))
      val () =
        Harness.checkInt "a plan allocates nothing until it is used: planSize (plan 2^30)"
          (!big, F.planSize (F.plan (!big)))
      val () =
        Harness.checkInt "planSize (plan 2^29) for the largest non-power-of-two bound"
          (!big div 2 - 1, F.planSize (F.plan (!big div 2 - 1)))
      val () =
        Harness.check "fftAccurate and fftRI never see such lengths; the With forms report the mismatch"
          (raisesShape (fn () => F.fftWith (F.plan (!big)) (noiseC (1, 4))) andalso
           raisesShape (fn () => F.fftRIWith (F.plan (!big)) (noise (1, 4), noise (2, 4))))

      (* S3. *)
      val () = Harness.section "phase follows atan2, signed zeros included"
      val () =
        Harness.check "phase of -1 - 0i is -pi; of -1 + 0i is pi"
          (let
             val out = F.phase (carr [(~1.0, ~0.0), (~1.0, 0.0)])
           in
             Real.== (Array.sub (out, 0), ~pi) andalso Real.== (Array.sub (out, 1), pi)
           end)
      val () =
        Harness.check "phase of the four zeros: +0+0i -> +0, +0-0i -> -0, -0+0i -> pi, -0-0i -> -pi"
          (let
             val out = F.phase (carr [(0.0, 0.0), (0.0, ~0.0), (~0.0, 0.0), (~0.0, ~0.0)])
           in
             isPosZero (Array.sub (out, 0)) andalso isNegZero (Array.sub (out, 1)) andalso
             Real.== (Array.sub (out, 2), pi) andalso Real.== (Array.sub (out, 3), ~pi)
           end)
      val () =
        Harness.check "phase stays within [-pi, pi]"
          (Array.all (fn t => t >= ~pi andalso t <= pi) (F.phase (noiseC (98, 200))))

      (* M1: the lengths at which Poly/ML used to run out of store, through
         every kind of plan-kernel entry point. (The failure was a property
         of the allocation pattern, so passing here shows only that the
         paths work; the failure rates are measured outside the suite.) *)
      val () = Harness.section "Plan kernel at the lengths that exhausted Poly/ML's heap"
      val () =
        List.app
          (fn n =>
            let
              val tag = ", n = " ^ Int.toString n
              fun bump k = if k = 1 then 1.0 else 0.0
              val re = Array.tabulate (n, bump)
              val zeros = Array.array (n, 0.0)
              (* an impulse at j = 1 has |X[k]| = 1 in every bin *)
              fun unitModulus (a : real array, b : real array) =
                let
                  fun loop k =
                    k >= n orelse
                    let val m = Array.sub (a, k) * Array.sub (a, k)
                                + Array.sub (b, k) * Array.sub (b, k)
                    in Real.abs (m - 1.0) <= tight andalso loop (k + 1)
                    end
                in
                  loop 0
                end
              val (fr, fi) = F.fftRI (re, zeros)
              val (br, bi) = F.ifftRI (fr, fi)
            in
              Harness.check ("fftRI of an impulse has unit modulus in every bin" ^ tag)
                (unitModulus (fr, fi));
              Harness.check ("ifftRI (fftRI x) = x" ^ tag)
                (tightR (br, re) andalso tightR (bi, zeros));
              Harness.check ("irfftHalf (rfftHalf x) = x" ^ tag)
                (tightR (F.irfftHalf (n, F.rfftHalf re), re));
              Harness.check ("idctFast (dctFast x) = x" ^ tag)
                (tightR (F.idctFast (F.dctFast re), re))
            end)
          [46341, 46342, 131072]
    in
      ()
    end

  fun runMore () =
    (coverageTests (); planTests (); halfTests (); correlationTests ();
     helperTests (); frozenTests (); variantTests (); reviewTests ())

  fun run () = (Harness.reset (); runAll (); runMore (); Harness.run ())
end
