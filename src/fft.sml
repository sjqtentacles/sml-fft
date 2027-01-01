(* fft.sml

   The DFT over `Complex.t`, sealed behind `FFT`. The structure has two
   parts.

   Part 1, the original transforms (`fft`, `ifft`, `rfft`, `irfft`, `fft2`,
   `ifft2`, `dct`, `idct`, `convolve`). Power-of-two lengths run an in-place
   iterative radix-2 Cooley-Tukey transform on a `Complex.t array`; arbitrary
   lengths use Bluestein's chirp-z algorithm (which reduces a length-n DFT to
   a single power-of-two convolution). The inverse transform is the conjugate
   trick `ifft X = conj (fft (conj X)) / n`. This code is frozen: programs
   depend on its exact output bits, so it must not be "improved" in place.

   Part 2, the plan kernel, behind `plan`, `fftWith`, `fftRI`, `rfftHalf`,
   the `...Accurate` / `...Fast` variants and the convolution and correlation
   functions. It runs on a pair of unboxed real arrays (`RealArray`, real and
   imaginary parts). A `plan` holds everything that depends only on the
   length:

     - power-of-two lengths: the bit-reversal permutation and a table of the
       n/2 twiddle factors exp(-2*pi*i*j/n), evaluated with cos/sin on the first octant and
       mirrored (no running product, so no drift), for an iterative radix-2
       Cooley-Tukey transform (Cooley & Tukey, "An algorithm for the machine
       calculation of complex Fourier series", Math. Comp. 19, 1965);
     - every other length: Bluestein's chirp-z algorithm (Bluestein, "A linear
       filtering approach to the computation of discrete Fourier transform",
       IEEE Trans. AU-18(4), 1970), for which the plan stores the chirp and the
       already-transformed convolution kernel, so a planned transform costs
       two power-of-two FFTs.

   Its inverse transform uses the swap identity: with S(re, im) = (im, re),
   ifft x = S (fft (S x)) / n, so only the forward kernel is real code.

   Everything is pure: each entry point copies its input and returns fresh
   arrays. A plan's tables are built the first time a transform uses it and
   never change afterwards. *)

structure Fft :> FFT =
struct
  structure C = Complex

  exception Shape of string

  (* ================================================================== *)
  (* Part 1: the original transforms. Frozen; see the note above.       *)
  (* ================================================================== *)

  val pi = Math.pi

  fun zero () = C.complex (0.0, 0.0)
  fun one () = C.complex (1.0, 0.0)

  (* True iff n is a positive power of two (uses the n & (n-1) == 0 trick). *)
  fun isPow2 n =
    n > 0 andalso Word.andb (Word.fromInt n, Word.fromInt (n - 1)) = 0w0

  (* Smallest power of two >= k (and at least 1). *)
  fun nextPow2 k =
    let
      fun loop p = if p >= k then p else loop (p * 2)
    in
      loop 1
    end

  (* Number of bits b with 2^b = n, for a power-of-two n. *)
  fun ilog2 n =
    let
      fun loop (m, acc) = if m <= 1 then acc else loop (m div 2, acc + 1)
    in
      loop (n, 0)
    end

  (* Reverse the low `bits` bits of x. *)
  fun reverseBits (x, bits) =
    let
      fun loop (b, src, acc) =
        if b >= bits then acc
        else
          loop (b + 1, Word.>> (src, 0w1),
                Word.orb (Word.<< (acc, 0w1), Word.andb (src, 0w1)))
    in
      loop (0, x, 0w0)
    end

  (* In-place iterative radix-2 forward FFT on a power-of-two-length array. *)
  fun fftPow2InPlace (b : C.t array) =
    let
      val n = Array.length b
    in
      if n <= 1 then ()
      else
        let
          val bits = ilog2 n
          (* bit-reversal permutation *)
          val () =
            let
              fun loop i =
                if i >= n then ()
                else
                  let
                    val r = Word.toInt (reverseBits (Word.fromInt i, bits))
                  in
                    (if i < r then
                       let val t = Array.sub (b, i)
                       in Array.update (b, i, Array.sub (b, r));
                          Array.update (b, r, t)
                       end
                     else ());
                    loop (i + 1)
                  end
            in
              loop 0
            end
          (* butterfly stages: len = 2, 4, ..., n *)
          fun stages len =
            if len > n then ()
            else
              let
                val half = len div 2
                val ang = ~2.0 * pi / real len
                val wlen = C.complex (Math.cos ang, Math.sin ang)
                fun block i =
                  if i >= n then ()
                  else
                    let
                      fun inner (j, w) =
                        if j >= half then ()
                        else
                          let
                            val u = Array.sub (b, i + j)
                            val v = C.mul (w, Array.sub (b, i + j + half))
                          in
                            Array.update (b, i + j, C.add (u, v));
                            Array.update (b, i + j + half, C.sub (u, v));
                            inner (j + 1, C.mul (w, wlen))
                          end
                    in
                      inner (0, one ());
                      block (i + len)
                    end
              in
                block 0;
                stages (len * 2)
              end
          val () = stages 2
        in
          ()
        end
    end

  (* Forward FFT for a power-of-two-length array (returns a fresh array). *)
  fun fftPow2 (a : C.t array) =
    let
      val b = Array.tabulate (Array.length a, fn i => Array.sub (a, i))
    in
      fftPow2InPlace b; b
    end

  (* Inverse FFT for a power-of-two-length array via the conjugate trick. *)
  fun ifftPow2 (a : C.t array) =
    let
      val n = Array.length a
      val b = Array.tabulate (n, fn i => C.conj (Array.sub (a, i)))
      val () = fftPow2InPlace b
      val inv = 1.0 / real n
    in
      Array.tabulate (n, fn i => C.scale (inv, C.conj (Array.sub (b, i))))
    end

  (* Bluestein's algorithm for an arbitrary length n.

     Using j*k = (j^2 + k^2 - (k-j)^2)/2, the DFT becomes a convolution with a
     chirp. Let f[m] = exp(-i*pi*m^2/n). Then
        X[k] = f[k] * sum_j (x[j] f[j]) * conj(f[k-j]),
     which is a (zero-padded, power-of-two) convolution of a[j] = x[j] f[j]
     with the symmetric kernel g where g[m] = conj(f[m]) = exp(+i*pi*m^2/n).

     `m^2 mod (2n)` is used for the angle: exp(-i*pi*m^2/n) has period 2n in
     m^2, so the reduction keeps the argument small without changing the
     value. It is built up from (m+1)^2 = m^2 + 2m + 1, never exceeding 4n,
     because m^2 itself overflows a 32-bit int from m = 46341. *)
  fun bluestein (x : C.t array) =
    let
      val n = Array.length x
      (* chirp table f[m] = exp(-i*pi*m^2/n), 0 <= m < n *)
      val f = Array.array (n, zero ())
      val () =
        let
          (* r = m^2 mod 2n *)
          fun loop (m, r) =
            if m >= n then ()
            else
              let val ang = ~pi * real r / real n
              in
                Array.update (f, m, C.complex (Math.cos ang, Math.sin ang));
                loop (m + 1, (r + 2 * m + 1) mod (2 * n))
              end
        in
          loop (0, 0)
        end
      fun chirp m = Array.sub (f, m)

      val m = nextPow2 (2 * n - 1)

      (* a[j] = x[j] * f[j], zero-padded to length m *)
      val a =
        Array.tabulate
          (m, fn j => if j < n then C.mul (Array.sub (x, j), chirp j) else zero ())

      (* kernel g: g[0..n-1] = conj(f), and g[m-j] = conj(f[j]) for j in 1..n-1 *)
      val g = Array.array (m, zero ())
      val () =
        let
          fun loop j =
            if j >= n then ()
            else
              let val gj = C.conj (chirp j)
              in
                Array.update (g, j, gj);
                if j > 0 then Array.update (g, m - j, gj) else ();
                loop (j + 1)
              end
        in
          loop 0
        end

      val fa = fftPow2 a
      val fg = fftPow2 g
      val prod =
        Array.tabulate (m, fn i => C.mul (Array.sub (fa, i), Array.sub (fg, i)))
      val conv = ifftPow2 prod
    in
      (* X[k] = f[k] * conv[k] *)
      Array.tabulate (n, fn k => C.mul (chirp k, Array.sub (conv, k)))
    end

  fun fft (a : C.t array) =
    let
      val n = Array.length a
    in
      if n = 0 then Array.fromList []
      else if n = 1 then Array.tabulate (1, fn _ => Array.sub (a, 0))
      else if isPow2 n then fftPow2 a
      else bluestein a
    end

  fun ifft (a : C.t array) =
    let
      val n = Array.length a
    in
      if n = 0 then Array.fromList []
      else
        let
          val conjd = Array.tabulate (n, fn i => C.conj (Array.sub (a, i)))
          val f = fft conjd
          val inv = 1.0 / real n
        in
          Array.tabulate (n, fn i => C.scale (inv, C.conj (Array.sub (f, i))))
        end
    end

  fun rfft (xs : real array) =
    fft (Array.tabulate (Array.length xs, fn i => C.complex (Array.sub (xs, i), 0.0)))

  (* Real part of the inverse transform. *)
  fun irfft (a : C.t array) =
    let val x = ifft a
    in Array.tabulate (Array.length x, fn i => C.re (Array.sub (x, i)))
    end

  (* Apply a 1D transform `t` to every row of a row-major matrix, then to every
     column of the result. Shared by `fft2`/`ifft2`; the inverse's 1/n factor
     applies once per axis, giving an overall 1/(rows*cols). Every row must be
     as long as the first. *)
  fun transform2 (t : C.t array -> C.t array) (m : C.t array array) =
    let
      val rows = Array.length m
    in
      if rows = 0 then Array.fromList []
      else
        let
          val cols = Array.length (Array.sub (m, 0))
          val () =
            Array.appi
              (fn (r, row) =>
                 if Array.length row = cols then ()
                 else raise Shape ("row " ^ Int.toString r ^ " has length "
                                   ^ Int.toString (Array.length row)
                                   ^ ", expected " ^ Int.toString cols))
              m
        in
          if cols = 0 then Array.tabulate (rows, fn _ => Array.fromList [])
          else
            let
              (* transform each row *)
              val rowT = Array.tabulate (rows, fn r => t (Array.sub (m, r)))
              val result =
                Array.tabulate (rows, fn _ => Array.array (cols, zero ()))
              fun doCol c =
                if c >= cols then ()
                else
                  let
                    val col =
                      t (Array.tabulate (rows, fn r =>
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

  fun fft2 m = transform2 fft m
  fun ifft2 m = transform2 ifft m

  (* DCT-II via a length-2n even (mirror) extension and one FFT. With
     y = [x[0..n-1], x[n-1..0]] of length 2n and Y = fft y, one has
     X[k] = Re(exp(-i*pi*k/(2n)) * Y[k]) / 2. *)
  fun dct (x : real array) =
    let
      val n = Array.length x
    in
      if n = 0 then Array.fromList []
      else
        let
          val y =
            Array.tabulate
              (2 * n, fn i =>
                if i < n then C.complex (Array.sub (x, i), 0.0)
                else C.complex (Array.sub (x, 2 * n - 1 - i), 0.0))
          val capY = fft y
          fun coef k =
            let
              val ang = ~pi * real k / real (2 * n)
              val w = C.complex (Math.cos ang, Math.sin ang)
            in
              C.re (C.mul (w, Array.sub (capY, k))) / 2.0
            end
        in
          Array.tabulate (n, coef)
        end
    end

  (* DCT-III scaled by 1/n: the exact inverse of `dct` above. *)
  fun idct (capX : real array) =
    let
      val n = Array.length capX
    in
      if n = 0 then Array.fromList []
      else
        let
          val x0 = Array.sub (capX, 0)
          fun out j =
            let
              fun loop (k, acc) =
                if k >= n then acc
                else
                  let
                    val ang = pi * real (2 * j + 1) * real k / real (2 * n)
                  in
                    loop (k + 1, acc + Array.sub (capX, k) * Math.cos ang)
                  end
            in
              (x0 + 2.0 * loop (1, 0.0)) / real n
            end
        in
          Array.tabulate (n, out)
        end
    end

  fun convolve (a : real array, b : real array) =
    let
      val la = Array.length a
      val lb = Array.length b
    in
      if la = 0 orelse lb = 0 then Array.fromList []
      else
        let
          val outLen = la + lb - 1
          val m = nextPow2 outLen
          fun pad (src, len) =
            Array.tabulate
              (m, fn i => if i < len then C.complex (Array.sub (src, i), 0.0)
                          else zero ())
          val fa = fftPow2 (pad (a, la))
          val fb = fftPow2 (pad (b, lb))
          val prod =
            Array.tabulate (m, fn i => C.mul (Array.sub (fa, i), Array.sub (fb, i)))
          val conv = ifftPow2 prod
        in
          Array.tabulate (outLen, fn i => C.re (Array.sub (conv, i)))
        end
    end

  (* ================================================================== *)
  (* Part 2: the plan kernel.                                           *)
  (* ================================================================== *)

  (* Working storage is the Basis's monomorphic `RealArray`. Under Poly/ML a
     `real array` holds a pointer to a separately allocated cell per element,
     so every store in a butterfly loop allocates; `RealArray` stores the
     doubles themselves and the loops below allocate nothing. (Under MLton the
     two are the same representation.) Every entry point allocates all of its
     arrays before it starts computing and converts at its boundary, which
     also gives the fresh copies purity requires. *)
  structure RA = RealArray

  datatype norm = Backward | Ortho | Forward

  val czero = C.complex (0.0, 0.0)

  (* Capacity to allocate for a working array of n elements. Poly/ML 5.9
     serves a request of one to two megabytes (131071 to 262143 words) from a
     fresh allocation segment, and when such a request is the one that
     triggers a collection in a young, small heap the runtime can give up
     with "Run out of store" although memory is plentiful. Working arrays in
     that band are therefore allocated at two megabytes; the extra elements
     are never read. *)
  fun workLen n = if n >= 131071 andalso n < 262144 then 262144 else n

  fun raZeros n = RA.array (workLen n, 0.0)

  (* dst[i] := f i for 0 <= i < n. *)
  fun raFill (dst : RA.array, n, f : int -> real) =
    let
      fun go i = if i >= n then () else (RA.update (dst, i, f i); go (i + 1))
    in
      go 0
    end

  fun raFromReal (a : real array) =
    let
      val n = Array.length a
      val r = raZeros n
    in
      raFill (r, n, fn i => Array.sub (a, i)); r
    end

  fun raFromRe (a : C.t array) =
    let
      val n = Array.length a
      val r = raZeros n
    in
      raFill (r, n, fn i => C.re (Array.sub (a, i))); r
    end

  fun raFromIm (a : C.t array) =
    let
      val n = Array.length a
      val r = raZeros n
    in
      raFill (r, n, fn i => C.im (Array.sub (a, i))); r
    end

  (* dst[i] := src[i] for i < length dst. *)
  fun copyOut (dst : real array, src : RA.array) =
    Array.modifyi (fn (i, _) => RA.sub (src, i)) dst

  (* dst[i] := src_re[i] + i * src_im[i] for i < length dst. *)
  fun zipOut (dst : C.t array, re : RA.array, im : RA.array) =
    Array.modifyi (fn (i, _) => C.complex (RA.sub (re, i), RA.sub (im, i))) dst

  fun raScale (a : RA.array, n, s : real) =
    let
      fun go i =
        if i >= n then () else (RA.update (a, i, RA.sub (a, i) * s); go (i + 1))
    in
      go 0
    end

  (* ---- trigonometric tables ----

     Every table is filled by `trigPass`, one call per function: all the
     cosines in one loop, then all the sines in another. A cosine and a sine of
     the same angle are never computed side by side, because a C compiler may
     merge such a pair into one combined call (`__sincos_stret` on macOS)
     whose results differ from `cos` and `sin` in the last bit; with separate
     passes MLton and Poly/ML produce the same tables bit for bit. *)
  fun trigPass (f : real -> real) (dst : RA.array, count, ang : int -> real) =
    let
      fun go j =
        if j >= count then () else (RA.update (dst, j, f (ang j)); go (j + 1))
    in
      go 0
    end

  (* (wc[k], ws[k]) = exp(-2*pi*i*k/n) for 0 <= k < count (count <= n). The
     four axis points are stored exactly (cos(pi/2) is not 0 in floating
     point), which keeps e.g. the Nyquist bin of a real transform exactly
     real. *)
  fun unitTable (count, n) =
    let
      val wc = raZeros count
      val ws = raZeros count
      fun ang k = ~2.0 * pi * real k / real n
      fun exact (k, c, s) =
        if k < count then (RA.update (wc, k, c); RA.update (ws, k, s)) else ()
    in
      trigPass Math.cos (wc, count, ang);
      trigPass Math.sin (ws, count, ang);
      exact (0, 1.0, 0.0);
      (if n mod 2 = 0 then exact (n div 2, ~1.0, 0.0) else ());
      (if n mod 4 = 0
       then (exact (n div 4, 0.0, ~1.0); exact (3 * (n div 4), 0.0, 1.0))
       else ());
      (wc, ws)
    end

  (* Tables of a radix-2 transform of length n (a power of two, n >= 2):
     rev is the bit-reversal permutation and (wr[j], wi[j]) =
     exp(-2*pi*i*j/n) for j < n/2. (The arrays may be longer than that, see
     `workLen`.) *)
  type radix2 = {rev : int array, wr : RA.array, wi : RA.array}

  (* rev[i] is i with its log2 len bits reversed (len a power of two), built
     by doubling: once the first k entries are known (as reversals within
     log2 len bits), entry i + k is entry i with the bit of weight len / (2 k)
     set. *)
  fun mkRev len =
    let
      val rev = Array.array (workLen len, 0)
      fun fill (i, k, bit) =
        if i >= k then ()
        else (Array.update (rev, i + k, Array.sub (rev, i) + bit);
              fill (i + 1, k, bit))
      fun grow (k, bit) =
        if k >= len then () else (fill (0, k, bit); grow (k * 2, bit div 2))
    in
      grow (1, len div 2);
      rev
    end

  (* Only the first octant, 0 <= j <= n/8, is evaluated with cos/sin; the rest
     of the half circle follows from the mirror symmetries about pi/4 and
     pi/2, which is both cheaper and keeps every entry as accurate as a
     small-angle evaluation. *)
  fun mkRadix2 n : radix2 =
    let
      val rev = mkRev n
      val half = n div 2
      val quarter = n div 4
      val eighth = n div 8
      val wr = raZeros half
      val wi = raZeros half
      fun set (j, c, s) = (RA.update (wr, j, c); RA.update (wi, j, s))
      fun ang j = ~2.0 * pi * real j / real n
      (* angle(j) = pi/2 - angle(quarter - j): cos and sin trade places *)
      fun secondOctant j =
        if j >= quarter then ()
        else
          (set (j, ~ (RA.sub (wi, quarter - j)), ~ (RA.sub (wr, quarter - j)));
           secondOctant (j + 1))
      (* angle(j) = pi - angle(half - j): cos changes sign *)
      fun secondQuadrant j =
        if j >= half then ()
        else
          (set (j, ~ (RA.sub (wr, half - j)), RA.sub (wi, half - j));
           secondQuadrant (j + 1))
    in
      (if n >= 8 then
         (trigPass Math.cos (wr, eighth + 1, ang);
          trigPass Math.sin (wi, eighth + 1, ang);
          secondOctant (eighth + 1);
          set (quarter, 0.0, ~1.0);
          secondQuadrant (quarter + 1))
       else if n = 4 then set (1, 0.0, ~1.0)
       else ());
      set (0, 1.0, 0.0);
      {rev = rev, wr = wr, wi = wi}
    end

  fun swapAt (a : RA.array, i, j) =
    let val t = RA.sub (a, i)
    in RA.update (a, i, RA.sub (a, j)); RA.update (a, j, t)
    end

  (* Bit-reversal permutation of both arrays (length n). *)
  fun bitReverse (rev : int array, re : RA.array, im : RA.array, n) =
    let
      fun go i =
        if i >= n then ()
        else
          let val r = Array.sub (rev, i)
          in
            (if i < r then (swapAt (re, i, r); swapAt (im, i, r)) else ());
            go (i + 1)
          end
    in
      go 0
    end

  (* One butterfly stage of width `len` over the whole array. The twiddle for
     offset j is table entry j * (n / len). *)
  fun stage ({wr, wi, ...} : radix2, re : RA.array, im : RA.array, n, len) =
    let
      val half = len div 2
      val step = n div len
      fun inner (i, j) =
        if j >= half then ()
        else
          let
            val c = RA.sub (wr, j * step)
            val s = RA.sub (wi, j * step)
            val p = i + j
            val q = p + half
            val xr = RA.sub (re, q)
            val xi = RA.sub (im, q)
            val vr = xr * c - xi * s
            val vi = xr * s + xi * c
            val ur = RA.sub (re, p)
            val ui = RA.sub (im, p)
          in
            RA.update (re, p, ur + vr);
            RA.update (im, p, ui + vi);
            RA.update (re, q, ur - vr);
            RA.update (im, q, ui - vi);
            inner (i, j + 1)
          end
      fun block i = if i >= n then () else (inner (i, 0); block (i + len))
    in
      block 0
    end

  (* In-place iterative radix-2 forward FFT on split arrays of power-of-two
     length n >= 2, with the twiddle table for n. *)
  fun radix2InPlace (t : radix2, re : RA.array, im : RA.array, n) =
    let
      fun stages len =
        (stage (t, re, im, n, len);
         if len >= n then () else stages (len * 2))
    in
      bitReverse (#rev t, re, im, n);
      stages 2
    end

  (* ---- plans ---- *)

  datatype kind =
      Trivial                            (* n <= 1: the identity *)
    | Radix2 of radix2
    | Chirp of
        { m : int                        (* padded power-of-two length *)
        , inner : radix2                 (* tables for length m *)
        , cr : RA.array, ci : RA.array   (* chirp f[j], j < n *)
        , gr : RA.array, gi : RA.array } (* FFT of the kernel, length m *)

  (* The length, and its tables once a transform has asked for them: they
     are built on first use, so that `plan n` itself allocates nothing and a
     transform's first allocation is its result array. Filling the cell is
     idempotent (the tables depend on n alone). *)
  datatype plan = Plan of int * kind option ref

  (* dst[j] := f (-pi * (j^2 mod 2n) / n) for j < n: one component of the
     Bluestein chirp exp(-i*pi*j^2/n) (see `bluestein` in part 1 for the
     algorithm and for why j^2 is reduced mod 2n incrementally). *)
  fun chirpPass (f : real -> real) (dst : RA.array, n) =
    let
      (* r = j^2 mod 2n *)
      fun go (j, r) =
        if j >= n then ()
        else
          (RA.update (dst, j, f (~pi * real r / real n));
           go (j + 1, (r + 2 * j + 1) mod (2 * n)))
    in
      go (0, 0)
    end

  fun mkChirp n =
    let
      val m = nextPow2 (2 * n - 1)
      val gr = raZeros m
      val gi = raZeros m
      val cr = raZeros n
      val ci = raZeros n
      val inner = mkRadix2 m
      val () = chirpPass Math.cos (cr, n)
      val () = chirpPass Math.sin (ci, n)
      (* kernel g: g[j] = conj f[j] for j < n, g[m-j] = conj f[j] for j >= 1 *)
      fun kernel j =
        if j >= n then ()
        else
          (RA.update (gr, j, RA.sub (cr, j));
           RA.update (gi, j, ~ (RA.sub (ci, j)));
           (if j > 0 then
              (RA.update (gr, m - j, RA.sub (cr, j));
               RA.update (gi, m - j, ~ (RA.sub (ci, j))))
            else ());
           kernel (j + 1))
      val () = kernel 0
      val () = radix2InPlace (inner, gr, gi, m)
    in
      Chirp {m = m, inner = inner, cr = cr, ci = ci, gr = gr, gi = gi}
    end

  (* 2^30, the largest power of two a 32-bit int holds, and 2^29: a length
     that is not a power of two is padded to the next power of two at or
     above 2n - 1, which must not exceed 2^30. *)
  val maxPow2 = 1073741824
  val maxChirp = 536870912

  fun plan n =
    if n < 0 then raise Shape ("plan: negative length " ^ Int.toString n)
    else if n > maxChirp andalso not (isPow2 n) then
      raise Shape ("plan: length " ^ Int.toString n ^ " is too large")
    else Plan (n, ref NONE)

  fun tables (Plan (n, cell)) =
    case !cell of
      SOME k => k
    | NONE =>
        let
          val k =
            if n <= 1 then Trivial
            else if isPow2 n then Radix2 (mkRadix2 n)
            else mkChirp n
        in
          cell := SOME k; k
        end

  fun planSize (Plan (n, _)) = n

  (* Multiply two split arrays pointwise, a := swap (a * b), i.e. the product
     with its real and imaginary parts exchanged, ready for the swap-identity
     inverse transform. `b` may be the same arrays as `a`. *)
  fun mulSwapInto (ar : RA.array, ai : RA.array,
                   br : RA.array, bi : RA.array, m) =
    let
      fun loop i =
        if i >= m then ()
        else
          let
            val xr = RA.sub (ar, i)
            val xi = RA.sub (ai, i)
            val yr = RA.sub (br, i)
            val yi = RA.sub (bi, i)
          in
            RA.update (ar, i, xr * yi + xi * yr);
            RA.update (ai, i, xr * yr - xi * yi);
            loop (i + 1)
          end
    in
      loop 0
    end

  (* ar + i*ai := (re + i*im) * (cr + i*ci) on the first n entries. *)
  fun chirpIn (ar : RA.array, ai : RA.array, re : RA.array, im : RA.array,
               cr : RA.array, ci : RA.array, n) =
    let
      fun go j =
        if j >= n then ()
        else
          let
            val xr = RA.sub (re, j)
            val xi = RA.sub (im, j)
            val c = RA.sub (cr, j)
            val s = RA.sub (ci, j)
          in
            RA.update (ar, j, xr * c - xi * s);
            RA.update (ai, j, xr * s + xi * c);
            go (j + 1)
          end
    in
      go 0
    end

  (* re + i*im := (ai + i*ar) * (cr + i*ci) * inv on the first n entries. *)
  fun chirpOut (re : RA.array, im : RA.array, ar : RA.array, ai : RA.array,
                cr : RA.array, ci : RA.array, n, inv : real) =
    let
      fun go k =
        if k >= n then ()
        else
          let
            val yr = RA.sub (ai, k)
            val yi = RA.sub (ar, k)
            val c = RA.sub (cr, k)
            val s = RA.sub (ci, k)
          in
            RA.update (re, k, (yr * c - yi * s) * inv);
            RA.update (im, k, (yr * s + yi * c) * inv);
            go (k + 1)
          end
    in
      go 0
    end

  fun chirpForward ({m, inner, cr, ci, gr, gi}, n, re : RA.array, im : RA.array) =
    let
      (* a[j] = x[j] * f[j], zero-padded to length m *)
      val ar = raZeros m
      val ai = raZeros m
    in
      chirpIn (ar, ai, re, im, cr, ci, n);
      radix2InPlace (inner, ar, ai, m);
      mulSwapInto (ar, ai, gr, gi, m);
      radix2InPlace (inner, ar, ai, m);
      (* conv = (ai, ar) / m;  X[k] = f[k] * conv[k] *)
      chirpOut (re, im, ar, ai, cr, ci, n, 1.0 / real m)
    end

  (* Forward transform of (re, im), both of the plan's length, in place. *)
  fun forward (p as Plan (n, _), re : RA.array, im : RA.array) =
    case tables p of
      Trivial => ()
    | Radix2 t => radix2InPlace (t, re, im, n)
    | Chirp c => chirpForward (c, n, re, im)

  (* Inverse transform in place: swap, forward, swap, 1/n. *)
  fun inverse (p as Plan (n, _), re : RA.array, im : RA.array) =
    if n <= 1 then ()
    else
      let val inv = 1.0 / real n
      in
        forward (p, im, re);
        raScale (re, n, inv);
        raScale (im, n, inv)
      end

  fun checkPlan (name, Plan (n, _), len) =
    if len = n then ()
    else raise Shape (name ^ ": plan is for length " ^ Int.toString n
                      ^ ", input has length " ^ Int.toString len)

  fun checkRI (name, re : real array, im : real array) =
    if Array.length re = Array.length im then ()
    else raise Shape (name ^ ": real part has length "
                      ^ Int.toString (Array.length re)
                      ^ ", imaginary part has length "
                      ^ Int.toString (Array.length im))

  (* Run transform `t` (forward or inverse) under plan `p` on a complex
     array. The output array is allocated first, with the working arrays,
     before any computing starts. *)
  fun runC t (p, a : C.t array) =
    let
      val out = Array.array (Array.length a, czero)
      val re = raFromRe a
      val im = raFromIm a
    in
      t (p, re, im);
      zipOut (out, re, im);
      out
    end

  (* The same on split real arrays. *)
  fun runRI t (p, re0 : real array, im0 : real array) =
    let
      val n = Array.length re0
      val outR = Array.array (n, 0.0)
      val outI = Array.array (n, 0.0)
      val re = raFromReal re0
      val im = raFromReal im0
    in
      t (p, re, im);
      copyOut (outR, re);
      copyOut (outI, im);
      (outR, outI)
    end

  fun fftWith p (a : C.t array) =
    (checkPlan ("fftWith", p, Array.length a); runC forward (p, a))

  fun ifftWith p (a : C.t array) =
    (checkPlan ("ifftWith", p, Array.length a); runC inverse (p, a))

  fun fftAccurate (a : C.t array) = runC forward (plan (Array.length a), a)
  fun ifftAccurate (a : C.t array) = runC inverse (plan (Array.length a), a)

  fun fftRIWith p (re : real array, im : real array) =
    (checkRI ("fftRIWith", re, im);
     checkPlan ("fftRIWith", p, Array.length re);
     runRI forward (p, re, im))

  fun ifftRIWith p (re : real array, im : real array) =
    (checkRI ("ifftRIWith", re, im);
     checkPlan ("ifftRIWith", p, Array.length re);
     runRI inverse (p, re, im))

  fun fftRI (re : real array, im : real array) =
    (checkRI ("fftRI", re, im);
     runRI forward (plan (Array.length re), re, im))

  fun ifftRI (re : real array, im : real array) =
    (checkRI ("ifftRI", re, im);
     runRI inverse (plan (Array.length re), re, im))

  fun rfftAccurate (xs : real array) =
    let
      val n = Array.length xs
      val out = Array.array (n, czero)
      val re = raFromReal xs
      val im = raZeros n
    in
      forward (plan n, re, im);
      zipOut (out, re, im);
      out
    end

  (* Real part of the inverse transform. *)
  fun irfftAccurate (a : C.t array) =
    let
      val out = Array.array (Array.length a, 0.0)
      val re = raFromRe a
      val im = raFromIm a
    in
      inverse (plan (Array.length a), re, im);
      copyOut (out, re);
      out
    end

  (* ---- half-spectrum real transform ----

     For even n = 2h the n-point DFT of a real signal is obtained from one
     h-point complex FFT of z[j] = x[2j] + i*x[2j+1]. With E and O the DFTs of
     the even and odd samples (both real sequences, so Hermitian),
        E[k] = (Z[k] + conj Z[h-k]) / 2,   O[k] = (Z[k] - conj Z[h-k]) / (2i),
        X[k] = E[k] + exp(-2*pi*i*k/n) * O[k],   0 <= k <= h
     (indices of Z taken mod h). This is the classical "real FFT by a complex
     FFT of half the length" construction, e.g. Sorensen, Jones, Heideman &
     Burrus, "Real-valued fast Fourier transform algorithms", IEEE Trans.
     ASSP 35(6), 1987, section II. The inverse runs the same identities
     backwards. *)
  fun rfftHalfEven (xs : real array, n) =
    let
      val h = n div 2
      val out = Array.array (h + 1, czero)
      val zr = raZeros h
      val zi = raZeros h
      val () = raFill (zr, h, fn j => Array.sub (xs, 2 * j))
      val () = raFill (zi, h, fn j => Array.sub (xs, 2 * j + 1))
      val (wc, ws) = unitTable (h + 1, n)
      val () = forward (plan h, zr, zi)
      fun bin (k, _) =
        let
          val kk = k mod h
          val kc = (h - k) mod h
          val a = RA.sub (zr, kk)
          val b = RA.sub (zi, kk)
          val c = RA.sub (zr, kc)
          val d = RA.sub (zi, kc)
          val er = (a + c) / 2.0
          val ei = (b - d) / 2.0
          val or = (b + d) / 2.0
          val oi = (c - a) / 2.0
          val wr = RA.sub (wc, k)
          val wi = RA.sub (ws, k)
        in
          C.complex (er + wr * or - wi * oi, ei + wr * oi + wi * or)
        end
    in
      Array.modifyi bin out;
      out
    end

  fun rfftHalf (xs : real array) =
    let
      val n = Array.length xs
    in
      if n = 0 then Array.fromList []
      else if n mod 2 = 0 then rfftHalfEven (xs, n)
      else
        let
          val out = Array.array (n div 2 + 1, czero)
          val re = raFromReal xs
          val im = raZeros n
        in
          forward (plan n, re, im);
          zipOut (out, re, im);
          out
        end
    end

  fun irfftHalfEven (n, spec : C.t array) =
    let
      val h = n div 2
      val out = Array.array (n, 0.0)
      val zr = raZeros h
      val zi = raZeros h
      val (wc, ws) = unitTable (h, n)
      (* bins 0 and h of a real signal's spectrum are real *)
      fun getRe k = C.re (Array.sub (spec, k))
      fun getIm k = if k = 0 orelse k = h then 0.0 else C.im (Array.sub (spec, k))
      fun fill k =
        if k >= h then ()
        else
          let
            val a = getRe k
            val b = getIm k
            val c = getRe (h - k)
            val d = getIm (h - k)
            val er = (a + c) / 2.0
            val ei = (b - d) / 2.0
            val dr = (a - c) / 2.0
            val di = (b + d) / 2.0
            val wr = RA.sub (wc, k)
            val wi = RA.sub (ws, k)
            (* O = D / w^k = D * conj (w^k) *)
            val or = dr * wr + di * wi
            val oi = di * wr - dr * wi
          in
            RA.update (zr, k, er - oi);
            RA.update (zi, k, ei + or);
            fill (k + 1)
          end
    in
      fill 0;
      inverse (plan h, zr, zi);
      Array.modifyi
        (fn (t, _) =>
           if t mod 2 = 0 then RA.sub (zr, t div 2) else RA.sub (zi, t div 2))
        out;
      out
    end

  fun irfftHalf (n, spec : C.t array) =
    let
      val bins = Array.length spec
      val want = if n <= 0 then 0 else n div 2 + 1
    in
      if n < 0 then raise Shape ("irfftHalf: negative length " ^ Int.toString n)
      else if bins <> want then
        raise Shape ("irfftHalf: length " ^ Int.toString n ^ " needs "
                     ^ Int.toString want ^ " bins, got " ^ Int.toString bins)
      else if n = 0 then Array.fromList []
      else if n mod 2 = 0 then irfftHalfEven (n, spec)
      else
        let
          val out = Array.array (n, 0.0)
          (* Hermitian extension X[n-k] = conj X[k]; bin 0 is real. *)
          val re = raZeros n
          val im = raZeros n
        in
          raFill (re, n, fn k =>
            C.re (Array.sub (spec, if k < bins then k else n - k)));
          raFill (im, n, fn k =>
            if k = 0 then 0.0
            else if k < bins then C.im (Array.sub (spec, k))
            else ~ (C.im (Array.sub (spec, n - k))));
          inverse (plan n, re, im);
          copyOut (out, re);
          out
        end
    end

  (* ---- 2D ---- *)

  (* As `transform2` in part 1, but `mk` builds the row and the column
     transform from one plan per axis, so tables are computed once. *)
  fun transform2With (mk : plan -> C.t array -> C.t array) (m : C.t array array) =
    let
      val rows = Array.length m
    in
      if rows = 0 then Array.fromList []
      else
        let
          val cols = Array.length (Array.sub (m, 0))
          val () =
            Array.appi
              (fn (r, row) =>
                 if Array.length row = cols then ()
                 else raise Shape ("row " ^ Int.toString r ^ " has length "
                                   ^ Int.toString (Array.length row)
                                   ^ ", expected " ^ Int.toString cols))
              m
        in
          if cols = 0 then Array.tabulate (rows, fn _ => Array.fromList [])
          else
            let
              val tRow = mk (plan cols)
              val tCol = mk (plan rows)
              (* transform each row *)
              val rowT = Array.tabulate (rows, fn r => tRow (Array.sub (m, r)))
              val result =
                Array.tabulate (rows, fn _ => Array.array (cols, czero))
              fun doCol c =
                if c >= cols then ()
                else
                  let
                    val col =
                      tCol (Array.tabulate (rows, fn r =>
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

  fun fft2Accurate m = transform2With fftWith m
  fun ifft2Accurate m = transform2With ifftWith m

  (* ---- fast DCT ----

     DCT-II by one n-point FFT (Makhoul, "A fast cosine transform in one and
     two dimensions", IEEE Trans. ASSP 28(1), 1980, section II). Reorder the
     input as v = [x0, x2, x4, ..., x5, x3, x1] (even samples ascending, then
     odd samples descending) and let V = fft v. Then
        X[k] = Re (exp(-i*pi*k/(2n)) * V[k]).
     Because v is real, V[n-k] = conj V[k], which gives the inverse:
        exp(-i*pi*k/(2n)) * V[k] = X[k] - i*X[n-k]   (X[n] = 0),
     so V is rebuilt from X, inverse-transformed and un-reordered. *)

  (* The twist by exp(-i*pi*k/(2n)) is applied without a table, in two loops:
     one that calls only `Math.cos`, then one that calls only `Math.sin` (see
     `trigPass` for why the two are never evaluated side by side). Each loop
     is an instance of `twistPass f step`, which calls `step (k, f (angle k))`
     for 0 <= k < n. *)
  fun twistPass (f : real -> real) (n, step : int * real -> unit) =
    let
      fun go k =
        if k >= n then ()
        else (step (k, f (pi * real k / real (2 * n))); go (k + 1))
    in
      go 0
    end

  fun dctFast (x : real array) =
    let
      val n = Array.length x
      val out = Array.array (n, 0.0)
      val firstHalf = (n + 1) div 2
      val vr = raZeros n
      val vi = raZeros n
      val () =
        raFill (vr, n, fn i =>
          if i < firstHalf then Array.sub (x, 2 * i)
          else Array.sub (x, 2 * (n - 1 - i) + 1))
    in
      forward (plan n, vr, vi);
      (* X[k] = Re V[k] * cos + Im V[k] * sin *)
      twistPass Math.cos (n, fn (k, c) => RA.update (vr, k, RA.sub (vr, k) * c));
      twistPass Math.sin (n, fn (k, s) => RA.update (vi, k, RA.sub (vi, k) * s));
      Array.modifyi (fn (k, _) => RA.sub (vr, k) + RA.sub (vi, k)) out;
      out
    end

  (* The inverse by one n-point transform (see above). *)
  fun idctFastLong (capX : real array) =
    let
      val n = Array.length capX
      val out = Array.array (n, 0.0)
      val vr = raZeros n
      val vi = raZeros n
      fun a k = Array.sub (capX, k)
      fun b k = if k = 0 then 0.0 else Array.sub (capX, n - k)
    in
      (* V[k] = (c*a + s*b) + i*(s*a - c*b), with a = X[k], b = X[n-k] *)
      twistPass Math.cos
        (n, fn (k, c) => (RA.update (vr, k, c * a k); RA.update (vi, k, c * b k)));
      twistPass Math.sin
        (n, fn (k, s) =>
           (RA.update (vr, k, RA.sub (vr, k) + s * b k);
            RA.update (vi, k, s * a k - RA.sub (vi, k))));
      inverse (plan n, vr, vi);
      Array.modifyi
        (fn (t, _) =>
           if t mod 2 = 0 then RA.sub (vr, t div 2)
           else RA.sub (vr, n - 1 - t div 2))
        out;
      out
    end

  (* Up to this length the O(n^2) defining sum of `idct` is quicker than a
     transform with its tables. *)
  val idctDirectLimit = 32

  (* DCT-III scaled by 1/n: the exact inverse of `dctFast`. *)
  fun idctFast (capX : real array) =
    if Array.length capX <= idctDirectLimit then idct capX
    else idctFastLong capX

  (* ---- convolution and correlation ---- *)

  (* Operands at most this long are convolved by the direct double loop:
     cheaper than a transform, and exact for integer-valued input. *)
  val directLimit = 8

  (* Zero-padded copy of `src` with length m. *)
  fun padR (src : real array, m) =
    let val r = raZeros m
    in raFill (r, Array.length src, fn i => Array.sub (src, i)); r
    end

  (* Cyclic convolution of two length-m split signals through plan `p`:
     ifft (fft a * fft b), left in (ar, ai). `b` is scratch, or NONE when
     both operands are the same signal, which is then transformed once. *)
  fun cyclic (p as Plan (m, _), ar : RA.array, ai : RA.array, b) =
    let
      val () = forward (p, ar, ai)
      val () =
        case b of
          NONE => mulSwapInto (ar, ai, ar, ai, m)
        | SOME (br, bi) => (forward (p, br, bi); mulSwapInto (ar, ai, br, bi, m))
      (* forward on the swapped product leaves the swapped result: the real
         part in ai, the imaginary part in ar; swap back by copying *)
      val () = forward (p, ar, ai)
      val inv = 1.0 / real m
      fun unswap i =
        if i >= m then ()
        else
          let
            val x = RA.sub (ar, i)
          in
            RA.update (ar, i, RA.sub (ai, i) * inv);
            RA.update (ai, i, x * inv);
            unswap (i + 1)
          end
    in
      unswap 0
    end

  fun directConvolve (a : real array, la, b : real array, lb) =
    let
      val out = Array.array (la + lb - 1, 0.0)
      fun inner (i, j) =
        if j >= lb then ()
        else
          (Array.update
             (out, i + j, Array.sub (out, i + j) + Array.sub (a, i) * Array.sub (b, j));
           inner (i, j + 1))
      fun outer i = if i >= la then () else (inner (i, 0); outer (i + 1))
    in
      outer 0;
      out
    end

  fun convolveFast (a : real array, b : real array) =
    let
      val la = Array.length a
      val lb = Array.length b
    in
      if la = 0 orelse lb = 0 then Array.fromList []
      else if Int.min (la, lb) <= directLimit then directConvolve (a, la, b, lb)
      else
        let
          val outLen = la + lb - 1
          val m = nextPow2 outLen
          val out = Array.array (outLen, 0.0)
          val ar = padR (a, m)
          val ai = raZeros m
          val other = if a = b then NONE else SOME (padR (b, m), raZeros m)
        in
          cyclic (plan m, ar, ai, other);
          copyOut (out, ar);
          out
        end
    end

  fun directConvolveC (a : C.t array, la, b : C.t array, lb) =
    let
      val out = Array.array (la + lb - 1, czero)
      fun inner (i, j) =
        if j >= lb then ()
        else
          (Array.update
             (out, i + j,
              C.add (Array.sub (out, i + j),
                     C.mul (Array.sub (a, i), Array.sub (b, j))));
           inner (i, j + 1))
      fun outer i = if i >= la then () else (inner (i, 0); outer (i + 1))
    in
      outer 0;
      out
    end

  fun convolveC (a : C.t array, b : C.t array) =
    let
      val la = Array.length a
      val lb = Array.length b
    in
      if la = 0 orelse lb = 0 then Array.fromList []
      else if Int.min (la, lb) <= directLimit then directConvolveC (a, la, b, lb)
      else
        let
          val outLen = la + lb - 1
          val m = nextPow2 outLen
          val out = Array.array (outLen, czero)
          fun padRe (src, len) =
            let val r = raZeros m
            in raFill (r, len, fn i => C.re (Array.sub (src, i))); r
            end
          fun padIm (src, len) =
            let val r = raZeros m
            in raFill (r, len, fn i => C.im (Array.sub (src, i))); r
            end
          val ar = padRe (a, la)
          val ai = padIm (a, la)
          val other = if a = b then NONE else SOME (padRe (b, lb), padIm (b, lb))
        in
          cyclic (plan m, ar, ai, other);
          zipOut (out, ar, ai);
          out
        end
    end

  fun circularConvolve (a : real array, b : real array) =
    let
      val n = Array.length a
    in
      if Array.length b <> n then
        raise Shape ("circularConvolve: lengths " ^ Int.toString n ^ " and "
                     ^ Int.toString (Array.length b) ^ " differ")
      else if n <= directLimit then
        let
          fun term (i, j, acc) =
            if j >= n then acc
            else
              term (i, j + 1,
                    acc + Array.sub (a, j) * Array.sub (b, (i - j + n) mod n))
        in
          Array.tabulate (n, fn i => term (i, 0, 0.0))
        end
      else
        let
          val out = Array.array (n, 0.0)
          val ar = raFromReal a
          val ai = raZeros n
          val other = if a = b then NONE else SOME (raFromReal b, raZeros n)
        in
          cyclic (plan n, ar, ai, other);
          copyOut (out, ar);
          out
        end
    end

  fun reverseR (a : real array) =
    let val n = Array.length a
    in Array.tabulate (n, fn i => Array.sub (a, n - 1 - i))
    end

  (* Cross-correlation is convolution with the second operand reversed. *)
  fun correlate (a : real array, b : real array) = convolveFast (a, reverseR b)

  (* Autocorrelation through the power spectrum (Wiener-Khinchin): with x
     zero-padded to m >= 2n - 1, r = ifft |fft x|^2 holds lag L >= 0 at index
     L. Only non-negative lags are read, and mirrored, so the result is
     exactly symmetric. *)
  fun autocorrelate (x : real array) =
    let
      val n = Array.length x
      fun lagDirect l =
        let
          fun loop (j, acc) =
            if j + l >= n then acc
            else loop (j + 1, acc + Array.sub (x, j + l) * Array.sub (x, j))
        in
          loop (0, 0.0)
        end
    in
      if n = 0 then Array.fromList []
      else if n <= directLimit then
        Array.tabulate (2 * n - 1, fn i => lagDirect (Int.abs (i - (n - 1))))
      else
        let
          val out = Array.array (2 * n - 1, 0.0)
          val m = nextPow2 (2 * n - 1)
          val fr = padR (x, m)
          val fi = raZeros m
          val p = plan m
          fun square i =
            if i >= m then ()
            else
              let
                val a = RA.sub (fr, i)
                val b = RA.sub (fi, i)
              in
                RA.update (fr, i, a * a + b * b);
                RA.update (fi, i, 0.0);
                square (i + 1)
              end
        in
          forward (p, fr, fi);
          square 0;
          inverse (p, fr, fi);
          Array.modifyi (fn (i, _) => RA.sub (fr, Int.abs (i - (n - 1)))) out;
          out
        end
    end

  (* ---- index and scaling helpers ---- *)

  fun fftshift a =
    let val n = Array.length a
    in Array.tabulate (n, fn i => Array.sub (a, (i + (n + 1) div 2) mod n))
    end

  fun ifftshift a =
    let val n = Array.length a
    in Array.tabulate (n, fn i => Array.sub (a, (i + n div 2) mod n))
    end

  fun fftfreq (n, d : real) =
    if n < 0 then raise Shape ("fftfreq: negative length " ^ Int.toString n)
    else
      let
        val scale = real n * d
        val firstNeg = (n + 1) div 2
      in
        Array.tabulate
          (n, fn i => real (if i < firstNeg then i else i - n) / scale)
      end

  fun rfftfreq (n, d : real) =
    if n < 0 then raise Shape ("rfftfreq: negative length " ^ Int.toString n)
    else if n = 0 then Array.fromList []
    else
      let val scale = real n * d
      in Array.tabulate (n div 2 + 1, fn i => real i / scale)
      end

  fun nextFastLen n =
    if n > maxPow2 then
      raise Shape ("nextFastLen: " ^ Int.toString n ^ " is too large")
    else nextPow2 n

  fun zeroPad n (a : C.t array) =
    let
      val len = Array.length a
    in
      if n < len then
        raise Shape ("zeroPad: target length " ^ Int.toString n
                     ^ " is shorter than the input (" ^ Int.toString len ^ ")")
      else Array.tabulate (n, fn i => if i < len then Array.sub (a, i) else zero ())
    end

  (* Forward transform, or with `inv` the unnormalized inverse transform (the
     conjugate-kernel sum), scaled by `s`. *)
  fun scaled (inv, s : real) (a : C.t array) =
    let
      val n = Array.length a
      val out = Array.array (n, czero)
      val re = raFromRe a
      val im = raFromIm a
    in
      (if inv then forward (plan n, im, re) else forward (plan n, re, im));
      Array.modifyi
        (fn (i, _) => C.complex (s * RA.sub (re, i), s * RA.sub (im, i))) out;
      out
    end

  fun fftNorm norm (a : C.t array) =
    let val n = Array.length a
    in
      if n = 0 then Array.fromList []
      else
        case norm of
          Backward => fftAccurate a
        | Ortho => scaled (false, 1.0 / Math.sqrt (real n)) a
        | Forward => scaled (false, 1.0 / real n) a
    end

  fun ifftNorm norm (a : C.t array) =
    let val n = Array.length a
    in
      if n = 0 then Array.fromList []
      else
        case norm of
          Backward => ifftAccurate a
        | Ortho => scaled (true, 1.0 / Math.sqrt (real n)) a
        | Forward => scaled (true, 1.0) a
    end

  fun power (a : C.t array) =
    Array.tabulate
      (Array.length a, fn i =>
        let val z = Array.sub (a, i)
        in C.re z * C.re z + C.im z * C.im z
        end)

  fun phase (a : C.t array) =
    Array.tabulate
      (Array.length a, fn i =>
        let val z = Array.sub (a, i)
        in Math.atan2 (C.im z, C.re z)
        end)
end
