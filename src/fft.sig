(* fft.sig

   The discrete Fourier transform over `Complex.t` arrays, plus a couple of
   real-input conveniences. All functions are pure and allocate fresh output
   arrays; the input is never mutated.

   Conventions (unnormalized forward transform):

     fft  x : X[k] = sum_{j=0}^{n-1} x[j] * exp(-2*pi*i*j*k/n)
     ifft X : x[j] = (1/n) sum_{k=0}^{n-1} X[k] * exp(+2*pi*i*j*k/n)

   so `ifft (fft x) = x` up to floating-point rounding. Power-of-two lengths
   use an iterative radix-2 Cooley-Tukey transform; other lengths use
   Bluestein's chirp-z algorithm, so every length is handled in O(n log n).
   An empty array transforms to an empty array.

   Two kernels. The nine original functions (`fft`, `ifft`, `rfft`, `irfft`,
   `fft2`, `ifft2`, `dct`, `idct`, `convolve`) are frozen: they return, bit
   for bit, what they returned in the first release, at the same cost. The
   functions added since (plans, split arrays, the half spectrum, correlation,
   and the `...Accurate` / `...Fast` variants of the original nine) run on a
   second kernel with table-driven twiddle factors. The two agree to within
   rounding, not bit for bit; the second is the more accurate one, and the
   one to prefer in new code (see "Accurate and fast variants").

   `Shape` is the only exception the library raises on purpose: for ragged
   matrices, operands whose lengths must agree and do not, a plan used on the
   wrong length, negative lengths, and lengths too large to plan. *)

signature FFT =
sig
  (* Raised by `fft2`/`ifft2` when the rows are not all the same length, and
     by the functions below that document it. The string says which argument
     was wrong; its wording is not part of the interface. *)
  exception Shape of string

  (* Forward DFT. *)
  val fft : Complex.t array -> Complex.t array

  (* Inverse DFT (the 1/n-normalized conjugate transform). *)
  val ifft : Complex.t array -> Complex.t array

  (* Forward DFT of a purely real signal (each sample embedded as x + 0i). *)
  val rfft : real array -> Complex.t array

  (* Inverse real FFT: the real part of `ifft`, discarding the (rounding-sized)
     imaginary component. For a spectrum produced from a real signal this
     recovers that signal, i.e. `irfft (rfft x) = x` up to rounding. *)
  val irfft : Complex.t array -> real array

  (* Separable 2D forward / inverse DFT of a row-major matrix (an array of
     equal-length rows): transform every row, then every column. `ifft2` is
     1/(rows*cols)-normalized, so `ifft2 (fft2 m) = m` up to rounding.
     Rectangular matrices are supported; an empty matrix (no rows) maps to an
     empty matrix, and a matrix of empty rows maps to the same shape. Raises
     `Shape` if the rows differ in length. *)
  val fft2  : Complex.t array array -> Complex.t array array
  val ifft2 : Complex.t array array -> Complex.t array array

  (* Discrete cosine transform, type II (unnormalized):

       dct  x : X[k] = sum_{j=0}^{n-1} x[j] * cos(pi*(2j+1)*k/(2n))

     and its exact inverse, the type-III transform scaled by 1/n:

       idct X : x[j] = (1/n) * (X[0] + 2 * sum_{k=1}^{n-1}
                                          X[k] * cos(pi*(2j+1)*k/(2n)))

     so `idct (dct x) = x` up to rounding. Both map an empty array to an empty
     array. *)
  val dct  : real array -> real array
  val idct : real array -> real array

  (* Linear convolution of two real sequences via the FFT. The result has
     length `length a + length b - 1` (empty if either input is empty), and
     equals the direct sum-of-products convolution up to rounding. *)
  val convolve : real array * real array -> real array

  (* ---- Accurate and fast variants ----

     The same nine transforms on the plan kernel. Each has the type, the
     conventions, the empty-input behaviour and the `Shape` cases of the
     function it is named after, and agrees with it to within rounding; the
     results are not the same bits.

     `fftAccurate`, `ifftAccurate`, `rfftAccurate`, `irfftAccurate`,
     `fft2Accurate`, `ifft2Accurate`: twiddle factors are read from a table
     of directly evaluated cos/sin values instead of being built up by a
     running product, so the relative error stays near 1e-15 at every length,
     where that of `fft` grows with the length (about 1e-14 at n = 1024 and
     1e-11 at n = 2^20). `fftAccurate a` is `fftWith (plan (length a)) a`,
     and so on. Each call builds its tables first, which makes a single call
     on a power-of-two length slower than `fft` (about 2x at n = 16, 1.3x at
     n = 1024, 1.15x at n = 65536 under MLton) and about level with it for
     other lengths; code that transforms many arrays of one length should
     build the plan once and call `fftWith`/`ifftWith`, which then costs
     about what `fft` does for a power of two and 1.6x less for other
     lengths. `fft2Accurate` builds one plan per axis. Axis twiddles are
     exact, so for example the Nyquist bin of `rfftAccurate` on integer
     input is an exact integer.

     `dctFast`, `idctFast`: one n-point transform each, O(n log n), where
     `dct` uses a 2n-point transform and `idct` the O(n^2) defining sum.
     `dctFast` is the quicker from a few dozen points (1.65x at n = 64, 2x at
     n = 1000, 1.2x slower at n = 8); `idctFast`
     is `idct` itself up to n = 32, where the defining sum is the quicker,
     and the transform above that (22x quicker at n = 1024). They invert each
     other, and each inverts the other family's transform, up to rounding.
     Infinite input to `dctFast` gives infinite or NaN output where `dct`
     gives NaN throughout.

     `convolveFast`: the direct sum when the shorter operand has at most 8
     samples (much cheaper than three transforms, exact for integer-valued
     input, and a NaN or infinity only reaches the outputs it takes part in),
     the plan kernel otherwise, which is more accurate than `convolve` and
     costs the same for long operands (up to 1.2x more when the shorter has 9
     to 64 samples, because the tables are built per call). When both
     operands are the same array it is transformed once. *)
  val fftAccurate   : Complex.t array -> Complex.t array
  val ifftAccurate  : Complex.t array -> Complex.t array
  val rfftAccurate  : real array -> Complex.t array
  val irfftAccurate : Complex.t array -> real array
  val fft2Accurate  : Complex.t array array -> Complex.t array array
  val ifft2Accurate : Complex.t array array -> Complex.t array array
  val dctFast       : real array -> real array
  val idctFast      : real array -> real array
  val convolveFast  : real array * real array -> real array

  (* ---- Plans ----

     A plan holds the tables that depend only on the transform length: the
     bit-reversal permutation and twiddle factors for a power of two, plus the
     chirp and the transformed convolution kernel for any other length. Build
     one with `plan n` and reuse it for every length-n transform;
     `fftAccurate a` is `fftWith (plan (length a)) a`. `plan n` itself only
     records the length: the tables are built by the first transform that
     uses the plan and are never changed afterwards, so a plan behaves as an
     immutable value and can be shared freely.

     `plan` raises `Shape` for n < 0 and for a length too large to plan: one
     that is not a power of two and exceeds 2^29 (such a length is padded to
     a power of two of at least 2n - 1, which would not fit a 32-bit int).
     `fftWith`/`ifftWith` raise `Shape` when the array length differs from
     `planSize`.

     `fftWith`/`ifftWith` compute the same sums as `fft`/`ifft` and agree
     with them to within rounding, not bit for bit. *)
  type plan
  val plan     : int -> plan
  val planSize : plan -> int
  val fftWith  : plan -> Complex.t array -> Complex.t array
  val ifftWith : plan -> Complex.t array -> Complex.t array

  (* ---- Split real/imaginary arrays ----

     The same transforms on a pair (re, im) of equal-length real arrays, which
     is the representation the kernel works on; this avoids building a
     `Complex.t array` at all. Both results are fresh arrays. Raise `Shape`
     if the two arrays differ in length (or, for the `With` forms, do not
     match the plan). *)
  val fftRI      : real array * real array -> real array * real array
  val ifftRI     : real array * real array -> real array * real array
  val fftRIWith  : plan -> real array * real array -> real array * real array
  val ifftRIWith : plan -> real array * real array -> real array * real array

  (* ---- Half-spectrum real transform ----

     `rfftHalf x` returns only the non-redundant bins 0 .. n div 2 of the DFT
     of a real signal of length n (n div 2 + 1 values; the rest follow from
     X[n-k] = conj X[k]). This is what numpy.fft.rfft returns; `rfft` above
     keeps returning all n bins. Even lengths cost one complex FFT of length
     n/2. An empty signal gives an empty spectrum.

     `irfftHalf (n, X)` is the inverse: the length-n real signal whose
     half spectrum is X. The length is explicit because n = 2h and n = 2h + 1
     have the same number of bins. It raises `Shape` unless X has exactly
     n div 2 + 1 bins (0 bins for n = 0) and for n < 0. The imaginary parts of
     bin 0 and, for even n, of bin n/2 are ignored (they are zero for the
     spectrum of a real signal). `irfftHalf (n, rfftHalf x) = x` up to
     rounding for `length x = n`. *)
  val rfftHalf  : real array -> Complex.t array
  val irfftHalf : int * Complex.t array -> real array

  (* ---- Convolution and correlation ----

     `convolveC` is `convolve` for complex sequences.

     `circularConvolve (a, b)` is the cyclic convolution of two sequences of
     the same length n: c[i] = sum_j a[j] * b[(i - j) mod n]. Raises `Shape`
     if the lengths differ.

     `correlate (a, b)` is the full cross-correlation, of length
     `length a + length b - 1` (empty if either is empty): entry i holds lag
     L = i - (length b - 1),

       c[i] = sum_j a[j + L] * b[j]

     over the j for which both indices are in range (numpy.correlate in
     "full" mode). `autocorrelate x = correlate (x, x)` up to rounding, with
     lag 0 in the middle (index length x - 1); its result is exactly
     symmetric.

     All four use a direct sum when the shorter operand has at most 8
     samples, which is exact for integer-valued input, and the plan kernel
     otherwise, as `convolveFast` does (`correlate (a, b)` is `convolveFast`
     with b reversed). `convolve` itself always goes through the FFT. *)
  val convolveC        : Complex.t array * Complex.t array -> Complex.t array
  val circularConvolve : real array * real array -> real array
  val correlate        : real array * real array -> real array
  val autocorrelate    : real array -> real array

  (* ---- Index and scaling helpers ----

     `fftshift` rotates a spectrum so that bin 0 sits in the middle (index
     n div 2) with negative frequencies to its left; `ifftshift` undoes it
     (the two differ for odd n). They work on arrays of any element type.

     `fftfreq (n, d)` gives the frequency of each of the n bins of `fft` for
     sample spacing d: [0, 1, ..., (n-1) div 2, -(n div 2), ..., -1] / (n*d).
     `rfftfreq (n, d)` gives those of `rfftHalf`: [0, 1, ..., n div 2] / (n*d)
     (empty for n = 0). Both raise `Shape` for n < 0. A spacing of 0 is not
     an error: the division gives infinities and NaN.

     `nextFastLen n` is a length >= n (and >= 1) for which the transforms
     take their fastest path; today that is the next power of two. Raises `Shape` if no
     such length fits in a 32-bit int (n > 2^30).

     `zeroPad n a` copies a and appends zeros up to length n; raises `Shape`
     if n is less than the length of a. *)
  val fftshift    : 'a array -> 'a array
  val ifftshift   : 'a array -> 'a array
  val fftfreq     : int * real -> real array
  val rfftfreq    : int * real -> real array
  val nextFastLen : int -> int
  val zeroPad     : int -> Complex.t array -> Complex.t array

  (* Where the 1/n factor of a transform pair goes. `Backward` is the
     convention of `fft`/`ifft` (none on the forward transform, 1/n on the
     inverse); `Ortho` puts 1/sqrt n on both, making the transform unitary;
     `Forward` puts 1/n on the forward transform and none on the inverse.
     `ifftNorm m (fftNorm m x) = x` up to rounding for each m. Both run on
     the plan kernel: `fftNorm Backward` is `fftAccurate`, and equals `fft`
     to within rounding. *)
  datatype norm = Backward | Ortho | Forward
  val fftNorm  : norm -> Complex.t array -> Complex.t array
  val ifftNorm : norm -> Complex.t array -> Complex.t array

  (* Per-bin squared magnitude re^2 + im^2, and per-bin phase
     `Math.atan2 (im, re)`, in [-pi, pi]. The phase follows the sign of a
     zero imaginary part: -1 + 0i has phase pi and -1 - 0i has phase -pi. A
     zero bin has phase 0 only when it is +0 + 0i; the other three zeros give
     -0 (for +0 - 0i), pi (for -0 + 0i) and -pi (for -0 - 0i). Transforms
     produce negative zeros routinely, so round or threshold the bin before
     taking the phase of a value that may be zero. *)
  val power : Complex.t array -> real array
  val phase : Complex.t array -> real array
end
