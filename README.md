# sml-fft

[![CI](https://github.com/sjqtentacles/sml-fft/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-fft/actions/workflows/ci.yml)

Fast Fourier transforms in pure Standard ML — `fft`/`ifft` over complex
arrays, a real-input `rfft`, and FFT-based linear `convolve` — built on
[`sml-complex`](https://github.com/sjqtentacles/sml-complex). Also: reusable
plans, transforms on split real/imaginary arrays, the half-spectrum real
transform, 2D transforms, DCT-II/III, correlation, and the index and scaling
helpers familiar from `numpy.fft`. Power-of-two
lengths use an iterative **radix-2 Cooley-Tukey** transform; every other
length uses **Bluestein's** chirp-z algorithm, so all sizes run in
`O(n log n)`. No FFI, no external dependencies, and **deterministic**:
the test suite prints byte-identical output under both
[MLton](http://mlton.org/) and [Poly/ML](https://www.polyml.org/) (see
[Two kernels](#two-kernels) for what is identical bit for bit).

## Status

- 945 assertions, green on MLton and Poly/ML.
- Basis-library only; deterministic across compilers.
- Vendors `sml-complex` (Layout B), so the repo builds standalone.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-fft
smlpkg sync
```

Include the library's MLB, `src/fft.mlb`, from your own (it pulls in the
vendored `sml-complex`); adjust the path to wherever the checkout lives:

```
local
  $(SML_LIB)/basis/basis.mlb
  path/to/sml-fft/src/fft.mlb
in
  ...
end
```

This brings `structure Fft` (and the vendored `Complex`) into scope.

## Quick start

```sml
val signal = Array.fromList [1.0, 2.0, 3.0, 4.0, 5.0, 0.0, ~1.0, 2.0]

val spectrum = Fft.rfft signal            (* Complex.t array, length 8 *)
val mags     = Array.map Complex.abs spectrum

(* round-trips up to floating-point rounding *)
val back = Fft.ifft (Fft.fft (Array.map (fn x => Complex.complex (x, 0.0)) signal))

(* linear convolution via the FFT: a moving sum of width 3 *)
val conv = Fft.convolve (Array.fromList [1.0, 2.0, 3.0, 4.0, 5.0],
                         Array.fromList [1.0, 1.0, 1.0])
(* [1, 3, 6, 9, 12, 9, 5] up to rounding; Fft.convolveFast gives it exactly *)

(* many transforms of one length: build the tables once *)
val p       = Fft.plan 1024
val spectra = List.map (Fft.fftWith p) frames     (* frames: arrays of length 1024 *)

(* only the n/2 + 1 non-redundant bins of a real signal, with their frequencies *)
val half  = Fft.rfftHalf signal                    (* 5 bins for n = 8 *)
val freqs = Fft.rfftfreq (8, 1.0 / 44100.0)        (* in Hz *)
val back  = Fft.irfftHalf (8, half)                (* the signal again *)

(* where does `pattern` occur in `signal`? lag = index - (length pattern - 1) *)
val xc = Fft.correlate (signal, Array.fromList [3.0, 4.0, 5.0])
```

## API (`signature FFT`)

```sml
val fft      : Complex.t array -> Complex.t array   (* forward DFT          *)
val ifft     : Complex.t array -> Complex.t array   (* inverse, 1/n-scaled  *)
val rfft     : real array -> Complex.t array        (* DFT of a real signal *)
val convolve : real array * real array -> real array (* linear convolution  *)
```

The forward transform is unnormalized:

```
fft  x : X[k] = sum_{j=0}^{n-1} x[j] * exp(-2*pi*i*j*k/n)
ifft X : x[j] = (1/n) sum_{k=0}^{n-1} X[k] * exp(+2*pi*i*j*k/n)
```

so `ifft (fft x) = x` up to rounding. `convolve (a, b)` returns the linear
convolution of length `length a + length b - 1` (empty if either input is
empty). An empty array transforms to an empty array.

### More transforms

```sml
val irfft : Complex.t array -> real array              (* inverse real FFT     *)
val fft2  : Complex.t array array -> Complex.t array array  (* 2D forward DFT   *)
val ifft2 : Complex.t array array -> Complex.t array array  (* 2D inverse DFT   *)
val dct   : real array -> real array                   (* DCT-II (unnormalized)*)
val idct  : real array -> real array                   (* DCT-III, its inverse *)
```

- `rfft` returns all `n` bins (numpy's `rfft` returns `n/2 + 1`; that is
  `rfftHalf` below).
- `irfft` is the real part of `ifft`, so `irfft (rfft x) = x` up to rounding.
  It does not check that the spectrum is Hermitian: the imaginary part of the
  inverse is dropped silently.
- `fft2`/`ifft2` treat a `Complex.t array array` as a row-major matrix and
  transform along rows then columns (separable). `ifft2` is
  `1/(rows*cols)`-normalized, so `ifft2 (fft2 m) = m`. Rectangular and empty
  matrices are handled. Rows of different lengths raise `Fft.Shape`.
- `dct` is the unnormalized type-II transform
  `X[k] = sum_j x[j] cos(pi*(2j+1)*k/(2n))`; `idct` is the type-III transform
  scaled by `1/n`, the exact inverse, so `idct (dct x) = x`. For example
  `dct [1,1,1,1] = [4,0,0,0]`.

### Two kernels

The nine functions above (`fft`, `ifft`, `rfft`, `irfft`, `fft2`, `ifft2`,
`dct`, `idct`, `convolve`) are **frozen**: they return, bit for bit, what they
returned in the first release, signed zeros, NaN propagation and exceptions
included, and they cost the same. Programs that store, print or compare their
output exactly keep working.

Everything else in the library runs on a second kernel (the *plan kernel*),
which reads its twiddle factors from a table of directly evaluated `cos`/`sin`
values instead of building them up by a running product, and works on unboxed
real arrays. It is more accurate (see [Cost and accuracy](#cost-and-accuracy)),
and with a reused plan it costs the same for power-of-two lengths and less
for others. The two kernels compute the same sums and
agree to within rounding, never bit for bit, so pick one family per
computation and do not compare their results with `=`.

The plan kernel gives the same bits under MLton and Poly/ML (checked on
macOS arm64 for every length 0..130 and 62 larger ones up to 2^20; the test
suite prints a fingerprint of a sample of results, so `make verify-identical`
would catch a divergence). The original functions do too for power-of-two
lengths, `idct` and `convolve`; for other lengths, and for `dct`, their
results differ slightly between the two compilers on some inputs (about one
non-power-of-two case in ten and one `dct` case in four of those tried), as
they always have, because the C compiler behind MLton may merge a `cos`/`sin`
pair into one library call.

### Accurate and fast variants

```sml
val fftAccurate   : Complex.t array -> Complex.t array
val ifftAccurate  : Complex.t array -> Complex.t array
val rfftAccurate  : real array -> Complex.t array
val irfftAccurate : Complex.t array -> real array
val fft2Accurate  : Complex.t array array -> Complex.t array array
val ifft2Accurate : Complex.t array array -> Complex.t array array
val dctFast       : real array -> real array
val idctFast      : real array -> real array
val convolveFast  : real array * real array -> real array
```

These are the original nine on the plan kernel: same types, same
conventions, same `Shape` cases, results equal to within rounding.

| Instead of | Use | When |
|------------|-----|------|
| `fft`, `ifft`, `rfft`, `irfft` | `fftAccurate`, `ifftAccurate`, `rfftAccurate`, `irfftAccurate` | you want the error to stay near `1e-15` at any length (that of `fft` grows with the length, to about `1e-11` at `n = 2^20`), or exact values on the axes (`rfftAccurate [-2,5,1,-3]` is exactly `[1, -3-8i, -3, -3+8i]`; `rfft` gives `-2.9999999999999996` in bin 1) |
| the same, in a loop over one length | `fftWith`/`ifftWith` with one `plan` | always: the tables are built once |
| `fft2`, `ifft2` | `fft2Accurate`, `ifft2Accurate` | as above; also faster for non-power-of-two sides, because each axis is planned once (up to 1.8x slower for power-of-two sides) |
| `dct` | `dctFast` | `n` of a few dozen and up: one `n`-point transform instead of one of `2n` points (1.65x faster at `n = 64`, 2x at 1000, 1.2x slower at 8) |
| `idct` | `idctFast` | any `n`: it is `idct` itself up to `n = 32` and `O(n log n)` instead of the `O(n^2)` defining sum above that (22x faster at `n = 1024`) |
| `convolve` | `convolveFast` | a short operand (at most 8 samples: the direct sum, exact for integer input, and a NaN only reaches the outputs it takes part in), or simply better accuracy for long ones |

Keep the original name when existing output must not change by a bit.

### Plans and split arrays

```sml
type plan
val plan       : int -> plan
val planSize   : plan -> int
val fftWith    : plan -> Complex.t array -> Complex.t array
val ifftWith   : plan -> Complex.t array -> Complex.t array

val fftRI      : real array * real array -> real array * real array
val ifftRI     : real array * real array -> real array * real array
val fftRIWith  : plan -> real array * real array -> real array * real array
val ifftRIWith : plan -> real array * real array -> real array * real array
```

- A `plan` holds everything that depends only on the length: the bit-reversal
  permutation and the twiddle table, plus, for a length that is not a power of
  two, the chirp and the already-transformed Bluestein kernel. `fftAccurate a`
  is `fftWith (plan (length a)) a`, so a loop over same-length frames should
  build the plan once. `plan n` only records the length; the tables are built
  by the first transform that uses the plan and never change afterwards, so a
  plan can be shared like any immutable value.
- `fftWith`/`ifftWith` agree with `fft`/`ifft` to within rounding, not bit for
  bit (see [Two kernels](#two-kernels)).
- `fftRI`/`ifftRI` are the same transforms on a pair `(re, im)` of real
  arrays, the layout the kernel works on; no `Complex.t` values are built.
- `plan` raises `Shape` for a negative length and for a length that is too
  large to plan (not a power of two and above `2^29`: it would be padded past
  the largest power of two a 32-bit int holds); the `With` functions raise it
  when the input length is not `planSize`, and the `RI` functions when the two
  arrays differ in length.

### Half-spectrum real transform

```sml
val rfftHalf  : real array -> Complex.t array        (* bins 0 .. n div 2 *)
val irfftHalf : int * Complex.t array -> real array  (* (n, bins) -> signal *)
```

`rfftHalf x` is the first `n div 2 + 1` bins of `rfft x`; the others are
their conjugates. An even length costs one complex FFT of length `n/2`.
`irfftHalf` takes the output length because `n = 2h` and `n = 2h + 1` have the
same number of bins; it raises `Shape` if the bin count is not `n div 2 + 1`.
`rfftHalf [1,2,3,4] = [10, -2+2i, -2]`.

### Convolution and correlation

```sml
val convolveC        : Complex.t array * Complex.t array -> Complex.t array
val circularConvolve : real array * real array -> real array
val correlate        : real array * real array -> real array
val autocorrelate    : real array -> real array
```

- `convolveC` is `convolveFast` for complex sequences.
- `circularConvolve (a, b)` is the cyclic convolution
  `c[i] = sum_j a[j] * b[(i - j) mod n]` of two sequences of one length
  (`Shape` otherwise).
- `correlate (a, b)` has length `length a + length b - 1`; entry `i` is lag
  `L = i - (length b - 1)`, `c[i] = sum_j a[j + L] * b[j]` (numpy's
  `correlate` in `"full"` mode). `autocorrelate x` is `correlate (x, x)`,
  computed from the power spectrum; lag 0 is at index `length x - 1` and the
  result is exactly symmetric.
- When the shorter operand has at most 8 samples these four (and
  `convolveFast`) use the direct sum, which is exact for integer-valued input;
  longer operands go through the plan kernel. The original `convolve` always
  goes through the FFT.

### Helpers

```sml
val fftshift    : 'a array -> 'a array      (* bin 0 to the middle          *)
val ifftshift   : 'a array -> 'a array      (* and back (differs for odd n) *)
val fftfreq     : int * real -> real array  (* (n, spacing): bin frequencies *)
val rfftfreq    : int * real -> real array  (* the same for rfftHalf         *)
val nextFastLen : int -> int                (* a fast length >= n            *)
val zeroPad     : int -> Complex.t array -> Complex.t array

datatype norm = Backward | Ortho | Forward
val fftNorm  : norm -> Complex.t array -> Complex.t array
val ifftNorm : norm -> Complex.t array -> Complex.t array

val power : Complex.t array -> real array   (* re^2 + im^2    *)
val phase : Complex.t array -> real array   (* atan2 (im, re) *)
```

- `fftfreq (n, d)` is `[0, 1, ..., (n-1) div 2, -(n div 2), ..., -1] / (n*d)`;
  `fftshift` puts it in increasing order.
- `nextFastLen` is the next power of two today. `zeroPad n a` raises `Shape`
  if `n` is less than the length of `a`.
- `norm` says where the `1/n` goes: `Backward` (the default convention of
  `fft`/`ifft`: all on the inverse), `Ortho` (`1/sqrt n` on each, a unitary
  transform), `Forward` (all on the forward transform). `fftNorm` and
  `ifftNorm` run on the plan kernel: `fftNorm Backward` is `fftAccurate`.
- `phase` is `Math.atan2 (im, re)`, in `[-pi, pi]`, and follows the sign of a
  zero: `-1 + 0i` has phase `pi`, `-1 - 0i` has phase `-pi`, and of the four
  zeros only `+0 + 0i` has phase `0` (`+0 - 0i` gives `-0`, `-0 + 0i` gives
  `pi`, `-0 - 0i` gives `-pi`). Transforms produce negative zeros routinely,
  so threshold a bin before taking the phase of a value that may be zero.

### Cost and accuracy

| Path | Work |
|------|------|
| power-of-two length | one radix-2 transform, `O(n log n)` |
| any other length (Bluestein), `fft`/`ifft` | three transforms of the power of two `>= 2n - 1` |
| any other length, plan kernel | two such transforms with a reused plan, three on the plan's first use (the third is the kernel, stored in the plan) |
| `dct` | one `2n`-point transform |
| `idct` | the `O(n^2)` defining sum |
| `dctFast`, `idctFast` | one `n`-point transform each (`idctFast` is the defining sum up to `n = 32`) |
| `rfftHalf`, `irfftHalf`, even `n` | one `n/2`-point transform |
| `convolve` | three transforms of the power of two `>= la + lb - 1` |
| `convolveFast` and the correlation functions | the same (two when both operands are the same array), or the direct `O(la * lb)` sum when the shorter operand has at most 8 samples |

A plan's tables cost one `cos` and one `sin` per eight points, plus, for a
length that is not a power of two, a chirp and one transform of the kernel.
The `...Accurate` functions pay that on every call. Measured under MLton on
arm64 (microseconds per call, the machine was shared, so read the ratios):

| `n` | `fft` | `fftAccurate` | `fftWith`, plan reused |
|-----|-------|---------------|------------------------|
| 16 | 0.075 | 0.16 | 0.09 to 0.11 |
| 64 | 0.38 | 0.59 | 0.43 to 0.48 |
| 1024 | 9.4 | 12.0 | 9.8 to 10.6 |
| 65536 | 894 | 1019 | 870 to 934 |
| 100 | 6.9 | 7.3 | 4.0 |
| 1000 | 68 | 74 | 40 |
| 50000 | 5950 | 6200 | 3670 |

So a planned power-of-two transform costs about what `fft` does (the ranges
are two benchmark programs: MLton optimises the whole program, and the same
library code comes out up to 25% apart at small `n`), a planned transform of
any other length is 1.6 to 1.7 times faster, and an unplanned `fftAccurate`
is the slowest of the three for powers of two. Others: `dctFast` 1.65x faster
than `dct` at `n = 64` and 2x at 1000 (1.2x slower at `n = 8`); `idctFast`
1.5x faster than `idct` at `n = 64` and 22x at 1024; `convolveFast` 9x faster
than `convolve` for two 4-sample operands and 13x for 1000 by 3, level for
long operands, up to 1.2x slower when the shorter operand has 9 to 64 samples;
`fft2Accurate` 1.7x faster than `fft2` at 100 x 100 but 1.4x slower at
64 x 64 and 1.8x slower at 8 x 8, where the per-row conversion to split
arrays outweighs the shared plan.

Accuracy. The original functions build twiddle factors by a running product
along each butterfly stage, so their error grows with the length; the plan
kernel reads them from a table. Measured on unit-scale random input (MLton,
arm64), the round-trip error `max |ifft (fft x) - x|` and the error of an
impulse's transform against the exact `exp(-2 pi i k / n)`:

| `n` | `fft`/`ifft` round trip | `fft` impulse | plan kernel round trip | plan kernel impulse |
|-----|------------------------|---------------|------------------------|---------------------|
| 1000 | 5.0e-14 | 4.5e-14 | 1.4e-15 | 2.4e-15 |
| 1024 | 3.8e-14 | 1.8e-14 | 7.2e-16 | 6.5e-16 |
| 46342 | 8.3e-12 | 8.2e-12 | 2.0e-15 | 2.5e-15 |
| 65536 | 2.0e-12 | 6.8e-13 | 1.0e-15 | 6.9e-16 |
| 131072 | 4.5e-12 | 2.2e-12 | 1.1e-15 | 6.9e-16 |
| 1000000 | 9.4e-11 | 9.3e-11 | 2.8e-15 | 2.8e-15 |
| 1048576 | 2.7e-11 | 2.3e-11 | 1.0e-15 | 6.9e-16 |

### Memory under Poly/ML

Under Poly/ML a `real array` holds one separately allocated cell per element,
so the plan kernel works on the Basis's unboxed `RealArray` and allocates
nothing inside its loops. A transform allocates its result first, then its
working arrays, then (on a plan's first use) the plan's tables.

Poly/ML 5.9 has a weak spot that any program with large arrays can hit: a
request for a single object of a megabyte or more (most of all one to two
megabytes, an array of 131071 to 262143 elements), made when it happens to be
the request that triggers a collection in a young, small heap, can end the
process with `Run out of store` although memory is plentiful. The original
functions are seldom caught because nearly all they allocate is small boxed
numbers. The plan kernel allocates few arrays per transform, none of them in
the one-to-two-megabyte band except the result the caller asked for (a
two-megabyte block is taken where one megabyte would do), and in the
measurements made for this release it failed no more often than `fft` did
(no failure of either in 60 fresh processes per function at `n = 46342` and
`n = 131072` on a heavily loaded machine). If a program that builds many
arrays of that size in quick succession still meets the message, start it
with a larger initial heap (`--minheap 1G`) or a single collector thread
(`--gcthreads 1`).

### Conventions

- All functions are pure: each copies its input and returns a fresh array;
  inputs are never mutated.
- Power-of-two lengths take the in-place radix-2 path; other lengths take the
  Bluestein path (a single power-of-two convolution of a chirped signal).
- The original functions work on a `Complex.t array`, and `ifft` is the
  conjugate trick `conj (fft (conj X)) / n`. The plan kernel works on two
  unboxed real arrays (real and imaginary parts), its `Complex.t` entry points
  split their input and zip the result, and its inverse is the swap trick:
  exchange real and imaginary parts, run the forward transform, exchange again
  and divide by `n`.
- `Shape` is the only exception raised on purpose, and only where documented:
  ragged matrices, mismatched lengths, a plan of the wrong size, negative
  lengths, lengths too large to plan.
- Floating-point results are compared with an explicit tolerance in the tests
  (`eps = 1e-9` absolute in the original suite, `1e-9` relative to the largest
  expected value in the second, `1e-12` relative for the plan kernel) — never
  string- or structural-equality, since `Real.toString` differs between
  compilers and FFTs only recover values up to rounding.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml
make clean
```

Both compilers run the same strict-TDD suite (`test/test.sml`), whose oracle is
a naive `O(n^2)` DFT and a naive linear convolution. Highlights:

- **DFT equivalence:** `fft` matches the naive DFT for every size `1..64` and
  for `97, 127, 257, 1000, 1024`, so both the radix-2 and the Bluestein path
  are covered well past the small cases; long transforms (`46342`, `50000`,
  `65536`, `131072`) are checked by impulse and round-trip identities.
- **Inversion:** `ifft (fft x) ~= x` (and `fft (ifft X) ~= X`).
- **Linearity:** `fft(a*x + y) = a*fft(x) + fft(y)`.
- **Known transforms:** a constant signal maps to a delta at bin 0; a pure
  cosine maps to peaks of magnitude `n/2` at bins `±k`.
- **Parseval:** `sum |x[j]|^2 = (1/n) sum |X[k]|^2`.
- **Convolution theorem:** `convolve (a, b)` matches the direct convolution.
- **Direct-sum oracles** for `dct`, `idct` (sizes `1..64`), `fft2`,
  `convolveC`, `circularConvolve`, `correlate` and `autocorrelate`, and for
  `fftAccurate`, `dctFast`, `idctFast`, `convolveFast` and `fft2Accurate`,
  the plan-kernel ones held to `1e-12`.
- **Agreement between entry points:** `fftWith`, `fftRI` and `fftNorm
  Backward` equal `fftAccurate` bit for bit and `fft` within rounding;
  `rfftHalf` equals the first bins of `rfft`; `irfftHalf` equals `irfft` of
  the Hermitian extension.
- **Frozen results:** values the original functions returned in the first
  release (signed zeros, last-bit rounding, NaN propagation) are pinned.
- **Same bits from both compilers:** the names of one group of tests carry a
  fingerprint of a plan-kernel result, so `make verify-identical` compares
  those bits between MLton and Poly/ML.
- **Purity:** every function leaves its arguments untouched; empty inputs and
  every documented `Shape` case are exercised.

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
