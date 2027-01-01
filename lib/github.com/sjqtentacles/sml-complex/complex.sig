(* complex.sig

   Complex numbers over the SML `real` type. Values are immutable and the
   representation is abstract; build them with `complex` or `fromPolar` and
   take them apart with `re`/`im` or `toPolar`.

   Transcendental operations use the standard principal-branch definitions:
   `exp (a + bi) = e^a (cos b + i sin b)`, `ln z = ln |z| + i arg z` with
   `arg z` in (~pi, pi] (see `arg` for negative zero), principal `sqrt`, and
   `pow (z, w) = exp (w * ln z)`. *)

signature COMPLEX =
sig
  type t

  (* `complex (a, b)` is the number a + bi. *)
  val complex : real * real -> t

  (* Real and imaginary parts. *)
  val re : t -> real
  val im : t -> real

  (* Complex conjugate: conj (a + bi) = a - bi. *)
  val conj : t -> t

  (* Modulus |z| and argument arg z (radians, in (~pi, pi]).
     `arg (a + bi)` is `Math.atan2 (b, a)`, which looks at the sign of a zero:
     on the negative real axis an imaginary part of ~0.0 gives ~pi rather than
     pi, so `arg (conj (complex (~1.0, 0.0)))` is ~pi. `ln` inherits this. *)
  val abs : t -> real
  val arg : t -> real

  (* Field operations. `divide` divides the first argument by the second. *)
  val add    : t * t -> t
  val sub    : t * t -> t
  val mul    : t * t -> t
  val divide : t * t -> t

  (* Multiply by a real scalar: scale (k, z) = k * z. *)
  val scale : real * t -> t

  (* Principal-branch transcendentals. `pow (z, w)` is 1 when w = 0 and 0 when
     z = 0 and Re w > 0; every other power of zero is NaN. *)
  val exp  : t -> t
  val ln   : t -> t
  val sqrt : t -> t
  val pow  : t * t -> t

  (* Trigonometric functions, defined for complex arguments via the standard
     identities (e.g. sin (a + bi) = sin a cosh b + i cos a sinh b). *)
  val sin : t -> t
  val cos : t -> t
  val tan : t -> t

  (* Hyperbolic functions (sinh (a + bi) = sinh a cos b + i cosh a sin b). *)
  val sinh : t -> t
  val cosh : t -> t
  val tanh : t -> t

  (* Principal-branch inverse trigonometric functions.
     asin z = -i ln (iz + sqrt (1 - z^2)); acos z = pi/2 - asin z;
     atan z = (i/2)(ln (1 - iz) - ln (1 + iz)).

     Branch cuts (of these and of the inverse hyperbolic functions below). On
     a cut the value is fixed by the formula and does not depend on the sign
     of a zero component, unlike C99 Annex G; it is the limit from the side
     named here:
       asin, acos, atanh   real axis, |x| > 1:      x > 1 continuous with the
                           lower half-plane, x < -1 with the upper half-plane
                           (asin 2 = pi/2 - 1.3170i, whichever zero Im has);
       atan, asinh         imaginary axis, |y| > 1: y > 1 continuous with the
                           right half-plane, y < -1 with the left half-plane
                           (atan (2i) = pi/2 + 0.5493i).
     `ln`, `sqrt`, `pow` and `acosh` follow `arg` instead, so they do look at
     the sign of a zero imaginary part: on the negative real axis (for acosh:
     the real axis below 1) +0.0 is continuous with the upper half-plane and
     ~0.0 with the lower one (sqrt (-4 + 0i) = 2i, sqrt (-4 - 0i) = -2i). *)
  val asin : t -> t
  val acos : t -> t
  val atan : t -> t

  (* Principal-branch inverse hyperbolic functions.
     asinh z = ln (z + sqrt (z^2 + 1));
     acosh z = ln (z + sqrt (z + 1) * sqrt (z - 1)), whose real part is >= 0;
     atanh z = (1/2) ln ((1 + z)/(1 - z)). *)
  val asinh : t -> t
  val acosh : t -> t
  val atanh : t -> t

  (* `nthRoots (z, n)` returns the n complex n-th roots of z, i.e. the
     solutions w of w^n = z, ordered by increasing argument starting from the
     principal root. They are distinct when z is nonzero; for z = 0 the list
     is n zeros. Requires n >= 1 (raises Domain otherwise). *)
  val nthRoots : t * int -> t list

  (* Polar form. `theta` is in radians. *)
  val fromPolar : {r : real, theta : real} -> t
  val toPolar   : t -> {r : real, theta : real}

  (* Human-readable rendering with 6 decimals, correctly rounded, e.g.
     "1.000000 + 2.000000i" or "3.000000 - 4.000000i". A component that rounds
     to zero prints without a minus sign; non-finite components print as "nan",
     "inf" and "-inf". *)
  val toString : t -> string

  (* ---- Constants, conversions and predicates ---- *)

  (* 0, 1 and the imaginary unit. *)
  val zero : t
  val one  : t
  val i    : t

  (* `fromReal x` is x + 0i; `toPair z` is (re z, im z). *)
  val fromReal : real -> t
  val toPair   : t -> real * real

  (* Negation, and the reciprocal `inv z = divide (one, z)` (NaN for z = 0,
     like every division by zero here). The reciprocal of an infinite z
     without a NaN component is 0. *)
  val neg : t -> t
  val inv : t -> t

  (* Squared modulus a^2 + b^2, with no square root (and no protection against
     overflow: use `abs` for components beyond about 1E150). *)
  val norm : t -> real

  (* `cis theta` = cos theta + i sin theta, the unit-modulus number e^(i theta). *)
  val cis : real -> t

  (* `isNaN z`: some component is NaN. `isFinite z`: both components are
     finite. *)
  val isNaN    : t -> bool
  val isFinite : t -> bool

  (* `equal` is `Real.==` on both components: 0.0 equals ~0.0 and NaN equals
     nothing. `approxEq tol (z, w)` holds when z and w are `equal` or
     |z - w| <= tol; it is false when either is NaN. *)
  val equal    : t * t -> bool
  val approxEq : real -> t * t -> bool

  (* Lexicographic order, real part first, then imaginary part. This is an
     ordering for sorting and for keys, not an order compatible with `mul`.
     Raises IEEEReal.Unordered when a NaN has to be compared, as `Real.compare`
     does. *)
  val compare : t * t -> order

  (* Sum and product of a list, folding from the left and starting from the
     first element: `sum [z]` and `product [z]` are z itself, bit for bit
     (signed zeros and infinities included), `sum [] = zero` and
     `product [] = one`. *)
  val sum     : t list -> t
  val product : t list -> t

  (* ---- Further powers and logarithms ---- *)

  (* `powInt (z, n)` is z^n by repeated squaring: exact whenever the products
     are (powInt (2 + 0i, 10) is exactly 1024, where `pow` rounds), and on no
     branch cut. A negative n gives 1 / z^|n|, computed as (1 / z)^|n| when
     z^|n| itself leaves the range of `real`, so the result is right up to the
     edges: powInt (2 + 0i, ~1050) is exactly 2^-1050, a result too small is 0
     and one too large is infinite, never NaN for a finite nonzero z. A real
     or purely imaginary base keeps its zero component when a power
     overflows (powInt (2 + 0i, 2000) is inf + 0i). `powInt (z, 0) = one` for
     every z, a negative power of zero is NaN, and a negative power of an
     infinite z is 0. *)
  val powInt : t * int -> t

  (* `powReal (z, x)` is the principal value |z|^x e^(i x arg z), equal to
     `pow (z, fromReal x)` up to rounding, with the same values at zero
     (z^0 = 1, 0^x = 0 for x > 0, NaN for x < 0). A positive real base gives an
     exactly real result. *)
  val powReal : t * real -> t

  (* Logarithms to base 10, base 2 and an arbitrary complex base:
     `logBase (b, z) = ln z / ln b`. `log2` of a power of two is exact.
     Unlike `ln`, these three and `log1p` keep the real part accurate when
     |z| is within rounding of 1 (where `ln` returns 0 or a multiple of
     1.1E~16) and finite when |z| overflows although z is finite. *)
  val log10   : t -> t
  val log2    : t -> t
  val logBase : t * t -> t

  (* `expm1 z = exp z - 1` and `log1p z = ln (1 + z)`, computed so that a small
     z keeps its digits (exp z - 1 itself returns 0 below about 1E~16). The
     real part of `log1p` is also accurate near the circle |1 + z| = 1, where
     it is small and ln |1 + z| cancels. *)
  val expm1 : t -> t
  val log1p : t -> t

  (* Reciprocal trigonometric functions 1 / cos z, 1 / sin z and cos z / sin z.
     They tend to 0 (sec, csc) or -+i (cot) for large |Im z| instead of turning
     into NaN once cos z and sin z overflow; each component of `cot` is
     accurate on its own, including the real part while it shrinks next to
     the imaginary part -+1. At a zero of the denominator the result is
     NaN. *)
  val sec : t -> t
  val csc : t -> t
  val cot : t -> t

  (* `nthRoot (z, n)` is the principal n-th root |z|^(1/n) e^(i arg z / n), the
     first element of `nthRoots (z, n)`. The two are `equal`; they differ in
     one bit: for a positive real z with imaginary part ~0.0, `nthRoot` keeps
     the negative zero (so nthRoot (conj z, n) = conj (nthRoot (z, n)), and
     nthRoot (z, 2) agrees with `sqrt`), while `nthRoots` returns 0.0 there.
     Requires n >= 1 (raises Domain otherwise). *)
  val nthRoot : t * int -> t

  (* ---- Text ---- *)

  (* `fmt spec z` renders both components as `Real.fmt spec` would lay them
     out, joined as in `toString` ("a + bi" or "a - bi"), but with "-" for
     every minus sign and with digits produced by exact arithmetic, so the
     result is correctly rounded (ties to even on the exact binary value) and
     the same bytes on every compiler. Per component:
       FIX (SOME n)  n decimals, "3.142"; n = 0 prints no point. Default n = 6,
                     so `fmt (StringCvt.FIX NONE) = toString`.
       SCI (SOME n)  one digit, n decimals and an exponent: "3.142E0",
                     "1.500E-7". Default n = 6.
       GEN (SOME n)  at most n significant digits (default 12) with trailing
                     zeros and a trailing point removed; scientific layout when
                     the decimal exponent is below -4 or at least n, as C's %g:
                     "3", "0.25", "1.5E-7", "1E20".
       EXACT         the fewest digits that read back as the same real (and
                     of those the nearest to it), in the IEEEReal.toString
                     layout: "0.3142E1", "0.5", "0.0".
     A component that rounds to zero prints without a minus sign, except under
     EXACT, which prints "-0.0" for negative zero so that
     `fromString (fmt StringCvt.EXACT z)` returns z bit for bit (for z without
     NaN). Non-finite components print as "nan", "inf" and "-inf" in every
     format. Raises Size for a negative digit count (GEN: below 1), whatever
     the value of z. *)
  val fmt : StringCvt.realfmt -> t -> string

  (* `scan getc` reads a complex number after optional leading whitespace:
       a            "3", "-2.5", "1e-3"       real, imaginary part 0
       bi           "2i", "-0.5i", "i", "-i"  imaginary, real part 0
       a+bi, a-bi   "3+4i", "3 - 4i", "1 + i" spaces allowed around the operator
     Numbers follow the Basis real syntax (digits, optional fraction, optional
     E exponent; a leading "+", "-" or "~" sign), or are "inf", "infinity" or
     "nan" in any letter case; the second number may carry its own sign
     ("1 + -2i"). The unit is a lower-case "i" directly after its number.
     Decimal-to-binary conversion is exact (round to nearest, ties to even),
     independent of `Real.scan`, for any number of digits and any exponent,
     in time linear in the length of the input.

     Once an operator follows the first number an imaginary part must follow:
     "1 + 2" and "1 + x" are rejected (NONE) rather than read as the prefix 1.
     Anything else after a complete number is left unread, as usual for a
     scanner. *)
  val scan : (char, 'a) StringCvt.reader -> (t, 'a) StringCvt.reader

  (* `fromString s` is `SOME z` when the whole of s, apart from surrounding
     whitespace, is a complex number as read by `scan`, and NONE otherwise
     (trailing characters are an error, unlike `Real.fromString`). It inverts
     `toString` up to the 6 printed decimals and `fmt StringCvt.EXACT`
     exactly. *)
  val fromString : string -> t option
end
