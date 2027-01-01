(* complex.sml

   Complex numbers over `real`, represented as a (re, im) pair. The
   representation is sealed behind `COMPLEX` so callers go through the
   constructors and accessors. Transcendental functions use the standard
   principal-branch formulas (see complex.sig). *)

structure Complex :> COMPLEX =
struct
  type t = real * real

  fun complex (a, b) = (a, b)

  fun re ((a, _) : t) = a
  fun im ((_, b) : t) = b

  fun conj ((a, b) : t) = (a, ~b)

  (* The larger of |a| and |b|. *)
  fun maxAbs (a, b) = Real.max (Real.abs a, Real.abs b)

  (* The plain formula wherever a^2 + b^2 neither overflows nor loses digits to
     underflow; otherwise divide by the larger component first. *)
  fun abs ((a, b) : t) =
    let val s = a * a + b * b
    in
      if (s > 1E~280 andalso s < 1E300) orelse Real.isNan s then Math.sqrt s
      else
        let val m = maxAbs (a, b)
        in
          if m > 0.0 andalso Real.isFinite m
          then
            let val p = a / m
                val q = b / m
            in m * Math.sqrt (p * p + q * q) end
          else m
        end
    end
  fun arg ((a, b) : t) = Math.atan2 (b, a)

  fun add ((a, b) : t, (c, d) : t) = (a + c, b + d)
  fun sub ((a, b) : t, (c, d) : t) = (a - c, b - d)
  fun mul ((a, b) : t, (c, d) : t) = (a * c - b * d, a * d + b * c)

  (* The plain formula when every product in it is well inside the range of
     `real`; otherwise scale the denominator to a largest component of 1 first,
     and halve a large numerator so that its two products cannot overflow, or
     enlarge a tiny one so that they keep their digits. A zero, infinite or NaN
     operand has no such scale and keeps the plain formula. *)
  fun divide ((a, b) : t, (c, d) : t) =
    let
      val n = maxAbs (a, b)
      val m = maxAbs (c, d)
      fun usable x = x > 0.0 andalso Real.isFinite x
      fun moderate x = x > 1E~140 andalso x < 1E140
    in
      if usable n andalso usable m andalso not (moderate n andalso moderate m)
      then
        let
          val h = if n > 1.0 then 0.5
                  else if n < 1E~200 then 1152921504606846976.0   (* 2^60 *)
                  else 1.0
          val r = c / m
          val s = d / m
          val den = r * r + s * s
          val x = (h * a * r + h * b * s) / den
          val y = (h * b * r - h * a * s) / den
        in (x / m / h, y / m / h) end
      else if m > 0.0 andalso m < 1E~140 andalso n <= 0.0 then (0.0, 0.0)
      else
        let val den = c * c + d * d
        in ((a * c + b * d) / den, (b * c - a * d) / den) end
    end

  fun scale (k : real, (a, b) : t) = (k * a, k * b)

  (* `isZero x` guards the products below: when one factor is exactly zero the
     product is that zero, even if the other factor has overflowed to infinity
     (inf * 0 would be NaN). *)
  fun isZero x = Real.== (x, 0.0)

  (* exp(a + bi) = e^a (cos b + i sin b) *)
  fun exp ((a, b) : t) =
    let val ea = Math.exp a
    in (ea * Math.cos b, if isZero b then b else ea * Math.sin b) end

  (* ln z = ln|z| + i arg z, principal branch (arg in (~pi, pi]). *)
  fun ln z = (Math.ln (abs z), arg z)

  (* Principal square root, from the half-angle identities
     Re = sqrt ((|z| + a) / 2), Im = b / (2 Re). For a < 0 the two parts swap
     roles so that nothing cancels. *)
  fun sqrtMid (a, b) : t =
    let val t = Math.sqrt (0.5 * (Real.abs a + abs (a, b)))
    in
      if a >= 0.0 then (t, b / (2.0 * t))
      else (Real.abs b / (2.0 * t), Real.copySign (t, b))
    end

  (* 2^60; scaling by its square moves extreme arguments into mid range. *)
  val two60 = 1152921504606846976.0

  fun sqrt ((a, b) : t) =
    let val m = maxAbs (a, b)
    in
      if isZero a andalso isZero b then (0.0, b)
      else if Real.== (Real.abs b, Real.posInf) then (Real.posInf, b)
      else if m > 1E300 then
        let val (p, q) = sqrtMid (a / two60 / two60, b / two60 / two60)
        in (p * two60, q * two60) end
      else if m < 1E~280 then
        let val (p, q) = sqrtMid (a * two60 * two60, b * two60 * two60)
        in (p / two60, q / two60) end
      else sqrtMid (a, b)
    end

  (* z^w = exp(w * ln z), principal branch. ln 0 is infinite, so a zero base is
     answered directly where the power is defined: z^0 = 1, and 0^w = 0 when
     Re w > 0. Any other power of zero is NaN. *)
  fun pow (z : t, w : t) =
    if isZero (re w) andalso isZero (im w) then (1.0, 0.0)
    else if isZero (re z) andalso isZero (im z) andalso re w > 0.0
    then (0.0, 0.0)
    else exp (mul (w, ln z))

  fun fromPolar {r, theta} = (r * Math.cos theta, r * Math.sin theta)
  fun toPolar z = {r = abs z, theta = arg z}

  (* sin(a + bi) = sin a cosh b + i cos a sinh b. *)
  fun sin ((a, b) : t) =
    (if isZero a then a else Math.sin a * Math.cosh b, Math.cos a * Math.sinh b)
  (* cos(a + bi) = cos a cosh b - i sin a sinh b. *)
  fun cos ((a, b) : t) =
    (Math.cos a * Math.cosh b,
     if isZero a then 0.0 else ~ (Math.sin a * Math.sinh b))

  (* sinh(a + bi) = sinh a cos b + i cosh a sin b. *)
  fun sinh ((a, b) : t) =
    (Math.sinh a * Math.cos b, if isZero b then b else Math.cosh a * Math.sin b)
  (* cosh(a + bi) = cosh a cos b + i sinh a sin b. *)
  fun cosh ((a, b) : t) =
    (Math.cosh a * Math.cos b, if isZero b then 0.0 else Math.sinh a * Math.sin b)

  (* tanh(a + bi) = (sinh 2a + i sin 2b) / (cosh 2a + cos 2b). Past |a| = 20
     that is (+-1, 4 sin b cos b e^(-2|a|)) to full precision, and going through
     the quotient would soon overflow. *)
  fun tanhFar (a, b) : t =
    (if a < 0.0 then ~1.0 else 1.0,
     4.0 * Math.sin b * Math.cos b * Math.exp (~2.0 * Real.abs a))

  fun tanh ((a, b) : t) =
    if Real.abs a > 20.0 then tanhFar (a, b)
    else divide (sinh (a, b), cosh (a, b))
  (* tan z = -i tanh (iz) *)
  fun tan ((a, b) : t) =
    if Real.abs b > 20.0
    then let val (p, q) = tanhFar (b, a) in (q, p) end
    else divide (sin (a, b), cos (a, b))

  (* ln (1 + x) for x >= 0 without losing a small x: the rounding error of
     1 + x cancels between the logarithm and the divisor. *)
  fun log1p x =
    let val u = 1.0 + x
    in
      if u > 1E17 then Math.ln u
      else if u > 1.0 then Math.ln u * (x / (u - 1.0))
      else x
    end

  (* ln (|z|) + ln 2 for large z, where |z| itself may overflow. *)
  fun lnTwice (x, y) =
    let
      val m = Real.max (x, y)
      val q = if Real.isFinite m then Real.min (x, y) / m else 0.0
    in Math.ln m + Math.ln 2.0 + 0.5 * log1p (q * q) end

  (* Inverse sine and cosine of x + iy in the closed first quadrant, after Hull,
     Fairgrieve and Tang (ACM TOMS 23, 1997). Returns (s, c, v) with
     asin (x + iy) = s + iv and acos (x + iy) = c - iv. With r and s the
     distances to -1 and 1 and a = (r + s) / 2, the real part comes from x / a
     and the imaginary part is acosh a; the branches avoid the cancellation in
     a - x and a - 1. *)
  fun asinCos (x, y) =
    if x > 1E100 orelse y > 1E100
    then (Math.atan2 (x, y), Math.atan2 (y, x), lnTwice (x, y))
    else if y <= 1E~17 * Real.abs (x - 1.0) then
      (* So close to the real axis that y only matters to first order. *)
      if x < 1.0
      then (Math.asin x, Math.acos x, y / Math.sqrt ((1.0 - x) * (1.0 + x)))
      else
        let val w = Math.sqrt (x - 1.0) * Math.sqrt (x + 1.0)
        in
          (Math.pi / 2.0, if y > 0.0 then y / w else 0.0,
           log1p ((x - 1.0) + w))
        end
    else
      let
        val xp = x + 1.0
        val xm = x - 1.0
        val r = abs (xp, y)
        val s = abs (xm, y)
        val a = 0.5 * (r + s)
        val b = x / a
        val yy = y * y
        val (re, co) =
          if b <= 0.6417 then (Math.asin b, Math.acos b)
          else
            let
              val w =
                if x <= 1.0
                then Math.sqrt (0.5 * (a + x) * (yy / (r + xp) + (s - xm)))
                else y * Math.sqrt (0.5 * ((a + x) / (r + xp)
                                           + (a + x) / (s + xm)))
            in (Math.atan2 (x, w), Math.atan2 (w, x)) end
        val v =
          if a <= 1.5 then
            let
              val am1 =
                if x < 1.0
                then 0.5 * (yy / (r + xp) + yy / (s - xm))
                else 0.5 * (yy / (r + xp) + (s + xm))
            in log1p (am1 + Math.sqrt (am1 * (a + 1.0))) end
          else Math.ln (a + Math.sqrt (a * a - 1.0))
      in (re, co, v) end

  (* Sign of the imaginary part of asin (a + bi). On the cuts (b = 0, |a| > 1)
     the sign of a zero b is ignored and the function stays odd: the cut a > 1
     belongs to the lower half-plane and a < -1 to the upper one. *)
  fun signIm (a, b, v) =
    if b > 0.0 then v
    else if b < 0.0 then ~v
    else if a > 1.0 then ~v
    else if a < ~1.0 then v
    else b

  (* Principal value of -i ln (iz + sqrt (1 - z^2)). *)
  fun asin ((a, b) : t) : t =
    let val (s, _, v) = asinCos (Real.abs a, Real.abs b)
    in (if a < 0.0 then ~s else s, signIm (a, b, v)) end
  (* acos z = pi/2 - asin z (principal branch). *)
  fun acos ((a, b) : t) : t =
    let val (_, c, v) = asinCos (Real.abs a, Real.abs b)
    in (if a < 0.0 then Math.pi - c else c, ~ (signIm (a, b, v))) end

  (* asinh z = i asin (-iz), the principal value of ln (z + sqrt (z^2 + 1)). *)
  fun asinh ((a, b) : t) : t =
    let val (p, q) = asin (b, ~a)
    in (~q, p) end
  (* acosh z = ln (z + sqrt (z + 1) sqrt (z - 1)). The real part is never
     negative; the imaginary part is +-Re (acos z) with the sign of Im z. *)
  fun acosh ((a, b) : t) : t =
    let val (_, c, v) = asinCos (Real.abs a, Real.abs b)
    in (v, Real.copySign (if a < 0.0 then Math.pi - c else c, b)) end

  (* atanh z = (1/2) ln ((1 + z)/(1 - z)), from Kahan's real formulas
     Re = ln1p (4x / ((1 - x)^2 + y^2)) / 4 and
     Im = atan2 (2y, (1 - x)(1 + x) - y^2) / 2, for x = |a|. On the cuts (b = 0,
     |a| > 1) the sign of a zero b is ignored, as in `asin`. *)
  fun atanh ((a, b) : t) : t =
    let
      val x = Real.abs a
      val y = Real.abs b
      val m = Real.max (x, y)
      val (p, q) =
        if m > 1E100 then
          (* atanh z = 1/z +- i pi/2 *)
          (if Real.isFinite m
           then let val u = x / m
                    val w = y / m
                in u / (u * u + w * w) / m end
           else 0.0,
           Math.pi / 2.0)
        else if y < 1E~100 andalso Real.== (x, 1.0) then
          (* Next to the pole, where y^2 would underflow. *)
          (0.5 * (Math.ln 2.0 - Math.ln y), if y > 0.0 then Math.pi / 4.0 else 0.0)
        else
          (0.25 * log1p (4.0 * x / ((1.0 - x) * (1.0 - x) + y * y)),
           0.5 * Math.atan2 (2.0 * y, (1.0 - x) * (1.0 + x) - y * y))
    in (if a < 0.0 then ~p else p, signIm (a, b, q)) end
  (* atan z = -i atanh (iz), the principal value of
     (i/2)(ln (1 - iz) - ln (1 + iz)). *)
  fun atan ((a, b) : t) : t =
    let val (p, q) = atanh (~b, a)
    in (q, ~p) end

  (* The n n-th roots of r e^{i t}: r^{1/n} e^{i (t + 2 pi k)/n}, k = 0..n-1. *)
  fun nthRoots (z, n) =
    if n < 1 then raise Domain
    else
      let
        val rr = Math.pow (abs z, 1.0 / Real.fromInt n)
        val t0 = arg z
        val twoPi = 2.0 * Math.pi
      in
        List.tabulate
          (n, fn k =>
             fromPolar
               {r = rr, theta = (t0 + twoPi * Real.fromInt k) / Real.fromInt n})
      end

  (* `Real.toString` differs between compilers (MLton prints 1.0 as "1",
     Poly/ML as "1.0", and they disagree on digit count and exponent style).
     Emit a forced-decimal representation instead: always a decimal point,
     a leading "-" (not "~"), and a fixed 6 decimal places, so the output is
     byte-identical under both MLton and Poly/ML.

     `micros r` is |r| * 10^6 rounded to an integer (ties to even). A finite
     real is an integer times a power of two, so this is done exactly in
     LargeInt: no overflow, and no second rounding. *)
  fun pow2 n : LargeInt.int =
    if n <= 0 then 1
    else
      let val h = pow2 (n div 2)
      in if n mod 2 = 0 then h * h else 2 * h * h end

  fun micros r : LargeInt.int =
    if Real.abs r < 1E~7 then 0
    else
      let
        val {man, exp = e} = Real.toManExp (Real.abs r)
        (* |man| < 1 has 53 significant bits; 2^53 = 9007199254740992. The
           product is whole. TO_ZERO, because under TO_NEAREST Poly/ML 5.9.2 is
           off by one on odd integers from 2^52 to 2^53. *)
        val n = Real.toLargeInt IEEEReal.TO_ZERO (man * 9007199254740992.0)
                * 1000000
        val k = e - 53
      in
        if k >= 0 then n * pow2 k
        else
          let
            val d = pow2 (~k)
            val q = LargeInt.div (n, d)
            val twice = 2 * (n - q * d)
          in
            if twice > d orelse (twice = d andalso LargeInt.mod (q, 2) = 1)
            then q + 1 else q
          end
      end

  (* (is negative, digits). The sign is that of the rounded value, so nothing
     prints as a negative zero. *)
  fun fmt r =
    if Real.isNan r then (false, "nan")
    else if not (Real.isFinite r) then (r < 0.0, "inf")
    else
      let
        val n = micros r
        val whole = LargeInt.div (n, 1000000)
        val frac  = LargeInt.mod (n, 1000000)
      in
        (r < 0.0 andalso n > 0,
         LargeInt.toString whole ^ "."
         ^ StringCvt.padLeft #"0" 6 (LargeInt.toString frac))
      end

  fun toString ((a, b) : t) =
    let
      val (na, sa) = fmt a
      val (nb, sb) = fmt b
    in
      (if na then "-" else "") ^ sa ^ (if nb then " - " else " + ") ^ sb ^ "i"
    end

  (* ---- constants, predicates and folds ---- *)

  val zero : t = (0.0, 0.0)
  val one  : t = (1.0, 0.0)
  val i    : t = (0.0, 1.0)

  fun fromReal x : t = (x, 0.0)
  fun toPair (z : t) = z

  fun neg ((a, b) : t) : t = (~a, ~b)
  (* 1 / z. An infinite z (and no NaN) has the reciprocal 0; the division
     formula alone would make inf / inf of it. *)
  fun inv (z as (a, b) : t) : t =
    if (Real.isFinite a andalso Real.isFinite b)
       orelse Real.isNan a orelse Real.isNan b
    then divide (one, z)
    else zero
  fun norm ((a, b) : t) = a * a + b * b
  fun cis theta : t = (Math.cos theta, Math.sin theta)

  fun isNaN ((a, b) : t) = Real.isNan a orelse Real.isNan b
  fun isFinite ((a, b) : t) = Real.isFinite a andalso Real.isFinite b

  fun equal ((a, b) : t, (c, d) : t) = Real.== (a, c) andalso Real.== (b, d)
  fun approxEq tol (z, w) = equal (z, w) orelse abs (sub (z, w)) <= tol
  fun compare ((a, b) : t, (c, d) : t) =
    case Real.compare (a, c) of
        EQUAL => Real.compare (b, d)
      | other => other

  (* Both folds start from the first element rather than from 0 or 1, so a
     one-element list gives back its element unchanged (1 * z would turn an
     infinite component into NaN and lose the sign of a zero). *)
  fun sum [] = zero
    | sum (z :: zs) = List.foldl (fn (w, acc) => add (acc, w)) z zs
  fun product [] = one
    | product (z :: zs) = List.foldl (fn (w, acc) => mul (acc, w)) z zs

  (* ---- exact arithmetic on reals as fractions ----

     A finite real is an integer times a power of two. The logarithms below
     use this where a sum cancels, and the text code at the end of the file
     uses it for every digit it prints or reads. *)

  fun pow10 n : LargeInt.int =
    if n <= 0 then 1
    else
      let val h = pow10 (n div 2)
      in if n mod 2 = 0 then h * h else 10 * h * h end

  (* p / q rounded to the nearest integer, ties to even (p >= 0, q > 0). *)
  fun roundDiv (p : LargeInt.int, q : LargeInt.int) =
    let
      val d = LargeInt.div (p, q)
      val twice = 2 * (p - d * q)
    in
      if twice > q orelse (twice = q andalso LargeInt.mod (d, 2) = 1)
      then d + 1 else d
    end

  (* |r| as an exact fraction (numerator, denominator), r finite and nonzero.
     Very small values are first scaled up by 2^200 (exactly) so that
     `toManExp` never sees a subnormal. *)
  fun ratio r : LargeInt.int * LargeInt.int =
    let
      val x = Real.abs r
      val (x, shift) =
        if x < 1E~290 then (x * two60 * two60 * two60 * 1099511627776.0, 220)
        else (x, 0)
      val {man, exp = e} = Real.toManExp x
      val n = Real.toLargeInt IEEEReal.TO_ZERO (man * 9007199254740992.0)
      val k = e - 53 - shift
    in
      if k >= 0 then (n * pow2 k, 1) else (n, pow2 (~k))
    end

  fun bitLen (x : LargeInt.int) =
    let
      fun go (x, c) =
        if x >= 4294967296 then go (LargeInt.div (x, 4294967296), c + 32)
        else if x > 0 then go (LargeInt.div (x, 2), c + 1)
        else c
    in go (x, 0) end

  (* 2^k as a real, |k| <= 600 (exact). *)
  fun twoTo k =
    let fun go (acc, j) = if j = 0 then acc else go (acc * 2.0, j - 1)
    in if k >= 0 then go (1.0, k) else 1.0 / go (1.0, ~k) end

  (* x * 2^k in steps that neither overflow early nor round twice: x is
     already on the grid of the result. *)
  fun scale2 (x, k) =
    if k > 600 then scale2 (x * twoTo 600, k - 600)
    else if k < ~600 then scale2 (x * twoTo (~600), k + 600)
    else x * twoTo k

  (* The real nearest to p / q (p, q > 0), ties to even: the quotient is cut
     to 53 bits (fewer in the subnormal range) and rounded once. *)
  fun ratToReal (p : LargeInt.int, q : LargeInt.int) =
    let
      fun at s = if s >= 0 then (p * pow2 s, q) else (p, q * pow2 (~s))
      (* floor (log2 (p / q)) is b or b - 1. *)
      val b = bitLen p - bitLen q
      val s0 = 52 - b
      val s1 =
        let val (x, y) = at s0
        in if LargeInt.div (x, y) < 4503599627370496 then s0 + 1 else s0
        end
      val s = Int.min (s1, 1074)
      val m = roundDiv (at s)
      (* m <= 2^53: two halves that fit any int, recombined exactly. *)
      val hi = LargeInt.toInt (LargeInt.div (m, 67108864))
      val lo = LargeInt.toInt (LargeInt.mod (m, 67108864))
    in
      scale2 (Real.fromInt hi * 67108864.0 + Real.fromInt lo, ~s)
    end

  (* x (finite) as n / 2^j exactly, j >= 0. *)
  fun dyadic x : LargeInt.int * int =
    if isZero x then (0, 0)
    else
      let val (num, den) = ratio x          (* den is a power of two *)
      in (if x < 0.0 then ~num else num, bitLen den - 1) end

  (* c + a^2 + b^2 (all finite), computed exactly and rounded once. *)
  fun exactSumSq (c, a, b) =
    let
      val (nc, jc) = dyadic c
      val (na, ja) = dyadic a
      val (nb, jb) = dyadic b
      val j = Int.max (jc, 2 * Int.max (ja, jb))
      val n = nc * pow2 (j - jc) + na * na * pow2 (j - 2 * ja)
              + nb * nb * pow2 (j - 2 * jb)
    in
      if n = 0 then 0.0
      else if n < 0 then ~ (ratToReal (~n, pow2 j))
      else ratToReal (n, pow2 j)
    end

  (* ---- further powers, logarithms and reciprocal functions ---- *)

  val ln10 = Math.ln 10.0
  val ln2  = Math.ln 2.0

  (* ln (1 + x) for any x > -1 (Kahan: the rounding error of 1 + x cancels
     between the logarithm and the divisor). *)
  fun ln1p x =
    let val u = 1.0 + x
    in
      if Real.== (u, 1.0) then x
      else if u > 1E17 then Math.ln u
      else Math.ln u * (x / (u - 1.0))
    end

  (* e^x - 1 without losing a small x (Kahan: (u - 1) x / ln u, u = e^x). *)
  fun expm1r x =
    if Real.abs x >= 1.0 then Math.exp x - 1.0
    else
      let val u = Math.exp x
      in
        if Real.== (u, 1.0) then x
        else (u - 1.0) * x / Math.ln u
      end

  (* t1 + t2, where t1 and t2 are accurate to a rounding or two and `exact ()`
     is their sum without any rounding error: the plain sum unless the two
     cancel, in which case its leading digits would be rounding noise. *)
  fun cancelSum (t1 : real, t2, exact) =
    let val s = t1 + t2
    in
      if Real.abs s * 4.0 >= Real.abs t1 + Real.abs t2 then s else exact ()
    end

  (* ln |z| for |z| near 1, as ln (1 + (|z|^2 - 1)) / 2; NONE away from the
     unit circle. With m and n the larger and smaller of |a| and |b|,
     |z|^2 - 1 = (m - 1)(m + 1) + n^2, and m - 1 is exact here. `ln` itself
     rounds |z| to 1 first and returns 0 or a multiple of 1.1E-16. *)
  fun lnNearOne ((a, b) : t) =
    let
      val m = maxAbs (a, b)
      val n = Real.min (Real.abs a, Real.abs b)
    in
      if m > 0.5 andalso m < 2.0
         andalso not (Real.isNan a orelse Real.isNan b)
      then
        let
          val s = cancelSum ((m - 1.0) * (m + 1.0), n * n,
                             fn () => exactSumSq (~1.0, a, b))
        in if Real.abs s < 0.25 then SOME (0.5 * ln1p s) else NONE end
      else NONE
    end

  (* ln |z| when |z| itself overflows although both components are finite. *)
  fun lnHuge ((a, b) : t) =
    let val m = maxAbs (a, b)
    in
      if m > 1E300 andalso Real.isFinite a andalso Real.isFinite b
      then SOME (Math.ln (abs (a / two60, b / two60)) + 60.0 * ln2)
      else NONE
    end

  (* ln |z| with both refinements; used by the functions added here (`ln`
     keeps its plain formula). *)
  fun lnAbs z =
    case lnNearOne z of
        SOME l => l
      | NONE =>
          (case lnHuge z of
               SOME l => l
             | NONE => Math.ln (abs z))

  (* |z|^x e^(i x arg z). A zero angle gives a zero imaginary part directly, so
     a positive base stays on the real axis even when the modulus overflows.
     When |z| itself overflows although z is finite, the power is taken of
     |z| / 2^60 and of 2^60 separately. *)
  fun powReal (z as (a, b) : t, x) =
    if isZero x then one
    else if isZero a andalso isZero b then pow (z, (x, 0.0))
    else
      let
        val r =
          if maxAbs (a, b) > 1E300 andalso Real.isFinite a
             andalso Real.isFinite b
          then Math.pow (abs (a / two60, b / two60), x) * Math.pow (two60, x)
          else Math.pow (abs z, x)
        val th = x * arg z
      in
        (r * Math.cos th, if isZero th then th else r * Math.sin th)
      end

  (* x * y, except that an exact zero times anything but NaN is a zero (with
     the sign of the product) rather than NaN for 0 * inf. *)
  fun zeroMul (x, y) =
    if (isZero x orelse isZero y)
       andalso not (Real.isNan x orelse Real.isNan y)
    then (if Real.signBit x = Real.signBit y then 0.0 else ~0.0)
    else x * y

  (* `mul` with `zeroMul` for its four products: a real or purely imaginary
     factor that has overflowed to infinity keeps its exact zero component. *)
  fun mulZ ((a, b) : t, (c, d) : t) : t =
    (zeroMul (a, c) - zeroMul (b, d), zeroMul (a, d) + zeroMul (b, c))

  (* z^|n| for n <> 0 by binary exponentiation. The exponent is consumed
     toward zero with quot/rem, so the most negative int needs no negation;
     the first factor is taken as is rather than multiplied into 1, which
     keeps z^1 = z exact even for infinite components. *)
  fun powAbs (z : t, n) : t =
    let
      fun times (NONE, b) = b
        | times (SOME a, b) = mulZ (a, b)
      fun go (acc, b, k) =
        let
          val acc = if Int.rem (k, 2) <> 0 then SOME (times (acc, b)) else acc
          val k = Int.quot (k, 2)
        in
          if k = 0 then acc else go (acc, mulZ (b, b), k)
        end
    in
      case go (NONE, z, n) of
          NONE => one
        | SOME p => p
    end

  (* A negative power is 1 / z^|n| while z^|n| is comfortably inside the range
     of `real`; once it overflows or underflows (the true result may still be
     an ordinary number: 2^-1050 is representable, 2^1050 is not) the
     reciprocal is taken first and (1/z)^|n| computed instead. If an
     intermediate product of a finite base still overflows into inf - inf, the
     polar form supplies the infinite result with its direction. *)
  fun powInt (z as (a, b) : t, n) =
    if n = 0 then one
    else
      let
        val zeroBase = isZero a andalso isZero b
        val r =
          if n > 0 then powAbs (z, n)
          else if zeroBase then inv z
          else if not (isFinite z orelse isNaN z) then zero
          else
            let
              val p = powAbs (z, n)
              val m = maxAbs p
            in
              if isFinite p andalso m > 1E~290 andalso m < 1E290 then inv p
              else powAbs (inv z, n)
            end
      in
        if isNaN r andalso isFinite z andalso not zeroBase
        then powReal (z, Real.fromInt n)
        else r
      end

  fun log10 z =
    (case lnNearOne z of
         SOME l => l / ln10
       | NONE =>
           (case lnHuge z of
                SOME l => l / ln10
              | NONE => Math.log10 (abs z)),
     arg z / ln10)

  (* log2 |z| is the exponent itself when |z| is a power of two (no libm call,
     so exact); anything else is ln |z| / ln 2. The mantissa is not used
     otherwise: exponent + log2 (mantissa) would cancel for |z| just above 1.
     Tiny moduli are scaled up (exactly) first so that `toManExp` never sees a
     subnormal. *)
  fun log2 z =
    let
      val m = abs z
      val p =
        case lnNearOne z of
            SOME l => l / ln2
          | NONE =>
              if m > 0.0 andalso Real.isFinite m
              then
                let
                  val (m', shift) = if m < 1E~290 then (m * two60 * two60, 120)
                                    else (m, 0)
                  val {man, exp = e} = Real.toManExp m'
                in
                  if Real.== (man, 0.5) then Real.fromInt (e - 1 - shift)
                  else Math.ln m / ln2
                end
              else lnAbs z / ln2
    in (p, arg z / ln2) end

  fun logBase (b, z) = divide ((lnAbs z, arg z), (lnAbs b, arg b))

  (* ln (1 + z). |1 + z|^2 - 1 = a (2 + a) + b^2 is formed without ever adding
     1, so a small z keeps its digits; near the circle |1 + z| = 1 the two
     terms cancel and the sum is taken exactly. *)
  fun log1p ((a, b) : t) : t =
    let
      val s =
        if maxAbs (a, b) < 4.0 andalso not (Real.isNan a orelse Real.isNan b)
        then cancelSum (a * (2.0 + a), b * b,
                        fn () => exactSumSq (2.0 * a, a, b))
        else 2.0
    in
      (if s > ~0.5 andalso s < 1.0 then 0.5 * ln1p s else lnAbs (1.0 + a, b),
       Math.atan2 (b, 1.0 + a))
    end

  (* e^z - 1 = (e^a - 1) cos b - 2 sin^2 (b/2) + i e^a sin b. *)
  fun expm1 ((a, b) : t) : t =
    if isZero b then (expm1r a, b)
    else
      let val s = Math.sin (0.5 * b)
      in (expm1r a * Math.cos b - 2.0 * s * s, Math.exp a * Math.sin b) end

  (* Past |b| = 20, cos (a + bi) is e^|b| (cos a - i s sin a) / 2 and
     sin (a + bi) is e^|b| (sin a + i s cos a) / 2 to full precision (s the
     sign of b), so the reciprocals are written down directly; cos and sin
     themselves overflow from |b| = 710. *)
  fun sec ((a, b) : t) : t =
    if Real.abs b > 20.0
    then
      let val k = 2.0 * Math.exp (~ (Real.abs b))
      in (k * Math.cos a, Real.copySign (1.0, b) * k * Math.sin a) end
    else divide (one, cos (a, b))

  fun csc ((a, b) : t) : t =
    if Real.abs b > 20.0
    then
      let val k = 2.0 * Math.exp (~ (Real.abs b))
      in (k * Math.sin a, ~ (Real.copySign (1.0, b)) * k * Math.cos a) end
    else divide (one, sin (a, b))

  (* cot (a + bi) = (sin a cos a - i sinh b cosh b) / (sin^2 a + sinh^2 b).
     The quotient cos z / sin z has cosh^2 b - sinh^2 b in its real part, which
     cancels as |b| grows, so it is used only for |b| < 1/2 (where it also
     copes with a tiny z, whose squares underflow). Past |b| = 20 the
     denominator is e^(2|b|) / 4 to full precision. *)
  fun cot ((a, b) : t) : t =
    let val y = Real.abs b
    in
      if y > 20.0
      then (4.0 * Math.sin a * Math.cos a * Math.exp (~2.0 * y),
            ~ (Real.copySign (1.0, b)))
      else if y >= 0.5
      then
        let
          val sa = Math.sin a
          val sh = Math.sinh b
          val d = sa * sa + sh * sh
        in (sa * Math.cos a / d, ~ (sh * Math.cosh b) / d) end
      else divide (cos (a, b), sin (a, b))
    end

  (* The k = 0 element of `nthRoots`, with the angle arg z / n taken directly:
     a zero imaginary part of z keeps its sign (nthRoots adds 2 pi k to the
     angle first, which turns ~0.0 into 0.0). *)
  fun nthRoot (z, n) =
    if n < 1 then raise Domain
    else
      fromPolar {r = Math.pow (abs z, 1.0 / Real.fromInt n),
                 theta = arg z / Real.fromInt n}

  (* ---- text: exact decimal conversion in both directions ----

     Neither direction uses Real.fmt or Real.scan, whose output and rounding
     differ between compilers. A finite real is an integer times a power of
     two, so its decimal digits at any precision, and the real nearest to a
     given decimal, both follow from exact LargeInt arithmetic with one
     round-half-even step (`ratio`, `roundDiv` and `ratToReal` above). *)

  fun zeros n = CharVector.tabulate (Int.max (n, 0), fn _ => #"0")

  (* Round |r| to n decimals: (rounded value is nonzero, digits before the
     point, the n digits after it). *)
  fun fixDigits (r, n) =
    if isZero r then (false, "0", zeros n)
    else
      let
        val (num, den) = ratio r
        val s = LargeInt.toString (roundDiv (num * pow10 n, den))
        val s = if size s <= n then zeros (n + 1 - size s) ^ s else s
        val cut = size s - n
      in
        (CharVector.exists (fn c => c <> #"0") s,
         String.substring (s, 0, cut), String.extract (s, cut, NONE))
      end

  (* Round |r| (finite, nonzero) to n + 1 significant digits: the digit string
     d0 d1 ... dn and the decimal exponent e with |r| ~ d0.d1...dn * 10^e. *)
  fun sciDigits (r, n) =
    let
      val (num, den) = ratio r
      fun atLeast k =                       (* |r| >= 10^k *)
        if k >= 0 then num >= den * pow10 k else num * pow10 (~k) >= den
      fun down e = if atLeast e then e else down (e - 1)
      fun up e = if atLeast (e + 1) then up (e + 1) else e
      val {exp = e2, ...} = Real.toManExp (Real.abs r)
      val e = up (down ((e2 * 30103) div 100000))
      val m =
        if n - e >= 0 then roundDiv (num * pow10 (n - e), den)
        else roundDiv (num, den * pow10 (e - n))
    in
      if m = pow10 (n + 1) then (LargeInt.toString (pow10 n), e + 1)
      else (LargeInt.toString m, e)
    end

  (* The real nearest to n * 10^e10 (n >= 0), ties to even. *)
  fun decToReal (n : LargeInt.int, e10) =
    if n = 0 then 0.0
    else
      let val d = size (LargeInt.toString n)
      in
        if d + e10 > 310 then Real.posInf
        else if d + e10 < ~330 then 0.0
        else if e10 >= 0 then ratToReal (n * pow10 e10, 1)
        else ratToReal (n, pow10 (~e10))
      end

  fun expStr e = if e < 0 then "-" ^ Int.toString (~e) else Int.toString e

  fun stripZeros s =
    let
      fun go k = if k > 0 andalso String.sub (s, k - 1) = #"0" then go (k - 1)
                 else k
    in String.substring (s, 0, go (size s)) end

  fun mantissa ds =
    if size ds > 1
    then String.substring (ds, 0, 1) ^ "." ^ String.extract (ds, 1, NONE)
    else ds

  (* The fewest significant digits that read back as exactly |r|, and among
     those the digits nearest to |r|. With p digits the candidates are the
     correctly rounded m and, when m does not read back, m + 1: just above a
     power of two the reals below are twice as dense as those above, so the
     interval that reads back as |r| reaches further up than down and can
     contain m + 1 without containing m (2^-24 is 5.9604644775390625E-8; of
     the 16-digit neighbours ...062 and ...063 only the second reads back).
     m - 1 is never needed: it is further below |r| than m is. Seventeen
     digits always suffice. *)
  fun shortest r =
    let
      val x = Real.abs r
      fun reads (m, e, p) = Real.== (decToReal (m, e - (p - 1)), x)
      fun try p =
        let
          val (ds, e) = sciDigits (r, p - 1)
          val m = valOf (LargeInt.fromString ds)
        in
          if p >= 17 orelse reads (m, e, p) then (ds, e)
          else if m + 1 < pow10 p andalso reads (m + 1, e, p)
          then (LargeInt.toString (m + 1), e)
          else try (p + 1)
        end
    in try 1 end

  (* One component: (print a minus sign, text without sign). *)
  fun checkSpec (StringCvt.FIX (SOME n)) = if n < 0 then raise Size else ()
    | checkSpec (StringCvt.SCI (SOME n)) = if n < 0 then raise Size else ()
    | checkSpec (StringCvt.GEN (SOME n)) = if n < 1 then raise Size else ()
    | checkSpec _ = ()

  fun fmtReal spec r =
    if Real.isNan r then (false, "nan")
    else if not (Real.isFinite r) then (r < 0.0, "inf")
    else
      case spec of
          StringCvt.FIX opt =>
            let
              val n = getOpt (opt, 6)
              val () = if n < 0 then raise Size else ()
              val (nonzero, whole, frac) = fixDigits (r, n)
            in
              (r < 0.0 andalso nonzero,
               if n = 0 then whole else whole ^ "." ^ frac)
            end
        | StringCvt.SCI opt =>
            let
              val n = getOpt (opt, 6)
              val () = if n < 0 then raise Size else ()
            in
              if isZero r then (false, mantissa (zeros (n + 1)) ^ "E0")
              else
                let val (ds, e) = sciDigits (r, n)
                in (r < 0.0, mantissa ds ^ "E" ^ expStr e) end
            end
        | StringCvt.GEN opt =>
            let
              val n = getOpt (opt, 12)
              val () = if n < 1 then raise Size else ()
            in
              if isZero r then (false, "0")
              else
                let
                  val (ds, e) = sciDigits (r, n - 1)
                  val short = stripZeros ds
                  fun withFrac (whole, frac) =
                    if frac = "" then whole else whole ^ "." ^ frac
                in
                  (r < 0.0,
                   if e < ~4 orelse e >= n
                   then mantissa short ^ "E" ^ expStr e
                   else if e >= 0
                   then withFrac (String.substring (ds, 0, e + 1),
                                  stripZeros (String.extract (ds, e + 1, NONE)))
                   else "0." ^ zeros (~e - 1) ^ short)
                end
            end
        | StringCvt.EXACT =>
            if isZero r then (Real.signBit r, "0.0")
            else
              let val (ds, e) = shortest r
              in
                (r < 0.0,
                 "0." ^ ds ^ (if e + 1 = 0 then "" else "E" ^ expStr (e + 1)))
              end

  (* The digit count is checked before the components are looked at, so a
     bad count raises Size whatever the value (NaN and infinity included). *)
  fun fmt spec ((a, b) : t) =
    let
      val () = checkSpec spec
      val (na, sa) = fmtReal spec a
      val (nb, sb) = fmtReal spec b
    in
      (if na then "-" else "") ^ sa ^ (if nb then " - " else " + ") ^ sb ^ "i"
    end

  (* Reading. `mag` reads an unsigned real: digits with an optional fraction
     and exponent (the Basis syntax, so "1." and "1e" stop after the 1), or
     inf / infinity / nan in any letter case. *)
  val maxSig = 800

  fun scan getc strm =
    let
      fun lit (s, strm) =
        let
          fun go (k, strm) =
            if k = size s then SOME strm
            else
              case getc strm of
                  SOME (c, rest) =>
                    if Char.toLower c = String.sub (s, k) then go (k + 1, rest)
                    else NONE
                | NONE => NONE
        in go (0, strm) end

      (* Read a run of digits into (acc, nsig, adj, sticky): the number so
         far is acc * 10^adj, plus something in (0, 1) * 10^adj when `sticky`.
         nsig counts the digits of acc from its first nonzero one; past
         `maxSig` of them further digits are not accumulated, only noted (a
         digit of the integer part still scales the value by 10). Every real
         and every midpoint between two adjacent reals has fewer than 770
         significant decimal digits, so nothing beyond 800 can change the
         rounding except by being nonzero, and reading n digits costs O(n).
         `any` records whether at least one digit was read. *)
      fun digits frac (strm, st as (acc : LargeInt.int, nsig, adj : LargeInt.int,
                                    sticky), any) =
        case getc strm of
            SOME (c, rest) =>
              if Char.isDigit c
              then
                let
                  val d = ord c - 48
                  val st' =
                    if nsig >= maxSig
                    then (acc, nsig, if frac then adj else adj + 1,
                          sticky orelse d <> 0)
                    else (acc * 10 + LargeInt.fromInt d,
                          if nsig = 0 andalso d = 0 then 0 else nsig + 1,
                          if frac then adj - 1 else adj, sticky)
                in digits frac (rest, st', true) end
              else (st, any, strm)
          | NONE => (st, any, strm)

      (* An exponent. It saturates only far beyond anything a digit count
         could compensate (10^18 digits), so "0.00...01e1000001" with a
         million zeros still reads as its true value. *)
      fun expDigits (strm, acc : LargeInt.int, any) =
        case getc strm of
            SOME (c, rest) =>
              if Char.isDigit c
              then expDigits (rest,
                              if acc > 1000000000000000000 then acc
                              else acc * 10 + LargeInt.fromInt (ord c - 48),
                              true)
              else (acc, any, strm)
          | NONE => (acc, any, strm)

      fun sign strm =
        case getc strm of
            SOME (#"-", rest) => (true, rest)
          | SOME (#"~", rest) => (true, rest)
          | SOME (#"+", rest) => (false, rest)
          | _ => (false, strm)

      fun number strm =
        let
          val (whole, anyWhole, afterWhole) =
            digits false (strm, (0, 0, 0, false), false)
          val ((acc, _, adj, sticky), anyFrac, afterFrac) =
            case getc afterWhole of
                SOME (#".", rest) =>
                  let val (st, any, strm') = digits true (rest, whole, false)
                  in
                    if any then (st, true, strm')
                    else (whole, false, afterWhole)
                  end
              | _ => (whole, false, afterWhole)
        in
          if not (anyWhole orelse anyFrac) then NONE
          else
            let
              val (e, rest) =
                case getc afterFrac of
                    SOME (c, afterE) =>
                      if c = #"e" orelse c = #"E"
                      then
                        let
                          val (negative, afterSign) = sign afterE
                          val (x, any, strm') = expDigits (afterSign, 0, false)
                        in
                          if any then (if negative then ~x else x, strm')
                          else (0, afterFrac)
                        end
                      else (0, afterFrac)
                  | NONE => (0, afterFrac)
              (* Dropped nonzero digits: one more digit, a 1, stands for
                 them. The value then lies strictly between the same two
                 800-digit numbers as the true one, hence rounds alike. *)
              val (acc, adj) = if sticky then (acc * 10 + 1, adj - 1)
                               else (acc, adj)
              (* acc has at most 801 digits, so an exponent beyond +-100000
                 is already an overflow or an underflow. *)
              val e10 = LargeInt.toInt
                          (LargeInt.max (~100000, LargeInt.min (100000, e + adj)))
            in
              SOME (decToReal (acc, e10), rest)
            end
        end

      fun mag strm =
        case lit ("infinity", strm) of
            SOME rest => SOME (Real.posInf, rest)
          | NONE =>
        case lit ("inf", strm) of
            SOME rest => SOME (Real.posInf, rest)
          | NONE =>
        case lit ("nan", strm) of
            SOME rest => SOME (Real.posInf - Real.posInf, rest)
          | NONE => number strm

      fun signed (negative, x : real) = if negative then ~x else x

      fun unit strm =
        case getc strm of
            SOME (#"i", rest) => SOME rest
          | _ => NONE

      (* The imaginary part after an operator: [sign] [number] i. *)
      fun imagPart (a, minus, strm) =
        let
          val (negative, strm) = sign (StringCvt.skipWS getc strm)
          val flip = minus <> negative
          val (y, strm) =
            case mag strm of
                SOME (y, rest) => (y, rest)
              | NONE => (1.0, strm)
        in
          case unit strm of
              SOME rest => SOME ((a, signed (flip, y)) : t, rest)
            | NONE => NONE
        end

      val (negative, start) = sign (StringCvt.skipWS getc strm)
    in
      case mag start of
          NONE =>
            (case unit start of
                 SOME rest => SOME ((0.0, signed (negative, 1.0)), rest)
               | NONE => NONE)
        | SOME (x, afterFirst) =>
            let val a = signed (negative, x)
            in
              case unit afterFirst of
                  SOME rest => SOME ((0.0, a), rest)
                | NONE =>
                    let val strm = StringCvt.skipWS getc afterFirst
                    in
                      case getc strm of
                          SOME (#"+", rest) => imagPart (a, false, rest)
                        | SOME (#"-", rest) => imagPart (a, true, rest)
                        | _ => SOME ((a, 0.0), afterFirst)
                    end
            end
    end

  fun fromString s =
    let
      fun getc k =
        if k < size s then SOME (String.sub (s, k), k + 1) else NONE
    in
      case scan getc 0 of
          SOME (z, k) =>
            if StringCvt.skipWS getc k = size s then SOME z else NONE
        | NONE => NONE
    end
end
