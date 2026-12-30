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
end
