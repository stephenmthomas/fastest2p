#pragma once
#include <cstdint>
#include <cstring>

/** 2^p approximation.
    Max relative error 8.02e-5 over [-126, 126] (checked on every float in that range),
    continuous, monotonic non-decreasing, no division, no denormal outputs.

    Derivation
    ----------
    1. Split p = n + f, n = floor(p), f in [0,1).  Then 2^p = 2^n * 2^f.
       With q = p + 127 in [1, 253], truncation equals floor, so w = (int) q
       is n + 127 (the IEEE-754 biased exponent) and f = q - w.
       Cost of the bias: f is quantised to the ulp of q (at most 2^-16 for q >= 128),
       which adds at most ln2 * 2^-17 = 5.3e-6 relative error.

    2. Approximate 2^f on [0,1] with a cubic P(f) = c0 + c1 f + c2 f^2 + c3 f^3 chosen to
       minimise max |P(f)/2^f - 1| subject to P(1) = 2 P(0).
       That constraint is exactly what makes 2^n * P(1) == 2^(n+1) * P(0), so the result
       has no jump at integer p.  Note that it does not force P(0) = 1; requiring that too
       raises the best cubic error from 7.48e-5 to 1.03e-4, which would break the 1e-4 limit.
       Relative error is linear in the coefficients, so this is a linear program
       (see gen_coeffs.py, run `python3 gen_coeffs.py 3`).
       P'(f) >= 0.6958 > 0 on [0,1], so each piece is increasing; with the continuity
       constraint the whole function is monotonic.

    3. Multiply P(f) by 2^(w-127) by adding (w-127) to its exponent field: an integer add.

    4. Since c0 < 1, P(f) < 1 for f < f* = 1.075e-4.  At w = 1 (p near -126) that would
       produce a denormal (flushed to 0 under fast-math).  The lower clamp is therefore
       -126 + f*, so the smallest output is exactly FLT_MIN; the error on the
       clamped sliver [-126, -125.999886] is at most 1 - c0 = 7.5e-5.

    Error budget: 7.48e-5 (polynomial) + 5.3e-6 (quantisation of q) + rounding
                  = 8.02e-5 measured.
    Degree 4 (gen_coeffs.py 4) gives ~8.7e-6 total for one more multiply-add. */
    
    
    
    
inline float fastExp2Poly (float p)
{
    p = p < -125.999886f ? -125.999886f : (p > 126.0f ? 126.0f : p);

    const float q = p + 127.0f;                            // [1, 253]
    const int   w = (int) q;                               // floor(q) = biased exponent
    const float f = q - (float) w;                         // [0, 1)

    constexpr float c0 = 0.999925196f;
    constexpr float c1 = 0.695833504f;
    constexpr float c2 = 0.22606726f;
    constexpr float c3 = 0.078024447f;
    const float f2 = f * f;                                // Estrin: dependency depth 4 vs 6
    const float m  = (c0 + c1 * f) + f2 * (c2 + c3 * f);   // ~2^f, in [c0, 2 c0]

    uint32_t i;                                            // m * 2^(w-127)
    std::memcpy (&i, &m, 4);
    i += (uint32_t) (w - 127) << 23;
    float r;
    std::memcpy (&r, &i, 4);
    return r;
}

/** 2^p approximation, quartic variant with exact integer powers.
    Max relative error ~9e-6 over [-126, 126], continuous, monotonic non-decreasing,
    no division, no denormal outputs.

    Same steps 1 and 3 as fastExp2Poly. The difference is in step 2: here P is a quartic
    with both P(0) = 1 and P(1) = 2 imposed (`python3 gen_coeffs.py 4 --exact`).
      - Integer p: q is an exact integer, f = 0, m = 1 exactly, so the result is exactly 2^p.
      - Continuity: P(1) = 2 P(0), as before.
      - P(0) = 1 and P'(f) >= 0.6930 > 0 give P(f) >= 1 on [0,1], so p = -126 yields
        exactly FLT_MIN and the special lower clamp of the cubic is not needed.
    Error budget: 3.35e-6 (polynomial) + 5.3e-6 (quantisation of q) + rounding. */
inline float fastExp2Poly4 (float p)
{
    p = p < -126.0f ? -126.0f : (p > 126.0f ? 126.0f : p);

    const float q = p + 127.0f;                            // [1, 253]
    const int   w = (int) q;                               // floor(q) = biased exponent
    const float f = q - (float) w;                         // [0, 1)

    constexpr float c1 = 0.693032205f;                     // c0 = 1
    constexpr float c2 = 0.241379663f;
    constexpr float c3 = 0.0520322807f;
    constexpr float c4 = 0.013555848f;
    const float f2 = f * f;                                // Estrin: dependency depth 4 vs 8
    const float m  = (1.0f + c1 * f) + f2 * ((c2 + c3 * f) + c4 * f2); // ~2^f, in [1, 2]

    uint32_t i;                                            // m * 2^(w-127)
    std::memcpy (&i, &m, 4);
    i += (uint32_t) (w - 127) << 23;
    float r;
    std::memcpy (&r, &i, 4);
    return r;
}
