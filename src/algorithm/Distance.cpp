/**********************************************************************
 *
 * GEOS - Geometry Engine Open Source
 * http://geos.osgeo.org
 *
 * Copyright (C) 2018 Paul Ramsey <pramsey@cleverlephant.ca>
 *
 * This is free software; you can redistribute and/or modify it under
 * the terms of the GNU Lesser General Public Licence as published
 * by the Free Software Foundation.
 * See the COPYING file for more information.
 *
 **********************************************************************
 *
 * Last port: algorithm/Distance.java @ 2017-09-04
 *
 **********************************************************************/

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

#include <geos/algorithm/Distance.h>
#include <geos/geom/Envelope.h>
#include <geos/util/IllegalArgumentException.h>

namespace {

using geos::geom::CoordinateXY;

inline void
twoSum(double a, double b, double& s, double& e)
{
    double x = a + b;
    double bv = x - a;
    double av = x - bv;
    s = x;
    e = (a - av) + (b - bv);
}

// Exact difference a - b = (s + e) * 2^shift for all finite binary64 doubles (shift in {0, 1}).
inline void
twoDiffScaled(double a, double b, double& s, double& e, int& shift)
{
    if (std::fabs(a) > 0x1p1021 || std::fabs(b) > 0x1p1021) {
        if (std::fabs(a) > 0x1p900 && std::fabs(b) > 0x1p900) {
            a *= 0.5;
            b *= 0.5;
            shift = 1;
            twoSum(a, -b, s, e);
            return;
        }
        shift = 0;
        if (std::fabs(a) >= std::fabs(b)) {
            s = a;
            e = -b;
        } else {
            s = -b;
            e = a;
        }
        return;
    }
    shift = 0;
    twoSum(a, -b, s, e);
}

int
growExpansion(double* e, int elen, double b)
{
    double q = b;
    int hidx = 0;
    for (int i = 0; i < elen; i++) {
        double sum, hh;
        twoSum(q, e[i], sum, hh);
        q = sum;
        if (hh != 0.0) {
            e[hidx++] = hh;
        }
    }
    if (q != 0.0 || hidx == 0) {
        e[hidx++] = q;
    }
    return hidx;
}

int
compressExpansion(double* e, int elen)
{
    double h[32];
    double Q = e[elen - 1];
    int bottom = elen - 1;
    int top = 0;

    for (int i = elen - 2; i >= 0; i--) {
        double q, hh;
        twoSum(Q, e[i], q, hh);
        if (hh != 0.0) {
            h[bottom--] = q;
            Q = hh;
        } else {
            Q = q;
        }
    }
    h[bottom] = Q;

    Q = h[bottom];
    for (int i = bottom + 1; i < elen; i++) {
        double q, hh;
        twoSum(h[i], Q, q, hh);
        if (hh != 0.0) {
            e[top++] = hh;
        }
        Q = q;
    }
    if (Q != 0.0 || top == 0) {
        e[top++] = Q;
    }
    return top;
}

struct ExpTerm {
    double m;
    int e;
};

inline void
pushExactProd(ExpTerm* terms, int& n, double x, double y, int baseExp)
{
    if (x == 0.0 || y == 0.0) {
        return;
    }
    int ex, ey, ep;
    double mx = std::frexp(x, &ex);
    double my = std::frexp(y, &ey);
    double p = mx * my;
    double err = std::fma(mx, my, -p);
    terms[n++] = {std::frexp(p, &ep), ex + ey + baseExp + ep};
    if (err != 0.0) {
        int ee;
        terms[n++] = {std::frexp(err, &ee), ex + ey + baseExp + ee};
    }
}

// Evaluate exact bilinear form:
//   F = (a1 - a0)*(b1 - b0) + signCD * (c1 - c0)*(d1 - d0)
// returned as normalized valOut * 2^expOut (|valOut| in [0.5, 1) or exact 0.0).
// Exponent-windowed Shewchuk expansion avoids subnormal/overflow loss for all
// finite binary64 inputs, including >106-bit cancellation and lo*lo products.
void
bilinearExact(double a1, double a0,
              double b1, double b0,
              double c1, double c0,
              double d1, double d0,
              double signCD,
              double& valOut, int& expOut)
{
    if (!std::isfinite(a1) || !std::isfinite(a0) ||
        !std::isfinite(b1) || !std::isfinite(b0) ||
        !std::isfinite(c1) || !std::isfinite(c0) ||
        !std::isfinite(d1) || !std::isfinite(d0))
    {
        valOut = std::numeric_limits<double>::quiet_NaN();
        expOut = 0;
        return;
    }

    double ah, al, bh, bl, ch, cl, dh, dl;
    int sa, sb, sc, sd;
    twoDiffScaled(a1, a0, ah, al, sa);
    twoDiffScaled(b1, b0, bh, bl, sb);
    twoDiffScaled(c1, c0, ch, cl, sc);
    twoDiffScaled(d1, d0, dh, dl, sd);
    ch *= signCD;
    cl *= signCD;

    ExpTerm terms[16];
    int n = 0;
    int sab = sa + sb;
    int scd = sc + sd;
    pushExactProd(terms, n, ah, bh, sab);
    pushExactProd(terms, n, ah, bl, sab);
    pushExactProd(terms, n, al, bh, sab);
    pushExactProd(terms, n, al, bl, sab);
    pushExactProd(terms, n, ch, dh, scd);
    pushExactProd(terms, n, ch, dl, scd);
    pushExactProd(terms, n, cl, dh, scd);
    pushExactProd(terms, n, cl, dl, scd);

    while (n > 0) {
        int topExp = terms[0].e;
        for (int i = 1; i < n; i++) {
            if (terms[i].e > topExp) {
                topExp = terms[i].e;
            }
        }

        double expBuf[32];
        int elen = 0;
        int rem = 0;
        for (int i = 0; i < n; i++) {
            int de = terms[i].e - topExp;
            if (de >= -900) {
                elen = growExpansion(expBuf, elen, std::ldexp(terms[i].m, de));
            } else {
                terms[rem++] = terms[i];
            }
        }

        elen = compressExpansion(expBuf, elen);
        if (elen == 0 || expBuf[elen - 1] == 0.0) {
            n = rem;
            continue;
        }

        int leadExp;
        std::frexp(expBuf[elen - 1], &leadExp);
        if (rem == 0 || leadExp > -830) {
            double sum = 0.0;
            int sumExp;
            for (int i = 0; i < elen; i++) {
                sum += expBuf[i];
            }
            valOut = std::frexp(sum, &sumExp);
            expOut = topExp + sumExp;
            return;
        }

        for (int i = 0; i < elen; i++) {
            if (expBuf[i] != 0.0) {
                int te;
                terms[rem++] = {std::frexp(expBuf[i], &te), topExp + te};
            }
        }
        n = rem;
    }

    valOut = 0.0;
    expOut = 0;
}

// Exact sign of (b - a) x (c - a) = (bx - ax)(cy - ay) - (by - ay)(cx - ax).
// Semi-static filter: with u = DBL_EPSILON / 2, |det_fp - det_exact| <= 4.01*u*detsum + 4*DBL_MIN.
int
crossSignExact(const CoordinateXY& a, const CoordinateXY& b, const CoordinateXY& c)
{
    double ax = b.x - a.x;
    double by = c.y - a.y;
    double ay = b.y - a.y;
    double bx = c.x - a.x;
    constexpr double kMaxFastCoord = 1e150;
    if (std::fabs(ax) < kMaxFastCoord && std::fabs(by) < kMaxFastCoord &&
        std::fabs(ay) < kMaxFastCoord && std::fabs(bx) < kMaxFastCoord)
    {
        double detleft = ax * by;
        double detright = ay * bx;
        double det = detleft - detright;
        double err = (4.0 * std::numeric_limits<double>::epsilon()) *
                         (std::fabs(detleft) + std::fabs(detright)) +
                     4.0 * std::numeric_limits<double>::min();
        if (std::isfinite(det) && std::isfinite(err) && std::fabs(det) > err) {
            return (det > 0.0) - (det < 0.0);
        }
    }
    double val;
    int exp;
    bilinearExact(b.x, a.x, c.y, a.y, b.y, a.y, c.x, a.x, -1.0, val, exp);
    return (val > 0.0) - (val < 0.0);
}

// Unsigned perpendicular distance from p to the infinite line AB, canonicalized
// on endpoint order with fast double path and exact FMA-Shewchuk fallback.
double
perpendicularDistance(const CoordinateXY& p,
                      const CoordinateXY& A,
                      const CoordinateXY& B)
{
    if (A == B) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const CoordinateXY* pA = &A;
    const CoordinateXY* pB = &B;
    if (pA->x > pB->x || (pA->x == pB->x && pA->y > pB->y)) {
        std::swap(pA, pB);
    }
    if (pA->x == pB->x) {
        return std::fabs(p.x - pA->x);
    }
    if (pA->y == pB->y) {
        return std::fabs(p.y - pA->y);
    }

    double dx = pB->x - pA->x;
    double dy = pB->y - pA->y;
    double ay = pA->y - p.y;
    double ax = pA->x - p.x;
    constexpr double kMaxFastCoord = 1e150;
    if (std::fabs(dx) < kMaxFastCoord && std::fabs(dy) < kMaxFastCoord &&
        std::fabs(ax) < kMaxFastCoord && std::fabs(ay) < kMaxFastCoord)
    {
        double detleft = ay * dx;
        double detright = ax * dy;
        double det = detleft - detright;
        double detsum = std::fabs(detleft) + std::fabs(detright);
        double len2 = dx * dx + dy * dy;

        if (std::isfinite(det) && std::isfinite(len2) && len2 >= 0x1p-900 &&
            std::fabs(det) >= 0x1p-900 && std::fabs(det) > detsum * 0.05)
        {
            double sNum = std::fma(ay, dx, -detright) + std::fma(-ax, dy, detright);
            return std::fabs(sNum / len2) * std::sqrt(len2);
        }
    }

    double detVal;
    int detExp;
    bilinearExact(pA->y, p.y, pB->x, pA->x, pA->x, p.x, pB->y, pA->y, -1.0, detVal, detExp);
    if (detVal == 0.0 || !std::isfinite(detVal)) {
        return std::fabs(detVal);
    }

    double dxh, dxl, dyh, dyl;
    int sx, sy;
    twoDiffScaled(pB->x, pA->x, dxh, dxl, sx);
    twoDiffScaled(pB->y, pA->y, dyh, dyl, sy);
    int ex = (dxh != 0.0) ? (std::ilogb(dxh) + sx) : std::numeric_limits<int>::min();
    int ey = (dyh != 0.0) ? (std::ilogb(dyh) + sy) : std::numeric_limits<int>::min();
    int maxExp = std::max(ex, ey);
    double nx = std::ldexp(dxh, sx - maxExp) + std::ldexp(dxl, sx - maxExp);
    double ny = std::ldexp(dyh, sy - maxExp) + std::ldexp(dyl, sy - maxExp);
    double lenM = std::hypot(nx, ny);
    return std::ldexp(std::fabs(detVal) / lenM, detExp - maxExp);
}

} // anonymous namespace

namespace geos {
namespace algorithm { // geos.algorithm

/*public static*/
double
Distance::pointToSegment(const geom::CoordinateXY& p,
                         const geom::CoordinateXY& A,
                         const geom::CoordinateXY& B)
{
    /* if start==end, then use pt distance */
    if(A == B) {
        return p.distance(A);
    }
    if(p.equals2D(A) || p.equals2D(B)) {
        return 0.0;
    }
    if(std::isnan(p.x) || std::isnan(p.y) ||
       std::isnan(A.x) || std::isnan(A.y) ||
       std::isnan(B.x) || std::isnan(B.y)) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    double dx = B.x - A.x;
    double dy = B.y - A.y;
    double px = p.x - A.x;
    double py = p.y - A.y;
    constexpr double kMaxFastCoord = 1e150;

    if (std::fabs(dx) < kMaxFastCoord && std::fabs(dy) < kMaxFastCoord &&
        std::fabs(px) < kMaxFastCoord && std::fabs(py) < kMaxFastCoord)
    {
        double L2 = dx * dx + dy * dy;
        double dot = px * dx + py * dy;
        double dotErr = 1e-12 * (std::fabs(px * dx) + std::fabs(py * dy) + L2) +
                        8.0 * std::numeric_limits<double>::min();

        if (std::isfinite(L2) && L2 >= 0x1p-900 && std::isfinite(dot) && std::isfinite(dotErr))
        {
            if (dot < -dotErr) {
                return p.distance(A);
            }
            if (dot > L2 + dotErr) {
                return p.distance(B);
            }
            if (dot > dotErr && dot < L2 - dotErr) {
                return perpendicularDistance(p, A, B);
            }
        }
    }

    // Near endpoint projection (r near 0 or 1) or extreme scale: decide r <= 0 / r >= 1
    // via exact FMA-Shewchuk bilinear dot products without forming L2.
    double va, vb;
    int ea, eb;
    bilinearExact(p.x, A.x, B.x, A.x, p.y, A.y, B.y, A.y, 1.0, va, ea);
    if (std::isfinite(va) && va <= 0.0) {
        return p.distance(A);
    }
    bilinearExact(p.x, B.x, B.x, A.x, p.y, B.y, B.y, A.y, 1.0, vb, eb);
    if (std::isfinite(vb) && vb >= 0.0) {
        return p.distance(B);
    }

    return perpendicularDistance(p, A, B);
}

/*public static*/
double
Distance::pointToLinePerpendicular(const geom::CoordinateXY& p,
                                   const geom::CoordinateXY& A, const geom::CoordinateXY& B)
{
    /*
        use comp.graphics.algorithms method

        (2)
                (Ay-Cy)(Bx-Ax)-(Ax-Cx)(By-Ay)
            s = -----------------------------
                                 L^2

            Then the distance from C to P = |s|*L.
    */

    double s = ((A.y - p.y) * (B.x - A.x) - (A.x - p.x) * (B.y - A.y))
               /
               ((B.x - A.x) * (B.x - A.x) + (B.y - A.y) * (B.y - A.y));
    return std::fabs(s) * std::sqrt(((B.x - A.x) * (B.x - A.x) + (B.y - A.y) * (B.y - A.y)));
}

/*public static*/
double
Distance::segmentToSegment(const geom::CoordinateXY& A,
                           const geom::CoordinateXY& B, const geom::CoordinateXY& C,
                           const geom::CoordinateXY& D)
{
    /* Check for zero-length segments */
    if(A == B) {
        return pointToSegment(A, C, D);
    }
    if(C == D) {
        return pointToSegment(D, A, B);
    }

    /* AB and CD are line segments */
    /*
        From comp.graphics.algo

        Solving the above for r and s yields

            (Ay-Cy)(Dx-Cx)-(Ax-Cx)(Dy-Cy)
        r = ----------------------------- (eqn 1)
            (Bx-Ax)(Dy-Cy)-(By-Ay)(Dx-Cx)

            (Ay-Cy)(Bx-Ax)-(Ax-Cx)(By-Ay)
        s = ----------------------------- (eqn 2)
            (Bx-Ax)(Dy-Cy)-(By-Ay)(Dx-Cx)

        Let P be the position vector of the intersection point, then

            P=A+r(B-A) or
            Px=Ax+r(Bx-Ax)
            Py=Ay+r(By-Ay)

        By examining the values of r & s, you can also determine some other
        limiting conditions:

        If 0<=r<=1 & 0<=s<=1, intersection exists;
        If r<0 or r>1 or s<0 or s>1, line segments do not intersect;
        If the denominator in eqn 1 is zero, AB & CD are parallel;
        If the numerator in eqn 1 is also zero, AB & CD are collinear.
    */

    bool noIntersection = false;

    if (!geom::Envelope::intersects(A, B, C, D)) {
        noIntersection = true;
    } else if (std::isfinite(A.x) && std::isfinite(A.y) &&
               std::isfinite(B.x) && std::isfinite(B.y) &&
               std::isfinite(C.x) && std::isfinite(C.y) &&
               std::isfinite(D.x) && std::isfinite(D.y)) {
        int Pq1 = crossSignExact(A, B, C);
        int Pq2 = crossSignExact(A, B, D);
        if ((Pq1 > 0 && Pq2 > 0) || (Pq1 < 0 && Pq2 < 0)) {
            noIntersection = true;
        } else {
            int Qp1 = crossSignExact(C, D, A);
            int Qp2 = crossSignExact(C, D, B);
            if ((Qp1 > 0 && Qp2 > 0) || (Qp1 < 0 && Qp2 < 0)) {
                noIntersection = true;
            }
        }
    } else {
        noIntersection = true;
    }

    if (noIntersection) {
        /* no intersection */
        return std::min(pointToSegment(A, C, D),
                        std::min(pointToSegment(B, C, D),
                                 std::min(pointToSegment(C, A, B), pointToSegment(D, A, B))));
    }

    return 0.0; /* intersection exists */
}

/*public static*/
double
Distance::pointToSegmentString(const geom::CoordinateXY& p,
                               const geom::CoordinateSequence* seq)
{
    if(seq->isEmpty()) {
        throw util::IllegalArgumentException(
            "Line array must contain at least one vertex");
    }

    /* this handles the case of length = 1 */
    double minDistance = p.distance(seq->getAt(0));
    for(std::size_t i = 0; i < seq->size() - 1; i++) {
        const geom::Coordinate& si = seq->getAt(i);
        const geom::Coordinate& si1 = seq->getAt(i + 1);
        double dist = pointToSegment(p, si, si1);

        if(dist < minDistance) {
            minDistance = dist;
        }
    }

    return minDistance;
}


/*public static*/
double
Distance::pointToLinePerpendicularSigned(
    const geom::CoordinateXY& p,
    const geom::CoordinateXY& A,
    const geom::CoordinateXY& B)
{
    // use comp.graphics.algorithms Frequently Asked Questions method
    /*
     * (2) s = (Ay-Cy)(Bx-Ax)-(Ax-Cx)(By-Ay)
     *         -----------------------------
     *                    L^2
     *
     * Then the distance from C to P = |s|*L.
     */
    double len2 = (B.x - A.x) * (B.x - A.x) + (B.y - A.y) * (B.y - A.y);
    double s = ((A.y - p.y) * (B.x - A.x) - (A.x - p.x) * (B.y - A.y))
        / len2;

    return s * std::sqrt(len2);
}


} // namespace geos.algorithm
} //namespace geos

