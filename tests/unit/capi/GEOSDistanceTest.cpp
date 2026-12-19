//
// Test Suite for C-API GEOSDistance

#include <tut/tut.hpp>
// geos
#include <geos_c.h>
#include <geos/constants.h>
// std
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#if !defined(MISSING_FENV)
#define HAVE_FENV
#include <fenv.h>
#endif
#include <cmath>

#include "capi_test_utils.h"

namespace tut {
//
// Test Group
//

// Common data used in test cases.
struct test_capigeosdistance_data : public capitest::utility {
    test_capigeosdistance_data() {};

    GEOSGeometry*
    random_polygon(double x, double y, double r, std::size_t num_points)
    {
        std::vector<double> angle(num_points);
        std::vector<double> radius(num_points);


        for(std::size_t i = 0; i < num_points; i++) {
            angle[i] = 2 * geos::MATH_PI * std::rand() / RAND_MAX;
            radius[i] = r * std::rand() / RAND_MAX;
        }

        std::sort(angle.begin(), angle.end());

        GEOSCoordSequence* seq_1 = GEOSCoordSeq_create(static_cast<unsigned int>(num_points), 2);
        for(unsigned int i = 0; i < num_points; i++) {
            auto idx = i == (num_points - 1) ? 0 : i;

            GEOSCoordSeq_setX(seq_1, i, x + radius[idx] * cos(angle[idx]));
            GEOSCoordSeq_setY(seq_1, i, y + radius[idx] * sin(angle[idx]));
        }

        return GEOSGeom_createPolygon(GEOSGeom_createLinearRing(seq_1), nullptr, 0);
    }

};

typedef test_group<test_capigeosdistance_data> group;
typedef group::object object;

group test_capigeosdistance_group("capi::GEOSDistance");

//
// Test Cases
//

/// See http://trac.osgeo.org/geos/ticket/377
template<>
template<>
void object::test<1>
()
{
    geom1_ = fromWKT("POINT(10 10)");
    geom2_ = fromWKT("POINT(3 6)");

    double dist;
    int ret = GEOSDistance(geom1_, geom2_, &dist);

    ensure_equals(ret, 1);
    ensure_distance(dist, 8.06225774829855, 1e-12);
}

/* Generate two complex polygons and verify that GEOSDistance and GEOSDistanceIndexed
 * return identical results.
 */
template<>
template<>
void object::test<2>
()
{
    std::srand(12345);

    geom1_ = random_polygon(-3, -8, 7, 1000);
    geom2_ = random_polygon(14, 22, 6, 500);

    double d_raw, d_indexed;
    ensure(GEOSDistance(geom1_, geom2_, &d_raw) != 0);
    ensure(GEOSDistanceIndexed(geom1_, geom2_, &d_indexed) != 0);

    ensure_equals(d_indexed, d_raw);
}

// https://github.com/libgeos/geos/issues/295
template<>
template<>
void object::test<3>
()
{
    geom1_ = fromWKT("MultiPolygon Z (EMPTY,((-0.14000000000000001 44.89999999999999858 0, -0.14699999999999999 44.90400000000000347 0, -0.14729999999999999 44.90500000000000114 0, -0.14000000000000001 44.89999999999999858 0)))");
    geom2_ = fromWKT("POLYGON ((0 0, 1 0, 1 1, 0 0))");

    double d;
    int status = GEOSDistance(geom1_, geom2_, &d);

    ensure_equals(status, 1);
}

// point distance does not raise floating point exception
template<>
template<>
void object::test<4>
()
{
    geom1_ = fromWKT("POINT (0 0)");
    geom2_ = fromWKT("POINT (1 1)");

#ifdef HAVE_FENV
    // clear all floating point exceptions
    feclearexcept (FE_ALL_EXCEPT);
#endif

    double d;
    int status = GEOSDistance(geom1_, geom2_, &d);

    ensure_equals(status, 1);
    ensure_equals(d, std::sqrt(2));

#ifdef FE_OVERFLOW
    // check for floating point overflow exceptions
    int raised = fetestexcept(FE_OVERFLOW);
    ensure_equals(raised & FE_OVERFLOW, 0);
#endif
}

// same distance between boundables should not raise floating point exception
template<>
template<>
void object::test<5>
()
{
    geom1_ = fromWKT("LINESTRING (0 0, 1 1)");
    geom2_ = fromWKT("LINESTRING (2 1, 1 2)");

#ifdef HAVE_FENV
    // clear all floating point exceptions
    feclearexcept (FE_ALL_EXCEPT);
#endif

    double d;
    int status = GEOSDistance(geom1_, geom2_, &d);

    ensure_equals(status, 1);
    // ensure_equals(d, std::sqrt(2));

#ifdef FE_OVERFLOW
    // check for floating point overflow exceptions
    int raised = fetestexcept(FE_OVERFLOW);
    ensure_equals(raised & FE_OVERFLOW, 0);
#endif
}

template<>
template<>
void object::test<6>()
{
    set_test_name("curved inputs");

    geom1_ = fromWKT("CIRCULARSTRING (0 0, 1 1, 2 0)");
    geom2_ = fromWKT("LINESTRING (1 2, 2 2)");

    double dist;
    int ret = GEOSDistance(geom1_, geom2_, &dist);
    ensure_equals(ret, 1);;

    ensure_equals(dist, 1.0);
}

template<>
template<>
void object::test<7>()
{
    set_test_name("distance calculated in 2D only");

    geom1_ = fromWKT("POINT ZM (0 0 1 2)");
    geom2_ = fromWKT("POINT ZM (3 4 7 9)");

    ensure(geom1_);
    ensure(geom2_);

    double dist;
    ensure_equals(GEOSDistance(geom1_, geom2_, &dist), 1);
    ensure_equals(dist, 5.0);
}

// Endpoint-order symmetry and exact FMA-Shewchuk perpendicular distance on sub-ULP off-line inputs
// (GH-968, PostGIS #5563, TestOverlayPLPrec)
template<>
template<>
void object::test<8>()
{
    set_test_name("near-collinear point/segment and segment/segment distance symmetry");

    auto checkSymDist = [&](const char* wktA1, const char* wktA2, const char* wktB, double expected) {
        GEOSGeometry* a1 = fromWKT(wktA1);
        GEOSGeometry* a2 = fromWKT(wktA2);
        GEOSGeometry* b = fromWKT(wktB);
        double d1 = -1.0, d2 = -1.0;
        ensure_equals(GEOSDistance(a1, b, &d1), 1);
        ensure_equals(GEOSDistance(a2, b, &d2), 1);
        ensure_equals(d1, d2);
        ensure(d1 > 0.0);
        ensure_distance(d1, expected, expected * 1e-12);
        GEOSGeom_destroy(a1);
        GEOSGeom_destroy(a2);
        GEOSGeom_destroy(b);
    };

    auto checkExactCoordsSym = [&](double ax, double ay, double bx, double by,
                                   double cx, double cy, double expected) {
        GEOSCoordSequence* sa1 = GEOSCoordSeq_create(2, 2);
        GEOSCoordSequence* sa2 = GEOSCoordSeq_create(2, 2);
        GEOSCoordSequence* sc = GEOSCoordSeq_create(1, 2);
        GEOSCoordSeq_setXY(sa1, 0, ax, ay);
        GEOSCoordSeq_setXY(sa1, 1, bx, by);
        GEOSCoordSeq_setXY(sa2, 0, bx, by);
        GEOSCoordSeq_setXY(sa2, 1, ax, ay);
        GEOSCoordSeq_setXY(sc, 0, cx, cy);
        GEOSGeometry* g1 = GEOSGeom_createLineString(sa1);
        GEOSGeometry* g2 = GEOSGeom_createLineString(sa2);
        GEOSGeometry* gp = GEOSGeom_createPoint(sc);
        double d1 = -1.0, d2 = -1.0;
        ensure_equals(GEOSDistance(g1, gp, &d1), 1);
        ensure_equals(GEOSDistance(g2, gp, &d2), 1);
        ensure_equals(d1, d2);
        ensure(d1 > 0.0);
        ensure_distance(d1, expected, expected * 1e-12);
        GEOSGeom_destroy(g1);
        GEOSGeom_destroy(g2);
        GEOSGeom_destroy(gp);
    };

    // PostGIS #5563: (0.2, 0.9) is 2.482534153247273e-17 off (2 0, 0 1)
    checkSymDist("LINESTRING (2 0, 0 1)", "LINESTRING (0 1, 2 0)",
                 "POINT (0.2 0.9)", 2.482534153247273e-17);
    // GEOS #968: (0.9, 0.2) is 2.482534153247273e-17 off (1 0, 0 2)
    checkSymDist("LINESTRING (1 0, 0 2)", "LINESTRING (0 2, 1 0)",
                 "POINT (0.9 0.2)", 2.482534153247273e-17);
    // Segment-to-segment touching at sub-ULP offset
    checkSymDist("LINESTRING (2 0, 0 1)", "LINESTRING (0 1, 2 0)",
                 "LINESTRING (0.2 0.9, 0.2 2)", 2.482534153247273e-17);
    // Large-coordinate cancellation (TestOverlayPLPrec)
    checkSymDist("LINESTRING (-123456789 -40, 381039468754763 123456789)",
                 "LINESTRING (381039468754763 123456789, -123456789 -40)",
                 "POINT (0 0)", 2.6243991974585954e-15);

    // >106-bit cancellation (fails 2x and loses symmetry under 106-bit DD)
    checkExactCoordsSym(0x1p-120, 0x1p-120, 2.0, 2.0 + 0x1p-51,
                        1.0, 1.0 + 0x1p-52, 5.9060314094446505e-53);
    // 400-bit exponent gap (rounds off to 0.0 under 106-bit DD)
    checkExactCoordsSym(1.0, 1.0, -0x1p-400, -0x1p-400,
                        0x1p-400, 3.0 * 0x1p-400, 5.4766720075163e-121);
    // Extreme scales
    checkExactCoordsSym(0.0, 0.0, 1e200, 1e200, 1e200, 0.0, 1e200 / std::sqrt(2.0));
    checkExactCoordsSym(0.0, 0.0, 1e-200, 1e-200, 1e-200, 0.0, 1e-200 / std::sqrt(2.0));

    // Truly collinear diagonal must remain exact 0.0
    geom1_ = fromWKT("LINESTRING (7 7, 1000000 1000000)");
    geom2_ = fromWKT("POINT (999999.9999999997 999999.9999999997)");
    double d0 = -1.0;
    ensure_equals(GEOSDistance(geom1_, geom2_, &d0), 1);
    ensure_equals(d0, 0.0);
}

} // namespace tut

