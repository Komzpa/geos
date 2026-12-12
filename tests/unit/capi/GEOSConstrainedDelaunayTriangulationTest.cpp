//
// Test Suite for C-API GEOSConstrainedDelaunayTriangulation

#include <tut/tut.hpp>
// geos
#include <geos_c.h>
// std

#include "capi_test_utils.h"

namespace tut {
//
// Test Group
//

// Common data used in test cases.
struct test_capiconstrainedgeosdelaunaytriangulation_data : public capitest::utility {
    test_capiconstrainedgeosdelaunaytriangulation_data() {
    }
};

typedef test_group<test_capiconstrainedgeosdelaunaytriangulation_data> group;
typedef group::object object;

group test_capiconstrainedgeosdelaunaytriangulation_group("capi::GEOSConstrainedDelaunayTriangulation");

//
// Test Cases
//

// Empty polygon
template<>
template<>
void object::test<1>
()
{
    geom1_ = fromWKT("POLYGON EMPTY");
    ensure_equals(GEOSisEmpty(geom1_), 1);

    geom2_ = GEOSConstrainedDelaunayTriangulation(geom1_);
    ensure (geom2_ != nullptr);
    ensure_equals(GEOSisEmpty(geom2_), 1);
    ensure_equals(GEOSGeomTypeId(geom2_), GEOS_GEOMETRYCOLLECTION);
}

// Single point
template<>
template<>
void object::test<2>
()
{
    geom1_ = fromWKT("POINT(0 0)");
    geom2_ = GEOSConstrainedDelaunayTriangulation(geom1_);
    ensure_equals(GEOSisEmpty(geom2_), 1);
    ensure_equals(GEOSGeomTypeId(geom2_), GEOS_GEOMETRYCOLLECTION);
}

// Polygon
template<>
template<>
void object::test<3>
()
{
    geom1_ = fromWKT("POLYGON ((10 10, 20 40, 90 90, 90 10, 10 10))");
    geom2_ = fromWKT("GEOMETRYCOLLECTION (POLYGON ((10 10, 20 40, 90 10, 10 10)), POLYGON ((90 90, 20 40, 90 10, 90 90)))");
    geom3_ = GEOSConstrainedDelaunayTriangulation(geom1_);
    ensure_geometry_equals(geom2_, geom3_);
}

// CurvePolygon
template<>
template<>
void object::test<4>()
{
    set_test_name("curved inputs");
    useContext();

    input_ = fromWKT("CURVEPOLYGON (COMPOUNDCURVE (CIRCULARSTRING (0 0, 1 1, 2 0), (2 0, 0 0)))");
    ensure(input_ != nullptr);

    result_ = GEOSConstrainedDelaunayTriangulation_r(ctxt_, input_);
    ensure("curved geometry not supported", result_ == nullptr);

    useCurveConversion();

    result_ = GEOSConstrainedDelaunayTriangulation_r(ctxt_, input_);
    ensure(result_);

    ensure_equals(GEOSGeomTypeId_r(ctxt_, result_), GEOS_GEOMETRYCOLLECTION);
}

template<>
template<>
void object::test<5>()
{
    set_test_name("POLYGON ZM input");

    input_ = fromWKT("POLYGON ZM ((0 0 4 3, 1 7 9 8, 6 2 6 2, 0 0 4 4))");
    ensure(input_);

    result_ = GEOSConstrainedDelaunayTriangulation(input_);
    ensure(result_);

    ensure(GEOSHasZ(result_));
    ensure(!GEOSHasM(result_));
}

template<>
template<>
void object::test<6>()
{
    set_test_name("interrupt constrained triangulation in ear clipper");
    useContext();

    geom1_ = fromWKT("POINT (0 0)");
    input_ = GEOSBuffer_r(ctxt_, geom1_, 1, 1024);
    ensure(input_);

    int checks = 0;
    GEOSContext_setInterruptCallback_r(ctxt_, [](void* data) {
        // Let the entry check pass so ear clipping runs before interrupting at iteration 1000.
        return static_cast<int>(++*static_cast<int*>(data) >= 2);
    }, &checks);
    result_ = GEOSConstrainedDelaunayTriangulation_r(ctxt_, input_);
    GEOSContext_setInterruptCallback_r(ctxt_, nullptr, nullptr);
    ensure("triangulation was not interrupted", result_ == nullptr);

    result_ = GEOSConstrainedDelaunayTriangulation_r(ctxt_, input_);
    ensure(result_);
}

template<>
template<>
void object::test<7>()
{
    set_test_name("interrupt constrained triangulation in hole joiner and improver");
    useContext();

    // Two holes trigger two checks in PolygonHoleJoiner before ear clipping begins.
    input_ = fromWKT(
        "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), "
        "(1 1, 2 1, 2 2, 1 2, 1 1), "
        "(4 4, 5 4, 5 5, 4 5, 4 4))");
    ensure(input_);

    int checks = 0;
    GEOSContext_setInterruptCallback_r(ctxt_, [](void* data) {
        return static_cast<int>(++*static_cast<int*>(data) >= 2);
    }, &checks);
    result_ = GEOSConstrainedDelaunayTriangulation_r(ctxt_, input_);
    GEOSContext_setInterruptCallback_r(ctxt_, nullptr, nullptr);
    ensure("hole joining was not interrupted", result_ == nullptr);
    ensure_equals(checks, 2);

    result_ = GEOSConstrainedDelaunayTriangulation_r(ctxt_, input_);
    ensure(result_);
    GEOSGeom_destroy_r(ctxt_, result_);
    result_ = nullptr;
    GEOSGeom_destroy_r(ctxt_, input_);
    input_ = nullptr;

    // A convex 600-gon takes < 1000 ear-clipper iterations (1 check), so check #2 is in TriDelaunayImprover.
    geom1_ = fromWKT("POINT (0 0)");
    input_ = GEOSBuffer_r(ctxt_, geom1_, 1, 150);
    ensure(input_);

    checks = 0;
    GEOSContext_setInterruptCallback_r(ctxt_, [](void* data) {
        return static_cast<int>(++*static_cast<int*>(data) >= 2);
    }, &checks);
    result_ = GEOSConstrainedDelaunayTriangulation_r(ctxt_, input_);
    GEOSContext_setInterruptCallback_r(ctxt_, nullptr, nullptr);
    ensure("Delaunay improvement was not interrupted", result_ == nullptr);
    ensure_equals(checks, 2);

    result_ = GEOSConstrainedDelaunayTriangulation_r(ctxt_, input_);
    ensure(result_);
}

} // namespace tut

