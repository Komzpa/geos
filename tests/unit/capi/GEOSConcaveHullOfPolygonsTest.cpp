
#include <tut/tut.hpp>
// geos
#include <geos_c.h>
// std
#include <sstream>

#include "capi_test_utils.h"

namespace tut {
//
// Test Group
//

// Common data used in test cases.
struct test_capigeoshullofpolygons_data : public capitest::utility {
};

typedef test_group<test_capigeoshullofpolygons_data> group;
typedef group::object object;

group test_capigeoshullofpolygons_group("capi::GEOSConcaveHullOfPolygons");

//
// Test Cases
//


template<>
template<>
void object::test<1>()
{
    input_ = fromWKT("POLYGON EMPTY");
    geom1_ = GEOSConcaveHullOfPolygons(input_, 0.7, false, false);
    ensure(nullptr != geom1_);
    expected_ = fromWKT("POLYGON EMPTY");
    ensure_geometry_equals(geom1_, expected_);
}

template<>
template<>
void object::test<2>()
{
    input_ = fromWKT("MULTIPOLYGON(((0 0, 0 1, 1 1, 1 0, 0 0)))");
    geom1_ = GEOSConcaveHullOfPolygons(input_, 0.7, false, false);
    ensure(nullptr != geom1_);
    expected_ = fromWKT("MULTIPOLYGON(((0 0, 0 1, 1 1, 1 0, 0 0)))");
    ensure_geometry_equals(geom1_, expected_);
}

template<>
template<>
void object::test<3>()
{
    set_test_name("curved inputs");
    useContext();

    input_ = fromWKT("MULTISURFACE ("
        "CURVEPOLYGON (CIRCULARSTRING (0 0, 1 1, 2 0, 1 -1, 0 0)),"
        "CURVEPOLYGON (CIRCULARSTRING (4 0, 5 1, 6 0, 5 -1, 4 0)),"
        "CURVEPOLYGON (CIRCULARSTRING (2 2, 3 3, 4 2, 3 1, 2 2))"
    ")");
    ensure(input_ != nullptr);

    printf("%s", toWKT(input_).c_str());

    result_ = GEOSConcaveHullOfPolygons_r(ctxt_, input_, 0.7, false, false);
    ensure("curved geometry not supported", result_ == nullptr);

    useCurveConversion();

    result_ = GEOSConcaveHullOfPolygons_r(ctxt_, input_, 0.3, false, false);
    ensure(result_);

    ensure_equals(GEOSGeomTypeId_r(ctxt_, result_), GEOS_POLYGON);
}
  
template<>
template<>
void object::test<4>()
{
    input_ = fromWKT("POLYGON((0 0, 0 0, 0 0))");
    result_ = GEOSConcaveHullOfPolygons(input_, 0.7, false, false);
    ensure(GEOSisEmpty(result_));
}

template <> template <> void object::test<5>() {
    input_ = fromWKT(
        "MULTIPOLYGON (((0 0, 1 0, 2 1, 1 1, 0 0), (0 0, 1 1, 2 1, 0 0)), "
        "((8 2, 8 4, 10 4, 10 2, 8 2)), "
        "((4 9, 5 9, 5 8, 4 8, 4 9)))");
    expected_ = fromWKT(
        "MULTIPOLYGON (((0 0, 1 0, 2 1, 1 1, 0 0)), "
        "((8 2, 8 4, 10 4, 10 2, 8 2)), "
        "((4 9, 5 9, 5 8, 4 8, 4 9)))");
    for (double ratio : {0.47, 0.25, 0.0}) {
        result_ = GEOSConcaveHullOfPolygons(input_, ratio, false, false);
        ensure(result_ != nullptr);
        ensure_equals(GEOSGeomTypeId(result_), GEOS_POLYGON);
        ensure_equals(GEOSisValid(result_), 1);
        ensure_equals(GEOSCovers(result_, expected_), 1);
        GEOSGeom_destroy(result_);
        result_ = nullptr;
    }
}

template <> template <> void object::test<6>() {
  input_ = fromWKT("MULTIPOLYGON Z (((0 0 1, 1 0 1, 2 1 1, 1 1 1, 0 0 1)), "
                   "((8 2 2, 8 4 2, 10 4 2, 10 2 2, 8 2 2)), "
                   "((4 9 3, 5 9 3, 5 8 3, 4 8 3, 4 9 3)))");
  result_ = GEOSConcaveHullOfPolygons(input_, 0.25, false, false);
  ensure(result_ != nullptr);
  ensure_equals(GEOSGeomTypeId(result_), GEOS_POLYGON);
  ensure_equals(GEOSGeom_getCoordinateDimension(result_), 3);
  ensure(GEOSHasZ(result_));
  ensure(!GEOSHasM(result_));
  ensure_equals(GEOSisValid(result_), 1);
  ensure_equals(GEOSCovers(result_, input_), 1);
}

template <> template <> void object::test<7>() {
  input_ = fromWKT("MULTIPOLYGON M (((0 0 1, 1 0 1, 2 1 1, 1 1 1, 0 0 1)), "
                   "((8 2 2, 8 4 2, 10 4 2, 10 2 2, 8 2 2)), "
                   "((4 9 3, 5 9 3, 5 8 3, 4 8 3, 4 9 3)))");
  result_ = GEOSConcaveHullOfPolygons(input_, 0.25, false, false);
  ensure(result_ != nullptr);
  ensure_equals(GEOSGeomTypeId(result_), GEOS_POLYGON);
  ensure_equals(GEOSGeom_getCoordinateDimension(result_), 3);
  ensure(!GEOSHasZ(result_));
  ensure(GEOSHasM(result_));
  ensure_equals(GEOSisValid(result_), 1);
  ensure_equals(GEOSCovers(result_, input_), 1);
}

template <> template <> void object::test<8>() {
  input_ = fromWKT(
      "MULTIPOLYGON ZM (((0 0 1 1, 1 0 1 1, 2 1 1 1, 1 1 1 1, 0 0 1 1)), "
      "((8 2 2 2, 8 4 2 2, 10 4 2 2, 10 2 2 2, 8 2 2 2)), "
      "((4 9 3 3, 5 9 3 3, 5 8 3 3, 4 8 3 3, 4 9 3 3)))");
  result_ = GEOSConcaveHullOfPolygons(input_, 0.25, false, false);
  ensure(result_ != nullptr);
  ensure_equals(GEOSGeomTypeId(result_), GEOS_POLYGON);
  ensure_equals(GEOSGeom_getCoordinateDimension(result_), 4);
  ensure(GEOSHasZ(result_));
  ensure(GEOSHasM(result_));
  ensure_equals(GEOSisValid(result_), 1);
  ensure_equals(GEOSCovers(result_, input_), 1);
}

template <> template <> void object::test<9>() {
  input_ = fromWKT("GEOMETRYCOLLECTION (POLYGON ((0 0, 1 0, 1 1, 0 1, 0 0)))");
  ensure(input_ != nullptr);
  result_ = GEOSConcaveHullOfPolygons(input_, 0.25, false, false);
  ensure(result_ != nullptr);
  ensure_equals(GEOSisValid(result_), 1);
  ensure_equals(GEOSCovers(result_, input_), 1);
}

template <> template <> void object::test<10>() {
  std::ostringstream wkt;
  wkt << "MULTIPOLYGON (";
  for (int y = 0; y < 4; y++) {
    for (int x = 0; x < 4; x++) {
      if (x != 0 || y != 0)
        wkt << ", ";
      const int x0 = x * 2;
      const int y0 = y * 2;
      wkt << "((" << x0 << ' ' << y0 << ", " << x0 + 1 << ' ' << y0 << ", "
          << x0 + 1 << ' ' << y0 + 1 << ", " << x0 << ' ' << y0 + 1 << ", "
          << x0 << ' ' << y0 << "))";
    }
  }
  wkt << ')';
  const std::string inputWKT = wkt.str();
  input_ = fromWKT(inputWKT.c_str());
  ensure(input_ != nullptr);
  result_ = GEOSConcaveHullOfPolygons(input_, 0.9, false, false);
  ensure(result_ != nullptr);
  ensure_equals(GEOSGeomTypeId(result_), GEOS_POLYGON);
  ensure_equals(GEOSisValid(result_), 1);
  ensure_equals(GEOSCovers(result_, input_), 1);
}

} // namespace tut

