//
// Test Suite for geos::algorithm::hull::ConcaveHull

#include <tut/tut.hpp>
// geos
#include <geos/algorithm/hull/ConcaveHullOfPolygons.h>
#include <geos/geom/Coordinate.h>
#include <geos/geom/CoordinateSequence.h>
#include <geos/geom/Geometry.h>
#include <geos/geom/GeometryFactory.h>
#include <geos/geom/LinearRing.h>
#include <geos/geom/Polygon.h>
#include <geos/io/WKTReader.h>
#include <geos/io/WKTWriter.h>
#include <geos/constants.h>
#include <utility.h>
// std
#include <string>
#include <memory>

using geos::algorithm::hull::ConcaveHullOfPolygons;
using geos::io::WKTReader;
using geos::io::WKTWriter;
using geos::geom::Geometry;

namespace tut {

//
// Test Group
//
struct test_concavehullofpolygons_data {
    WKTReader reader_;
    test_concavehullofpolygons_data() {};

    void
    checkHull(const std::string& wkt, double maxLen, const std::string& wktExpected)
    {
        std::unique_ptr<Geometry> geom = reader_.read(wkt);
        std::unique_ptr<Geometry> actual = ConcaveHullOfPolygons::concaveHullByLength(geom.get(), maxLen);
        std::unique_ptr<Geometry> expected = reader_.read(wktExpected);
        ensure_equals_geometry(expected.get(), actual.get());
    }

    void
    checkHullByLenRatio(const std::string& wkt, double lenRatio, const std::string& wktExpected)
    {
        std::unique_ptr<Geometry> geom = reader_.read(wkt);
        std::unique_ptr<Geometry> actual = ConcaveHullOfPolygons::concaveHullByLengthRatio(geom.get(), lenRatio);
        std::unique_ptr<Geometry> expected = reader_.read(wktExpected);
        ensure_equals_geometry(expected.get(), actual.get());
    }

    void
    checkHullTight(const std::string& wkt, double maxLen, const std::string& wktExpected)
    {
        std::unique_ptr<Geometry> geom = reader_.read(wkt);
        std::unique_ptr<Geometry> actual = ConcaveHullOfPolygons::concaveHullByLength(geom.get(), maxLen, true, false);
        std::unique_ptr<Geometry> expected = reader_.read(wktExpected);
        ensure_equals_geometry(expected.get(), actual.get());
    }

    void
    checkHullWithHoles(const std::string& wkt, double maxLen, const std::string& wktExpected)
    {
        std::unique_ptr<Geometry> geom = reader_.read(wkt);
        std::unique_ptr<Geometry> actual = ConcaveHullOfPolygons::concaveHullByLength(geom.get(), maxLen, false, true);
        std::unique_ptr<Geometry> expected = reader_.read(wktExpected);
        // std::cout << "ACTUAL" << std::endl << actual->toText() << std::endl;
        // std::cout << "EXPECT" << std::endl << expected->toText() << std::endl;
        ensure_equals_geometry(expected.get(), actual.get());
    }
};


typedef test_group<test_concavehullofpolygons_data> group;
typedef group::object object;

group test_concavehullofpolygons_group("geos::algorithm::hull::ConcaveHullOfPolygons");


//
// testEmpty
//
template<>
template<>
void object::test<1>()
{

    const std::string wkt = "MULTIPOLYGON EMPTY";
    checkHullTight(wkt, 1000,
        "POLYGON EMPTY" );
  }

//
// testPolygon
//
template<>
template<>
void object::test<2>()
{

    const std::string wkt = "POLYGON ((1 9, 5 8, 9 9, 4 4, 7 1, 2 1, 1 9))";
    checkHullTight(wkt, 1000,
        "POLYGON ((1 9, 5 8, 9 9, 4 4, 7 1, 2 1, 1 9))" );
    checkHull(wkt, 1000,
        "POLYGON ((1 9, 9 9, 7 1, 2 1, 1 9))" );
}

//
// testSimple
//
template<>
template<>
void object::test<3>()
{

    const std::string wkt = "MULTIPOLYGON (((100 200, 100 300, 150 250, 200 300, 200 200, 100 200)), ((100 100, 200 100, 150 50, 100 100)))";
    checkHullTight(wkt, 1000,
        "POLYGON ((100 100, 100 200, 100 300, 150 250, 200 300, 200 200, 200 100, 150 50, 100 100))" );
    checkHull(wkt, 1000,
        "POLYGON ((100 100, 100 200, 100 300, 200 300, 200 200, 200 100, 150 50, 100 100))" );
}

//
// testSimpleNeck
//
template<>
template<>
void object::test<4>()
{

    const std::string wkt = "MULTIPOLYGON (((1 9, 5 8, 9 9, 9 6, 6 4, 4 4, 1 6, 1 9)), ((1 1, 4 3, 6 3, 9 1, 1 1)))";
    checkHullTight(wkt, 0, wkt );
    checkHullTight(wkt, 2,
        "POLYGON ((6 3, 9 1, 1 1, 4 3, 4 4, 1 6, 1 9, 5 8, 9 9, 9 6, 6 4, 6 3))" );
    checkHullTight(wkt, 6,
        "POLYGON ((1 1, 1 6, 1 9, 5 8, 9 9, 9 6, 9 1, 1 1))" );
}

//
// testPoly3Concave1
//
template<>
template<>
void object::test<5>()
{

    checkHullTight("MULTIPOLYGON (((1 5, 5 8, 5 5, 1 5)), ((5 1, 1 4, 5 4, 5 1)), ((6 8, 9 6, 7 5, 9 4, 6 1, 6 8)))",
       100, "POLYGON ((6 8, 9 6, 7 5, 9 4, 6 1, 5 1, 1 4, 1 5, 5 8, 6 8))" );
}

//
// testPoly3Concave3
//
template<>
template<>
void object::test<6>()
{

    const std::string wkt = "MULTIPOLYGON (((0 7, 4 10, 3 7, 5 6, 4 5, 0 7)), ((4 0, 0 2, 3 4, 5 3, 4 0)), ((9 10, 8 8, 10 9, 8 5, 10 3, 7 0, 6 3, 7 4, 7 6, 5 9, 9 10)))";

    checkHullTight( wkt, 0, wkt );
    checkHullTight( wkt, 2,
        "POLYGON ((5 3, 4 0, 0 2, 3 4, 4 5, 0 7, 4 10, 5 9, 9 10, 8 8, 10 9, 8 5, 10 3, 7 0, 6 3, 5 3))" );
    checkHullTight( wkt, 4,
        "POLYGON ((4 0, 0 2, 3 4, 4 5, 0 7, 4 10, 5 9, 9 10, 8 8, 10 9, 8 5, 10 3, 7 0, 4 0))" );
    checkHullTight( wkt, 100,
        "POLYGON ((0 7, 4 10, 9 10, 8 8, 10 9, 8 5, 10 3, 7 0, 4 0, 0 2, 0 7))" );

    checkHullByLenRatio( wkt, 0, wkt);
    checkHullByLenRatio( wkt, 0.2,
        "POLYGON ((5 9, 9 10, 10 9, 8 5, 10 3, 7 0, 6 3, 5 3, 4 0, 0 2, 3 4, 4 5, 0 7, 4 10, 5 9))" );
    checkHullByLenRatio( wkt, 0.5,
        "POLYGON ((5 9, 9 10, 10 9, 8 5, 10 3, 7 0, 4 0, 0 2, 3 4, 4 5, 0 7, 4 10, 5 9))" );
    checkHullByLenRatio( wkt, 1,
        "POLYGON ((9 10, 10 9, 10 3, 7 0, 4 0, 0 2, 0 7, 4 10, 9 10))" );
}

//
// testPoly3WithHole
//
template<>
template<>
void object::test<7>()
{
    const std::string wkt = "MULTIPOLYGON (((1 9, 5 9, 5 7, 3 7, 3 5, 1 5, 1 9)), ((1 4, 3 4, 3 2, 5 2, 5 0, 1 0, 1 4)), ((6 9, 8 9, 9 5, 8 0, 6 0, 6 2, 8 5, 6 7, 6 9)))";
    checkHullWithHoles( wkt, 0.99, wkt);
    checkHullWithHoles( wkt, 1,
        "POLYGON ((1 5, 1 9, 5 9, 6 9, 8 9, 9 5, 8 0, 6 0, 5 0, 1 0, 1 4, 1 5), (3 4, 3 2, 5 2, 6 2, 8 5, 6 7, 5 7, 3 7, 3 5, 3 4))");
    checkHullWithHoles( wkt, 2.5,
        "POLYGON ((1 5, 1 9, 5 9, 6 9, 8 9, 9 5, 8 0, 6 0, 5 0, 1 0, 1 4, 1 5), (3 4, 3 2, 5 2, 6 2, 8 5, 6 7, 5 7, 3 7, 3 5, 3 4))");
    checkHullWithHoles( wkt, 4,
        "POLYGON ((1 5, 1 9, 5 9, 6 9, 8 9, 9 5, 8 0, 6 0, 5 0, 1 0, 1 4, 1 5), (5 2, 6 2, 8 5, 6 7, 5 7, 3 5, 5 2))");
    checkHullWithHoles( wkt, 9,
        "POLYGON ((6 9, 8 9, 9 5, 8 0, 6 0, 5 0, 1 0, 1 4, 1 5, 1 9, 5 9, 6 9))");
}

// testPolygonHole
template<>
template<>
void object::test<8>()
{
    checkHullByLenRatio(
        "MULTIPOLYGON (((1 1, 10 3, 19 1, 16 8, 19 7, 19 19, 10 20, 8 17, 1 19, 1 1), (3 4, 5 10, 3 16, 9 14, 14 15, 15 9, 13 5, 3 4)))", 
        0.9, 
        "POLYGON ((10 20, 19 19, 19 7, 19 1, 10 3, 1 1, 1 19, 10 20), (13 5, 15 9, 14 15, 9 14, 3 16, 5 10, 3 4, 13 5))" );    
}


// testPolygonNestedPoly
template<>
template<>
void object::test<9>()
{
    checkHullByLenRatio(
        "MULTIPOLYGON (((1 1, 10 3, 19 1, 16 8, 19 7, 19 19, 10 20, 8 17, 1 19, 1 1), (3 4, 5 10, 3 16, 9 14, 14 15, 15 9, 13 5, 3 4)), ((6 10, 7 13, 10 12, 12 13, 13 11, 11 9, 13 8, 9 6, 6 6, 7 8, 6 10)))", 
        0.9, 
        "MULTIPOLYGON (((10 20, 19 19, 19 7, 19 1, 10 3, 1 1, 1 19, 10 20), (13 5, 15 9, 14 15, 9 14, 3 16, 5 10, 3 4, 13 5)), ((7 13, 10 12, 12 13, 13 11, 11 9, 13 8, 9 6, 6 6, 7 8, 6 10, 7 13)))" );    
}

template<>
template<>
void object::test<10>()
{
    set_test_name("preserve M values on fill vertices");

    // Bridge vertices keep the ordinates of their source shells.
    auto input = reader_.read(
        "MULTIPOLYGON ZM (((0 0 1 10, 2 0 2 20, 2 2 3 30, 0 2 4 40, 0 0 1 10)), "
        "((6 0 5 50, 8 0 6 60, 8 2 7 70, 6 2 8 80, 6 0 5 50)))");
    auto fill = ConcaveHullOfPolygons::concaveFillByLengthRatio(input.get(), 1);
    auto expected = reader_.read("POLYGON ZM ((2 0 2 20, 2 2 3 30, 6 2 8 80, 6 0 5 50, 2 0 2 20))");
    ensure_equals_geometry_xyzm(fill.get(), expected.get());
    auto hull = ConcaveHullOfPolygons::concaveHullByLengthRatio(input.get(), 1);
    expected = reader_.read(
        "POLYGON ZM ((0 0 1 10, 0 2 4 40, 2 2 3 30, 6 2 8 80, 8 2 7 70, "
        "8 0 6 60, 6 0 5 50, 2 0 2 20, 0 0 1 10))");
    ensure_equals_geometry_xyzm(hull.get(), expected.get());

    // A shared vertex with conflicting measures has no unique M.
    const std::string a = "((0 0 10, 2 0 20, 2 2 30, 0 2 40, 0 0 10))";
    const std::string b = "((2 2 50, 4 2 60, 4 4 70, 2 4 80, 2 2 50))";
    auto expectedFill = reader_.read(
        "MULTIPOLYGON M (((2 0 20, 2 2 NaN, 4 2 60, 2 0 20)), "
        "((2 4 80, 2 2 NaN, 0 2 40, 2 4 80)))");
    for (const auto& rings : {a + ", " + b, b + ", " + a}) {
        input = reader_.read("MULTIPOLYGON M (" + rings + ")");
        fill = ConcaveHullOfPolygons::concaveFillByLengthRatio(input.get(), 1);
        ensure_equals_geometry_xyzm(fill.get(), expectedFill.get());
    }

    // Conflicting measures on a boundary vertex retained in the hull.
    const std::string c = "((0 0 10, 2 0 20, 2 2 30, 0 4 40, 0 0 10))";
    const std::string d = "((2 2 50, 10 0 60, 10 4 70, 2 4 80, 2 2 50))";
    auto expectedConflictHull = reader_.read(
        "POLYGON M ((0 4 40, 2 4 80, 10 4 70, 10 0 60, 2 2 50, 2 0 20, 0 0 10, 0 4 40))");
    for (const auto& rings : {c + ", " + d, d + ", " + c}) {
        hull = ConcaveHullOfPolygons::concaveHullByLength(
            reader_.read("MULTIPOLYGON M (" + rings + ")").get(), 3);
        ensure_equals_geometry_xyzm(hull.get(), expectedConflictHull.get());
    }

    // A closed ring whose closure vertex carries a different M resolves to NaN on fill.
    input = reader_.read(
        "MULTIPOLYGON M (((2 2 10, 2 0 20, 0 0 30, 0 2 40, 2 2 90)), "
        "((4 0 50, 6 0 60, 6 2 70, 4 2 80, 4 0 50)))");
    fill = ConcaveHullOfPolygons::concaveFillByLengthRatio(input.get(), 1);
    auto expectedClosedFill = reader_.read(
        "POLYGON M ((2 0 20, 2 2 NaN, 4 2 80, 4 0 50, 2 0 20))");
    ensure_equals_geometry_xyzm(fill.get(), expectedClosedFill.get());

    // Outer XY shell with an M-bearing hole must not attach an all-NaN M dimension to fill.
    const auto* gf = geos::geom::GeometryFactory::getDefaultInstance();
    auto shellSeq = std::make_unique<geos::geom::CoordinateSequence>(5, false, false);
    shellSeq->setAt(geos::geom::CoordinateXY(0, 0), 0);
    shellSeq->setAt(geos::geom::CoordinateXY(10, 0), 1);
    shellSeq->setAt(geos::geom::CoordinateXY(10, 10), 2);
    shellSeq->setAt(geos::geom::CoordinateXY(0, 10), 3);
    shellSeq->setAt(geos::geom::CoordinateXY(0, 0), 4);
    auto shell = gf->createLinearRing(std::move(shellSeq));

    auto holeSeq = std::make_unique<geos::geom::CoordinateSequence>(5, false, true);
    holeSeq->setAt(geos::geom::CoordinateXYZM(1, 1, 0, 10), 0);
    holeSeq->setAt(geos::geom::CoordinateXYZM(2, 1, 0, 20), 1);
    holeSeq->setAt(geos::geom::CoordinateXYZM(2, 2, 0, 30), 2);
    holeSeq->setAt(geos::geom::CoordinateXYZM(1, 2, 0, 40), 3);
    holeSeq->setAt(geos::geom::CoordinateXYZM(1, 1, 0, 10), 4);
    std::vector<std::unique_ptr<geos::geom::LinearRing>> holes;
    holes.push_back(gf->createLinearRing(std::move(holeSeq)));
    auto polyWithHole = gf->createPolygon(std::move(shell), std::move(holes));

    auto secondSeq = std::make_unique<geos::geom::CoordinateSequence>(5, false, false);
    secondSeq->setAt(geos::geom::CoordinateXY(12, 0), 0);
    secondSeq->setAt(geos::geom::CoordinateXY(14, 0), 1);
    secondSeq->setAt(geos::geom::CoordinateXY(14, 10), 2);
    secondSeq->setAt(geos::geom::CoordinateXY(12, 10), 3);
    secondSeq->setAt(geos::geom::CoordinateXY(12, 0), 4);
    auto secondPoly = gf->createPolygon(gf->createLinearRing(std::move(secondSeq)));

    std::vector<std::unique_ptr<geos::geom::Geometry>> mixedParts;
    mixedParts.push_back(std::move(polyWithHole));
    mixedParts.push_back(std::move(secondPoly));
    auto mixedGeom = gf->createMultiPolygon(std::move(mixedParts));
    ensure(mixedGeom->hasM());

    fill = ConcaveHullOfPolygons::concaveFillByLengthRatio(mixedGeom.get(), 1);
    ensure(!fill->isEmpty());
    ensure(!fill->hasM());
}

} // namespace tut
