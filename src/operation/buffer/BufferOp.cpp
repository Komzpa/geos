/**********************************************************************
 *
 * GEOS - Geometry Engine Open Source
 * http://geos.osgeo.org
 *
 * Copyright (C) 2009-2011 Sandro Santilli <strk@kbt.io>
 * Copyright (C) 2005-2007 Refractions Research Inc.
 * Copyright (C) 2001-2002 Vivid Solutions Inc.
 *
 * This is free software; you can redistribute and/or modify it under
 * the terms of the GNU Lesser General Public Licence as published
 * by the Free Software Foundation.
 * See the COPYING file for more information.
 *
 **********************************************************************
 *
 * Last port: operation/buffer/BufferOp.java r378 (JTS-1.12)
 *
 **********************************************************************/

#include <algorithm>
#include <cmath>

#include <geos/constants.h>
#include <geos/profiler.h>
#include <geos/precision/GeometryPrecisionReducer.h>
#include <geos/operation/buffer/BufferOp.h>
#include <geos/operation/buffer/BufferBuilder.h>
#include <geos/algorithm/Orientation.h>
#include <geos/geom/Geometry.h>
#include <geos/geom/GeometryFactory.h>
#include <geos/geom/LinearRing.h>
#include <geos/geom/MultiPolygon.h>
#include <geos/geom/Polygon.h>
#include <geos/geom/PrecisionModel.h>

#include <geos/noding/IteratedNoder.h>
#include <geos/noding/ScaledNoder.h>

#include <geos/noding/snapround/MCIndexSnapRounder.h>
#include <geos/noding/snapround/MCIndexPointSnapper.h>
#include <geos/noding/snapround/SnapRoundingNoder.h>

//FIXME: for temporary use, see other FIXME in file
#include <geos/algorithm/LineIntersector.h>
#include <geos/noding/MCIndexNoder.h>
#include <geos/noding/IntersectionAdder.h>




#ifndef GEOS_DEBUG
#define GEOS_DEBUG 0
#endif

//#define PROFILE 1

using namespace geos::noding;
using namespace geos::geom;

namespace geos {
namespace operation { // geos.operation
namespace buffer { // geos.operation.buffer

#if PROFILE
static Profiler* profiler = Profiler::instance();
#endif

/*private*/
double
BufferOp::precisionScaleFactor(const Geometry* g,
                               double distance,
                               int maxPrecisionDigits)
{
    const Envelope* env = g->getEnvelopeInternal();
    double envMax = std::max(
                        std::max(fabs(env->getMaxX()), fabs(env->getMinX())),
                        std::max(fabs(env->getMaxY()), fabs(env->getMinY()))
                    );

    double expandByDistance = distance > 0.0 ? distance : 0.0;
    double bufEnvMax = envMax + 2 * expandByDistance;

    // the smallest power of 10 greater than the buffer envelope
    int bufEnvPrecisionDigits = (int)(std::log(bufEnvMax) / std::log(10.0) + 1.0);
    int minUnitLog10 = maxPrecisionDigits - bufEnvPrecisionDigits;

    double scaleFactor = std::pow(10.0, minUnitLog10);

    return scaleFactor;
}

/*public static*/
std::unique_ptr<Geometry>
BufferOp::bufferOp(const Geometry* g, double dist,
                   int quadrantSegments,
                   int nEndCapStyle)
{
    BufferOp bufOp(g);
    bufOp.setQuadrantSegments(quadrantSegments);
    bufOp.setEndCapStyle(nEndCapStyle);
    return bufOp.getResultGeometry(dist);
}

/*public static*/
std::unique_ptr<geom::Geometry>
BufferOp::bufferOp(const geom::Geometry* g, double dist,
        BufferParameters& bufParms)
{
    BufferOp bufOp(g, bufParms);
    return bufOp.getResultGeometry(dist);
}


/*public*/
std::unique_ptr<Geometry>
BufferOp::getResultGeometry(double nDistance)
{
    if (!std::isfinite(nDistance)) {
        throw util::IllegalArgumentException("BufferOp::getResultGeometry distance must be a finite value");
    }
    distance = nDistance;
    computeGeometry();

    return std::unique_ptr<Geometry>(resultGeometry.release());
}

/*private*/
void
BufferOp::computeGeometry()
{
#if GEOS_DEBUG
    std::cerr << "BufferOp::computeGeometry: trying with original precision" << std::endl;
#endif

    bufferOriginalPrecision();

    if(resultGeometry != nullptr) {
        return;
    }

#if GEOS_DEBUG
    std::cerr << "bufferOriginalPrecision failed (" << saveException.what() << "), trying with reduced precision"
              << std::endl;
#endif

    const PrecisionModel& argPM = *(argGeom->getFactory()->getPrecisionModel());
    if(argPM.getType() == PrecisionModel::FIXED) {
        bufferFixedPrecision(argPM);
    }
    else {
        bufferReducedPrecision();
    }
}

/*private*/
void
BufferOp::bufferReducedPrecision()
{

    // try and compute with decreasing precision,
    // up to a min, to avoid gross results
    // (not in JTS, see http://trac.osgeo.org/geos/ticket/605)
#define MIN_PRECISION_DIGITS 6
    for(int precDigits = MAX_PRECISION_DIGITS; precDigits >= MIN_PRECISION_DIGITS; precDigits--) {
#if GEOS_DEBUG
        std::cerr << "BufferOp::computeGeometry: trying with precDigits " << precDigits << std::endl;
#endif
        try {
            bufferReducedPrecision(precDigits);
        }
        catch(const util::TopologyException& ex) {
            saveException = ex;
            // don't propagate the exception - it will be detected by fact that resultGeometry is null
        }

        if(resultGeometry != nullptr) {
            return;
        }
    }
    // tried everything - have to bail
    throw saveException;
}

namespace {

// Linear O(V) pre-filter for single-pass floating-point noding artifacts where
// a rounded split node reverses across an adjacent segment by ~1 ULP.
bool
ringHasSuspectNoding(const LinearRing* ring)
{
    const CoordinateSequence* cs = ring->getCoordinatesRO();
    const std::size_t n = cs->size();
    if (n < 4) {
        return false;
    }
    const std::size_t m = n - 1;
    for (std::size_t i = 0; i < m; ++i) {
        const CoordinateXY& p0 = cs->getAt<CoordinateXY>(i);
        const CoordinateXY& p1 = cs->getAt<CoordinateXY>((i + 1) % m);
        const CoordinateXY& p2 = cs->getAt<CoordinateXY>((i + 2) % m);
        const double dx1 = p1.x - p0.x;
        const double dy1 = p1.y - p0.y;
        const double dx2 = p2.x - p1.x;
        const double dy2 = p2.y - p1.y;
        if (dx1 * dx2 + dy1 * dy2 < 0.0) {
            if (algorithm::Orientation::index(p0, p1, p2) == algorithm::Orientation::COLLINEAR) {
                return true;
            }
            const double minLenSq = std::min(dx1 * dx1 + dy1 * dy1, dx2 * dx2 + dy2 * dy2);
            const double scale = std::max({std::abs(p1.x), std::abs(p1.y), 1.0});
            const double tol = 1e-12 * scale;
            if (minLenSq <= tol * tol) {
                return true;
            }
        }
    }
    return false;
}

bool
hasSuspectNoding(const Geometry& geom)
{
    const GeometryTypeId type = geom.getGeometryTypeId();
    if (type == GEOS_POLYGON) {
        const auto& poly = static_cast<const Polygon&>(geom);
        if (ringHasSuspectNoding(poly.getExteriorRing())) {
            return true;
        }
        for (std::size_t i = 0; i < poly.getNumInteriorRing(); ++i) {
            if (ringHasSuspectNoding(poly.getInteriorRingN(i))) {
                return true;
            }
        }
    }
    else if (type == GEOS_MULTIPOLYGON) {
        for (std::size_t i = 0; i < geom.getNumGeometries(); ++i) {
            if (hasSuspectNoding(*geom.getGeometryN(i))) {
                return true;
            }
        }
    }
    return false;
}

} // namespace

/*private*/
void
BufferOp::bufferOriginalPrecision()
{
    BufferBuilder bufBuilder(bufParams);
    bufBuilder.setInvertOrientation(isInvertOrientation);

    try {
        auto result = bufBuilder.buffer(argGeom, distance);
        // Single-sided buffers re-node via OverlayNG/Polygonizer, and fixed-precision
        // inputs already fall back to bufferFixedPrecision() on TopologyException.
        if (argGeom->getPrecisionModel()->isFloating() &&
                !bufParams.isSingleSided() &&
                bufBuilder.hasInteriorIntersections() &&
                !result->isEmpty() &&
                hasSuspectNoding(*result) &&
                !result->isValid()) {
            // Single-pass floating-point noding can leave a non-noded
            // self-intersection when a rounded intersection point drifts onto
            // another segment; retry with iterated full-precision noding
            // before falling back to reduced precision.
            result.reset();
            IteratedNoder iterNoder(argGeom->getPrecisionModel());
            BufferBuilder iterBuilder(bufParams);
            iterBuilder.setInvertOrientation(isInvertOrientation);
            iterBuilder.setNoder(&iterNoder);
            result = iterBuilder.buffer(argGeom, distance);
            if (!result->isEmpty() && !result->isValid()) {
                saveException = util::TopologyException("BufferOp produced invalid geometry");
                return;
            }
        }
        resultGeometry = std::move(result);
    }
    catch(const util::TopologyException& ex) {
        // don't propagate the exception - it will be detected by
        // fact that resultGeometry is null
        saveException = ex;
    }
}

void
BufferOp::bufferReducedPrecision(int precisionDigits)
{
    double sizeBasedScaleFactor = precisionScaleFactor(argGeom, distance, precisionDigits);

#if GEOS_DEBUG
    std::cerr << "recomputing with precision scale factor = "
              << sizeBasedScaleFactor
              << std::endl;
#endif

    assert(sizeBasedScaleFactor > 0);
    PrecisionModel fixedPM(sizeBasedScaleFactor);
    bufferFixedPrecision(fixedPM);
}

/*private*/
void
BufferOp::bufferFixedPrecision(const PrecisionModel& fixedPM)
{
    PrecisionModel pm(1.0); // fixed as well

#define SNAP_WITH_NODER
#ifdef SNAP_WITH_NODER
    // Reduce precision using SnapRoundingNoder
    //
    // This more closely aligns with JTS implementation,
    // and avoids reducing the precision of the input
    // geometry.
    //
    // TODO: Add a finer fallback sequence. Full
    //       precision, then SnappingNoder, then
    //       SnapRoundingNoder.

    snapround::SnapRoundingNoder inoder(&pm);
    ScaledNoder noder(inoder, fixedPM.getScale());
    BufferBuilder bufBuilder(bufParams);
    bufBuilder.setWorkingPrecisionModel(&fixedPM);
    bufBuilder.setNoder(&noder);
    bufBuilder.setInvertOrientation(isInvertOrientation);
    resultGeometry = bufBuilder.buffer(argGeom, distance);

#else
    algorithm::LineIntersector li(&fixedPM);
    IntersectionAdder ia(li);
    MCIndexNoder inoder(&ia);
    ScaledNoder noder(inoder, fixedPM.getScale());
    BufferBuilder bufBuilder(bufParams);
    bufBuilder.setWorkingPrecisionModel(&fixedPM);
    bufBuilder.setNoder(&noder);
    bufBuilder.setInvertOrientation(isInvertOrientation);

    // Snap by reducing the precision of the input geometry
    //
    // NOTE: this reduction is not in JTS and should supposedly
    //       not be needed because the PrecisionModel we pass
    //       to the BufferBuilder above (with setWorkingPrecisionModel)
    //       should be used to round coordinates emitted by the
    //       OffsetCurveBuilder, thus effectively producing a fully
    //       rounded input to the noder.
    //       Nonetheless the amount of scrambling done by rounding here
    //       is known to fix at least one case in which MCIndexNoder
    //       would fail: http://trac.osgeo.org/geos/ticket/605
    //
    // TODO: follow JTS in MCIndexSnapRounder usage
    //
    const Geometry* workGeom = argGeom;
    const PrecisionModel& argPM = *(argGeom->getFactory()->getPrecisionModel());
    std::unique_ptr<Geometry> fixedGeom;
    if(argPM.getType() != PrecisionModel::FIXED || argPM.getScale() != fixedPM.getScale()) {
        using precision::GeometryPrecisionReducer;
        fixedGeom = GeometryPrecisionReducer::reduce(*argGeom, fixedPM);
        workGeom = fixedGeom.get();
    }

    // this may throw an exception, if robustness errors are encountered
    resultGeometry = bufBuilder.buffer(workGeom, distance);
#endif
}

/* public static */
std::unique_ptr<Geometry>
BufferOp::bufferByZero(const Geometry* geom, bool isBothOrientations)
{
    //--- compute buffer using maximum signed-area orientation
    std::unique_ptr<Geometry> buf0(geom->buffer(0));
    if (!isBothOrientations)
        return buf0;

    //-- compute buffer using minimum signed-area orientation
    BufferOp op(geom);
    op.isInvertOrientation = true;
    std::unique_ptr<Geometry> buf0Inv(op.getResultGeometry(0));

    //-- the buffer results should be non-adjacent, so combining is safe
    if (buf0->isEmpty()) return buf0Inv;
    if (buf0Inv->isEmpty()) return buf0;

    std::vector<std::unique_ptr<Geometry>> polys;
    extractPolygons(buf0.release(), polys);
    extractPolygons(buf0Inv.release(), polys);
    if (polys.size() == 1) {
        std::unique_ptr<Geometry> poly(polys.at(0).release());
        return poly;
    }
    if (polys.size() == 0) {
        return geom->getFactory()->createMultiPolygon();
    }
    return geom->getFactory()->createMultiPolygon(std::move(polys));
}

/* private static */
void
BufferOp::extractPolygons(Geometry* geom, std::vector<std::unique_ptr<geom::Geometry>>& polys)
{
    Polygon* p = dynamic_cast<Polygon*>(geom);
    if (p) {
        polys.emplace_back(p);
        return;
    }
    MultiPolygon* mp = dynamic_cast<MultiPolygon*>(geom);
    if (mp) {
        std::vector<std::unique_ptr<Geometry>> subPolys = mp->releaseGeometries();
        for (auto& subPoly : subPolys) {
            polys.emplace_back(subPoly.release());
        }
        delete mp;
        return;
    }
    return;
}




} // namespace geos.operation.buffer
} // namespace geos.operation
} // namespace geos

