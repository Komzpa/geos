/**********************************************************************
 *
 * GEOS - Geometry Engine Open Source
 * http://geos.osgeo.org
 *
 * Copyright (C) 2022 Paul Ramsey <pramsey@cleverelephant.ca>
 *
 * This is free software; you can redistribute and/or modify it under
 * the terms of the GNU Lesser General Public Licence as published
 * by the Free Software Foundation.
 * See the COPYING file for more information.
 *
 **********************************************************************/

#include <geos/algorithm/hull/ConcaveHullOfPolygons.h>
#include <geos/algorithm/hull/OuterShellsExtracter.h>
#include <geos/geom/Coordinate.h>
#include <geos/geom/Envelope.h>
#include <geos/geom/Geometry.h>
#include <geos/geom/GeometryCollection.h>
#include <geos/geom/GeometryFactory.h>
#include <geos/geom/LinearRing.h>
#include <geos/geom/MultiPolygon.h>
#include <geos/geom/Polygon.h>
#include <geos/operation/overlayng/CoverageUnion.h>
#include <geos/triangulate/polygon/ConstrainedDelaunayTriangulator.h>
#include <geos/triangulate/tri/Tri.h>
#include <geos/util/IllegalArgumentException.h>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

#include "geos/util.h"


using geos::geom::Coordinate;
using geos::geom::Geometry;
using geos::geom::Envelope;
using geos::geom::GeometryCollection;
using geos::geom::GeometryFactory;
using geos::geom::LinearRing;
using geos::geom::MultiPolygon;
using geos::geom::Polygon;
using geos::operation::overlayng::CoverageUnion;
using geos::triangulate::polygon::ConstrainedDelaunayTriangulator;
using geos::triangulate::tri::Tri;


namespace geos {
namespace algorithm { // geos.algorithm
namespace hull {      // geos.algorithm.hulll

/* public static */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::concaveHullByLength(const Geometry* polygons, double maxLength)
{
    return concaveHullByLength(polygons, maxLength, false, false);
}

/* public static */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::concaveHullByLength(
    const Geometry* polygons, double maxLength,
    bool isTight, bool isHolesAllowed)
{
    ConcaveHullOfPolygons hull(polygons);
    hull.setMaximumEdgeLength(maxLength);
    hull.setHolesAllowed(isHolesAllowed);
    hull.setTight(isTight);
    return hull.getHull();
}

/* public static */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::concaveHullByLengthRatio(const Geometry* polygons, double lengthRatio)
{
    return concaveHullByLengthRatio(polygons, lengthRatio, false, false);
}

/* public static */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::concaveHullByLengthRatio(
    const Geometry* polygons, double lengthRatio,
    bool isTight, bool isHolesAllowed)
{
    ConcaveHullOfPolygons hull(polygons);
    hull.setMaximumEdgeLengthRatio(lengthRatio);
    hull.setHolesAllowed(isHolesAllowed);
    hull.setTight(isTight);
    return hull.getHull();
}

/* public static */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::concaveFillByLength(const Geometry* polygons, double maxLength)
{
    ConcaveHullOfPolygons hull(polygons);
    hull.setMaximumEdgeLength(maxLength);
    return hull.getFill();
}

/* public static */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::concaveFillByLengthRatio(const Geometry* polygons, double lengthRatio)
{
    ConcaveHullOfPolygons hull(polygons);
    hull.setMaximumEdgeLengthRatio(lengthRatio);
    return hull.getFill();
}

/* public */
ConcaveHullOfPolygons::ConcaveHullOfPolygons(const Geometry* geom)
    : inputPolygons(geom)
    , geomFactory(geom->getFactory())
    , maxEdgeLength(-1.0)
    , maxEdgeLengthRatio(-1.0)
    , isHolesAllowed(false)
    , isTight(false)
{
    util::ensureNoCurvedTypes(geom);
    if (! geom->isPolygonal()) {
        throw util::IllegalArgumentException("Input must be polygonal");
    }
}

/* public */
void
ConcaveHullOfPolygons::setMaximumEdgeLength(double edgeLength)
{
    if (edgeLength < 0)
        throw util::IllegalArgumentException("Edge length must be non-negative");
    maxEdgeLength = edgeLength;
    maxEdgeLengthRatio = -1;
}

/* public */
void
ConcaveHullOfPolygons::setMaximumEdgeLengthRatio(double edgeLengthRatio)
{
    if (edgeLengthRatio < 0 || edgeLengthRatio > 1)
        throw util::IllegalArgumentException("Edge length ratio must be in range [0,1]");
    maxEdgeLengthRatio = edgeLengthRatio;
}

/* public */
void
ConcaveHullOfPolygons::setHolesAllowed(bool p_isHolesAllowed)
{
    isHolesAllowed = p_isHolesAllowed;
}

/* public */
void
ConcaveHullOfPolygons::setTight(bool p_isTight)
{
    isTight = p_isTight;
}

/* public */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::getHull()
{
    if (inputPolygons->isEmpty() || inputPolygons->getArea() == 0) {
        return createEmptyHull();
    }
    buildHullTris();
    return createHullGeometry(true);
}

/* public */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::getFill()
{
    isTight = true;
    if (inputPolygons->isEmpty()) {
        return createEmptyHull();
    }
    buildHullTris();
    return createHullGeometry(false);
}

/* private */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::createEmptyHull()
{
    return geomFactory->createPolygon();
}

/* private */
void
ConcaveHullOfPolygons::buildHullTris()
{
    OuterShellsExtracter::extractShells(inputPolygons, polygonRings);
    std::unique_ptr<Polygon> frame = createFrame(inputPolygons->getEnvelopeInternal());
    ConstrainedDelaunayTriangulator::triangulatePolygon(frame.get(), triList);
    //System.out.println(tris);

    const CoordinateSequence* framePts = frame->getExteriorRing()->getCoordinatesRO();
    if (maxEdgeLengthRatio >= 0) {
        maxEdgeLength = computeTargetEdgeLength(triList, framePts, maxEdgeLengthRatio);
    }

    removeFrameCornerTris(triList, framePts);
    triIndices.clear();
    triVisitEpoch.assign(hullTris.size(), 0);
    triVisitQueue.clear();
    triVisitQueue.reserve(hullTris.size());
    triPolygonLinks.clear();
    triPolygonLinks.resize(hullTris.size());
    polygonTriangles.clear();
    polygonTriangles.resize(inputPolygons->getNumGeometries());
    polygonVisitEpoch.assign(inputPolygons->getNumGeometries(), 0);
    connectivityEpoch = 0;
    std::size_t triIndex = 0;
    for (Tri* tri : hullTris)
        triIndices.emplace(tri, triIndex++);
    triAdjacentIndices.resize(hullTris.size());
    triActive.assign(hullTris.size(), true);
    for (const auto& entry : triIndices) {
        auto& adjacentIndices = triAdjacentIndices[entry.second];
        adjacentIndices.fill(hullTris.size());
        for (TriIndex edge = 0; edge < 3; edge++) {
            Tri* adjacent = entry.first->getAdjacent(edge);
            if (adjacent && adjacent != entry.first) {
                auto adjacentIndex = triIndices.find(adjacent);
                if (adjacentIndex != triIndices.end())
                    adjacentIndices[static_cast<std::size_t>(edge)] = adjacentIndex->second;
            }
        }
    }

    // Index input polygon vertices once; erosion can then test triangle links without rescanning rings.
    std::map<Coordinate, std::vector<std::size_t>, geos::geom::CoordinateLessThan> vertexPolygons;
    for (std::size_t polygonIndex = 0; polygonIndex < inputPolygons->getNumGeometries(); polygonIndex++) {
        const Polygon* polygon = static_cast<const Polygon*>(inputPolygons->getGeometryN(polygonIndex));
        const auto addRingVertices = [&](const LinearRing* ring) {
            for (std::size_t i = 0; i < ring->getNumPoints(); i++) {
                std::vector<std::size_t>& indices = vertexPolygons[ring->getCoordinateN(i)];
                if (indices.empty() || indices.back() != polygonIndex)
                    indices.push_back(polygonIndex);
            }
        };
        addRingVertices(polygon->getExteriorRing());
        for (std::size_t holeIndex = 0; holeIndex < polygon->getNumInteriorRing(); holeIndex++)
            addRingVertices(polygon->getInteriorRingN(holeIndex));
    }
    for (Tri* tri : hullTris) {
        std::set<std::size_t> indices;
        for (TriIndex edge = 0; edge < 3; edge++) {
            if (tri->hasAdjacent(edge))
                continue;
            auto first = vertexPolygons.find(tri->getCoordinate(edge));
            auto second = vertexPolygons.find(tri->getCoordinate((edge + 1) % 3));
            if (first == vertexPolygons.end() || second == vertexPolygons.end())
                continue;
            for (std::size_t polygonIndex : first->second) {
                if (std::find(second->second.begin(), second->second.end(), polygonIndex) != second->second.end())
                    indices.insert(polygonIndex);
            }
        }
        std::size_t index = triIndices.at(tri);
        triPolygonLinks[index].assign(indices.begin(), indices.end());
        for (std::size_t polygonIndex : triPolygonLinks[index])
            polygonTriangles[polygonIndex].push_back(index);
    }
    removeBorderTris();
    if (isHolesAllowed) removeHoleTris();
}

/* private static */
std::unique_ptr<Polygon>
ConcaveHullOfPolygons::createFrame(const Envelope* polygonsEnv)
{
    double diam = polygonsEnv->getDiameter();
    Envelope envFrame = *polygonsEnv;
    envFrame.expandBy(FRAME_EXPAND_FACTOR * diam);
    std::unique_ptr<Geometry> frameGeom = geomFactory->toGeometry(&envFrame);
    Polygon* framePoly = dynamic_cast<Polygon*>(frameGeom.get());
    if (!framePoly) return nullptr;
    const LinearRing* frameShell = framePoly->getExteriorRing();
    std::unique_ptr<LinearRing> shell = frameShell->clone();
    std::vector<std::unique_ptr<LinearRing>> holes;
    for (const LinearRing* lr : polygonRings) {
        holes.emplace_back(lr->clone().release());
    }
    return geomFactory->createPolygon(std::move(shell), std::move(holes));
}


/* private static */
double
ConcaveHullOfPolygons::computeTargetEdgeLength(
    TriList<Tri>& tris,
    const CoordinateSequence* frameCorners,
    double edgeLengthRatio) const
{
    if (edgeLengthRatio == 0) return 0.0;
    double maxEdgeLen = -1;
    double minEdgeLen = -1;
    for (Tri* tri : tris.getTris()) {
        //-- don't include frame triangles
        if (isFrameTri(tri, frameCorners))
            continue;

        for (TriIndex i = 0; i < 3; i++) {
            //-- constraint edges are not used to determine ratio
            if (! tri->hasAdjacent(i))
                continue;

            double len = tri->getLength(i);
            if (len > maxEdgeLen)
                maxEdgeLen = len;
            if (minEdgeLen < 0 || len < minEdgeLen)
                minEdgeLen = len;
        }
    }
    //-- if ratio = 1 ensure all edges are included
    if (edgeLengthRatio == 1)
        return 2 * maxEdgeLen;

    return edgeLengthRatio * (maxEdgeLen - minEdgeLen) + minEdgeLen;
}

/* private static */
bool
ConcaveHullOfPolygons::isFrameTri(
    const Tri* tri,
    const CoordinateSequence* frameCorners) const
{
    TriIndex index = vertexIndex(tri, frameCorners);
    bool bIsFrameTri = (index >= 0);
    return bIsFrameTri;
}

/* private */
void
ConcaveHullOfPolygons::removeFrameCornerTris(
    TriList<Tri>& tris,
    const CoordinateSequence* frameCorners)
{
    hullTris.clear();
    borderTriQue.clear();
    for (Tri* tri : tris.getTris()) {
        TriIndex index = vertexIndex(tri, frameCorners);
        bool bIsFrameTri = (index >= 0);
        if (bIsFrameTri) {
            /**
             * Frame tris are adjacent to at most one border tri,
             * which is opposite the frame corner vertex.
             * Or, the opposite tri may be another frame tri,
             * which is not added as a border tri.
             */
            TriIndex oppIndex = Tri::oppEdge(index);
            Tri* oppTri = tri->getAdjacent(oppIndex);
            bool bBorderTri = oppTri != nullptr && ! isFrameTri(oppTri, frameCorners);
            if (bBorderTri) {
                addBorderTri(tri, oppIndex);
            }
            tri->remove();
        }
        else {
            hullTris.insert(tri);
        }
    }
    return;
}

/* private static */
TriIndex
ConcaveHullOfPolygons::vertexIndex(
    const Tri* tri,
    const CoordinateSequence* pts) const
{
    for (std::size_t i = 0; i < pts->size(); ++i) {
        const Coordinate& p = pts->getAt(i);
        TriIndex index = tri->getIndex(p);
        if (index >= 0)
            return index;
    }
    return -1;
}

/* private */
void
ConcaveHullOfPolygons::removeBorderTris()
{
    while (! borderTriQue.empty()) {
        Tri* tri = borderTriQue.back();
        borderTriQue.pop_back();
        //-- tri might have been removed already
        if (hullTris.find(tri) == hullTris.end()) {
            continue;
        }
        if (isRemovable(tri)) {
            addBorderTris(tri);
            removeBorderTri(tri);
        }
    }
}

/* private */
void
ConcaveHullOfPolygons::removeHoleTris()
{
    std::set<Tri*> blocked;
    while (true) {
        Tri* holeTri = findHoleSeedTri(blocked);
        if (holeTri == nullptr)
            return;
        if (isConnecting(holeTri)) {
            blocked.insert(holeTri);
            continue;
        }
        addBorderTris(holeTri);
        removeBorderTri(holeTri);
        removeBorderTris();
        blocked.clear();
    }
}

/* private */
Tri*
ConcaveHullOfPolygons::findHoleSeedTri(const std::set<Tri*>& blocked) const
{
    for (Tri* tri : hullTris) {
        if (blocked.find(tri) == blocked.end() && isHoleSeedTri(tri))
            return tri;
    }
    return nullptr;
}

/* private */
bool
ConcaveHullOfPolygons::isHoleSeedTri(const Tri* tri) const
{
    if (isBorderTri(tri))
      return false;
    for (TriIndex i = 0; i < 3; i++) {
        if (tri->hasAdjacent(i)
            && tri->getLength(i) > maxEdgeLength)
            return true;
    }
    return false;
}

/* private */
bool
ConcaveHullOfPolygons::isBorderTri(const Tri* tri) const
{
    for (TriIndex i = 0; i < 3; i++) {
        if (! tri->hasAdjacent(i))
            return true;
    }
    return false;
}

/* private */
bool
ConcaveHullOfPolygons::isRemovable(Tri* tri)
{
    //-- remove non-bridging tris if keeping hull boundary tight
    if (isTight && isTouchingSinglePolygon(tri))
        return !isConnecting(tri);

    //-- check if outside edge is longer than threshold
    auto search = borderEdgeMap.find(const_cast<Tri*>(tri));
    if (search != borderEdgeMap.end()) {
        TriIndex borderEdgeIndex = search->second;
        double edgeLen = tri->getLength(borderEdgeIndex);
        if (edgeLen > maxEdgeLength)
            return !isConnecting(tri);
    }
    return false;
}

/* private */
bool
ConcaveHullOfPolygons::isConnecting(Tri* tri)
{
    const std::size_t triIndex = triIndices.at(tri);
    std::size_t degree = 0;
    for (std::size_t adjacentIndex : triAdjacentIndices[triIndex])
        if (adjacentIndex < triActive.size() && triActive[adjacentIndex])
            degree++;
    const std::vector<std::size_t>& polygonLinks = triPolygonLinks[triIndices.at(tri)];
    degree += polygonLinks.size();
    if (degree < 2)
        return false;

    if (++connectivityEpoch == 0) {
        std::fill(triVisitEpoch.begin(), triVisitEpoch.end(), 0);
        connectivityEpoch = 1;
    }
    triVisitQueue.clear();
    polygonVisitEpoch[0] = connectivityEpoch;
    std::size_t visitedPolygonCount = 1;
    for (std::size_t candidateIndex : polygonTriangles[0]) {
        if (candidateIndex != triIndex && triActive[candidateIndex] &&
            triVisitEpoch[candidateIndex] != connectivityEpoch) {
            triVisitEpoch[candidateIndex] = connectivityEpoch;
            triVisitQueue.push_back(candidateIndex);
        }
    }
    for (std::size_t i = 0; i < triVisitQueue.size(); i++) {
        std::size_t currentIndex = triVisitQueue[i];
        for (std::size_t adjacentIndex : triAdjacentIndices[currentIndex]) {
            if (adjacentIndex >= triActive.size() || adjacentIndex == triIndex || !triActive[adjacentIndex])
                continue;
            if (triVisitEpoch[adjacentIndex] == connectivityEpoch)
                continue;
            triVisitEpoch[adjacentIndex] = connectivityEpoch;
            triVisitQueue.push_back(adjacentIndex);
        }
        for (std::size_t polygonIndex : triPolygonLinks[currentIndex]) {
            if (polygonVisitEpoch[polygonIndex] == connectivityEpoch)
                continue;
            polygonVisitEpoch[polygonIndex] = connectivityEpoch;
            if (++visitedPolygonCount == polygonVisitEpoch.size())
                return false;
            for (std::size_t candidateIndex : polygonTriangles[polygonIndex]) {
                if (candidateIndex != triIndex && triActive[candidateIndex] &&
                    triVisitEpoch[candidateIndex] != connectivityEpoch) {
                    triVisitEpoch[candidateIndex] = connectivityEpoch;
                    triVisitQueue.push_back(candidateIndex);
                }
            }
        }
    }
    return visitedPolygonCount != polygonVisitEpoch.size();
}

/* private */
bool
ConcaveHullOfPolygons::isTouchingSinglePolygon(const Tri* tri) const
{
    Envelope envTri;
    envelope(tri, envTri);
    for (const LinearRing* ring : polygonRings) {
        //-- optimization heuristic: a touching tri must be in ring envelope
        if (ring->getEnvelopeInternal()->intersects(envTri)) {
            if (hasAllVertices(ring, tri))
                return true;
        }
    }
    return false;
}

/* private */
void
ConcaveHullOfPolygons::addBorderTris(Tri* tri)
{
    addBorderTri(tri, 0);
    addBorderTri(tri, 1);
    addBorderTri(tri, 2);
}

/* private */
void
ConcaveHullOfPolygons::addBorderTri(Tri* tri, TriIndex index)
{
    Tri* adj = tri->getAdjacent(index);
    if (!adj)
        return;
    borderTriQue.push_back(adj);
    TriIndex borderEdgeIndex = adj->getIndex(tri);
    borderEdgeMap.insert({adj, borderEdgeIndex});
}

/* private */
void
ConcaveHullOfPolygons::removeBorderTri(Tri* tri)
{
    tri->remove();
    triActive[triIndices.at(tri)] = false;
    hullTris.erase(tri);
    borderEdgeMap.erase(tri);
}

/* private */
bool
ConcaveHullOfPolygons::hasAllVertices(const LinearRing* ring, const Tri* tri) const
{
    for (TriIndex i = 0; i < 3; i++) {
        const Coordinate& v = tri->getCoordinate(i);
        if (! hasVertex(ring, v)) {
            return false;
        }
    }
    return true;
}

/* private */
bool
ConcaveHullOfPolygons::hasVertex(const LinearRing* ring, const Coordinate& v) const
{
    for(std::size_t i = 1; i < ring->getNumPoints(); i++) {
        if (v.equals2D(ring->getCoordinateN(i))) {
            return true;
        }
    }
    return false;
}

/* private */
void
ConcaveHullOfPolygons::envelope(const Tri* tri, Envelope& env) const
{
    env.init(tri->getCoordinate(0), tri->getCoordinate(1));
    env.expandToInclude(tri->getCoordinate(2));
    return;
}

/* private */
std::unique_ptr<Geometry>
ConcaveHullOfPolygons::createHullGeometry(bool isIncludeInput)
{
    if (! isIncludeInput && hullTris.empty())
        return createEmptyHull();

    //-- union triangulation
    std::unique_ptr<Geometry> triCoverage = Tri::toGeometry(hullTris, geomFactory);
    //System.out.println(triCoverage);
    std::unique_ptr<Geometry> fillGeometry = CoverageUnion::geomunion(triCoverage.get());

    if (! isIncludeInput) {
        return fillGeometry;
    }
    if (fillGeometry->isEmpty()) {
        return inputPolygons->clone();
    }
    //-- union with input polygons
    std::vector<std::unique_ptr<Geometry>> geoms;
    geoms.emplace_back(fillGeometry.release());
    for (std::size_t i = 0; i < inputPolygons->getNumGeometries(); i++) {
        const Polygon* polygon = static_cast<const Polygon*>(inputPolygons->getGeometryN(i));
        if (polygon->getNumInteriorRing() > 0 && !polygon->isValid()) {
            // Invalid inputs are out of contract, but an invalid hole must not split its shell.
            std::unique_ptr<LinearRing> shell = polygon->getExteriorRing()->clone();
            geoms.emplace_back(geomFactory->createPolygon(std::move(shell)).release());
        }
        else {
            geoms.emplace_back(polygon->clone().release());
        }
    }

    std::unique_ptr<GeometryCollection> geomColl = geomFactory->createGeometryCollection(std::move(geoms));
    std::unique_ptr<Geometry> hull = CoverageUnion::geomunion(geomColl.get());
    return hull;
}



} // namespace geos.algorithm.hull
} // namespace geos.algorithm
} // namespace geos
