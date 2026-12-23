#ifndef SASA_H
#define SASA_H

/**
 * @file sasa.h
 * @brief Solvent-accessible surface area computation.
 */

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "Model.h"

struct SasaResult {
    /** Total solvent-accessible surface area. */
    double total = 0.0;
    /** Optional per-atom SASA values in input atom order. */
    std::vector<double> atom_areas;
};

/**
 * Compute solvent-accessible surface area using a Shrake-Rupley sampler.
 * n_threads <= 0 uses PDB_CPP_NUM_THREADS or all hardware threads; results
 * do not depend on the thread count.
 */
SasaResult compute_sasa(
    const Model &model,
    float probe_radius = 1.4f,
    std::size_t n_points = 960,
    bool include_hydrogen = false,
    int n_threads = 0);

/** Solvent-accessible surface dots (flattened xyz triplets). */
struct SurfaceDots {
    std::vector<double> points;   ///< 3 * n dot positions
    std::vector<double> normals;  ///< 3 * n outward unit normals
    std::vector<double> weights;  ///< n surface areas per dot
};

/**
 * Accessible surface dots of a set of spheres. coords holds 3 * atom_count
 * values, radii the probe-expanded radii. Each sphere gets
 * max(32, round(4 pi r^2 * dots_per_sq_angstrom)) golden-spiral dots; a dot
 * is kept unless it lies strictly inside another sphere. Dots come out in
 * atom order, then spiral order.
 */
SurfaceDots compute_surface_dots(
    const double *coords,
    const double *radii,
    std::size_t atom_count,
    double dots_per_sq_angstrom,
    int n_threads = 0);

/** For each point, 1 if it lies strictly inside any blocker sphere. */
std::vector<std::uint8_t> surface_interface_mask(
    const double *points,
    std::size_t point_count,
    const double *blocker_coords,
    const double *blocker_radii,
    std::size_t blocker_count);

/** Normal-complementarity scores of source dots against their nearest target dot. */
struct SurfaceScores {
    std::vector<double> scores;     ///< clip(dot(n_source, -n_target), -1, 1)
    std::vector<double> weights;    ///< weight of the scored source dot
    std::vector<double> distances;  ///< distance to the nearest target dot
};

/**
 * Match every source dot to its nearest target dot; pairs farther apart than
 * search_radius are dropped.
 */
SurfaceScores nearest_surface_scores(
    const double *source_points,
    const double *source_normals,
    const double *source_weights,
    std::size_t source_count,
    const double *target_points,
    const double *target_normals,
    std::size_t target_count,
    double search_radius);

#endif // SASA_H