from .run_records import record
from collections import defaultdict
from time import perf_counter

import compas_conversions as cc
from loguru import logger
from shapely.geometry import LineString
from shapely.ops import unary_union

from .data_models import GeometricSpecification, GeometricCell, ConstraintDefinition
from .constants import TOL_GEOMETRY
from .log_utils import export_geocell_list
from .geometry_utils import (
  normalize_geometric_specification,
  discretize_geometry,
  assemble_cells_into_possible_regions,
  optimize_commercial_layout,
  establish_vertical_cell_links,
  assemble_cells_into_multistory_regions,
  optimize_multistory_layout,
)


class StripSolver:
  """Discretize and optimize layouts on spatial strips."""

  def __init__(
    self,
    raw_geo_spec_list: list[GeometricSpecification],
    target_cell_area: float,
    partition_algorithm: int,
  ):
    self.raw_geo_spec_list: list[GeometricSpecification] = raw_geo_spec_list  # Input geometry before normalization.
    self.target_cell_area: float = target_cell_area  # Target area of each discretized cell.
    self.partition_algorithm: int = partition_algorithm  # Partition algorithm.

  def room_rent_optimization(
    self, constraint_definition: ConstraintDefinition, *, case_name: str = "dorm", export_csv: bool = True,
    existing_windows: tuple[LineString, ...] = (), access_boundaries: tuple[LineString, ...] = (),
  ) -> dict:
    started = perf_counter()
    needs_access = any(t.min_access or t.min_frontage for t in constraint_definition.region_type_list)
    needs_exterior = any(t.min_exterior_length for t in constraint_definition.region_type_list)
    try:
      # For these demos the first edge of each input quadrilateral is the access edge.
      # Keep it before normalization reorders the vertices.
      access_edges = {}
      if needs_access and not access_boundaries:
        for spec in self.raw_geo_spec_list:
          for i, quad in enumerate(spec.partition_area_boundary):
            outline = cc.compas_polygon_to_shapely_round(quad)
            access_edges[spec.floor_level, spec.geo_index, i] = LineString(
              outline.exterior.coords[:2]
            )

      phase = perf_counter()
      cells = self.normalize_and_discretize_geometry()
      record(discretize_s=perf_counter()-phase, cells=sum(map(len,cells)))
      phase=perf_counter()
      access_lengths = {}
      footprints = {}
      if needs_access or needs_exterior or existing_windows or access_boundaries:
        footprints = {cell: cc.compas_polygon_to_shapely_round(cell.boundary) for strip in cells for cell in strip}
      if access_boundaries:
        access = unary_union(access_boundaries)
        access_lengths = {cell: poly.boundary.intersection(access).length for cell, poly in footprints.items()}
      elif needs_access:
        for strip in cells:
          for cell in strip:
            strip_id, segment, _ = cell.cell_index
            edge = access_edges[cell.floor_level, strip_id, segment]
            access_lengths[cell] = footprints[cell].boundary.intersection(edge).length

      exterior_lengths = {}
      if needs_exterior:
        outlines_by_floor = defaultdict(list)
        for spec in self.raw_geo_spec_list:
          outlines_by_floor[spec.floor_level].extend(
            cc.compas_polygon_to_shapely_round(quad) for quad in spec.partition_area_boundary
          )
        facades = {}
        for floor, outlines in outlines_by_floor.items():
          # The edge opposite the corridor edge is the potential facade. Strip
          # end caps, joins, and holes in the combined footprint are excluded.
          back_edges = unary_union([LineString(outline.exterior.coords[2:4]) for outline in outlines])
          footprint = unary_union(outlines)
          components = [footprint] if footprint.geom_type == "Polygon" else footprint.geoms
          perimeter = unary_union([component.exterior for component in components])
          facades[floor] = back_edges.intersection(perimeter)
        for cell, poly in footprints.items():
          length = facades[cell.floor_level].intersection(poly.boundary.buffer(TOL_GEOMETRY)).length
          if length > 2 * TOL_GEOMETRY:
            exterior_lengths[cell] = length

      window_lengths = tuple(window.length for window in existing_windows)
      window_overlaps = {}
      if existing_windows:
        facade = unary_union(list(footprints.values())).boundary.buffer(TOL_GEOMETRY)
        if any(w.length <= TOL_GEOMETRY or w.difference(facade).length > TOL_GEOMETRY
               for w in existing_windows):
          raise ValueError("Each ExistingWindows line must lie on the perimeter of the usable area")
        if sum(window_lengths) - unary_union(existing_windows).length > TOL_GEOMETRY:
          raise ValueError("ExistingWindows lines must not overlap")
        mapped_lengths = [0.0] * len(existing_windows)
        for cell, poly in footprints.items():
          overlaps = [
            (i, length)
            for i, window in enumerate(existing_windows)
            if (length := poly.boundary.intersection(window).length) > TOL_GEOMETRY
          ]
          if overlaps:
            window_overlaps[cell] = overlaps
            for window_id, length in overlaps:
              mapped_lengths[window_id] += length
        for i, (mapped, expected) in enumerate(zip(mapped_lengths, window_lengths), start=1):
          if abs(mapped - expected) > TOL_GEOMETRY:
            raise ValueError(f"ExistingWindows line {i} does not align with the discretized facade")

      if any(t.story_count > 1 for t in constraint_definition.region_type_list):
        establish_vertical_cell_links(cells)
      record(extension_s=perf_counter()-phase)
      gen_started = perf_counter()
      candidates = assemble_cells_into_multistory_regions(
        cells, constraint_definition, access_lengths, window_lengths, window_overlaps, exterior_lengths
      )
      generation_s = perf_counter() - gen_started
      record(generation_s=generation_s, candidates=sum(map(len,candidates)))
      result = optimize_multistory_layout(constraint_definition, cells, candidates, export_csv=export_csv)
      result.update(
        geo_cell_list=cells,
        candidate_count=sum(map(len, candidates)),
        generation_s=generation_s,
      )
    except Exception as exc:
      logger.error("layout case={} status=error reason={}", case_name, " ".join(str(exc).splitlines()))
      raise

    logger.log(
      "INFO" if result["goal_value"] is not None else "WARNING",
      "layout case={} status={} cells={} candidates={} selected={} objective={} gap={} gen_ms={:.1f} "
      "solve_ms={:.1f} total_ms={:.1f}{}",
      case_name, result["status"], sum(map(len, cells)), result["candidate_count"],
      sum(map(len, result["selected_regions_list"])), result["goal_value"], result["gap"],
      1000 * generation_s, 1000 * result["solve_s"], 1000 * (perf_counter() - started),
      f" reason={result['reason']}" if "reason" in result else "",
    )
    record(status=result["status"], selected=sum(map(len,result["selected_regions_list"])))
    return result

  def normalize_and_discretize_geometry(self) -> list[list[GeometricCell]]:
    normalized_geo_spec_list = [
      normalize_geometric_specification(raw_geo_spec) for raw_geo_spec in self.raw_geo_spec_list
    ]  # Normalized geometric specifications.

    geo_cell_list = []  # Discretized geometric cells.
    for i in range(len(normalized_geo_spec_list)):
      geo_cell_list.append(
        discretize_geometry(normalized_geo_spec_list[i], self.partition_algorithm, self.target_cell_area)
      )
    return geo_cell_list

  def assemble_cells_and_commercial_layout_optimization(
    self, geo_cell_list: list[list[GeometricCell]], constraint_definition: ConstraintDefinition
  ) -> dict:
    region_candidates_list = assemble_cells_into_possible_regions(geo_cell_list, constraint_definition)
    result = optimize_commercial_layout(
      constraint_definition,
      geo_cell_list,
      region_candidates_list,
    )
    export_geocell_list(geo_cell_list, "cells_list")
    return result["selected_regions_list"]
