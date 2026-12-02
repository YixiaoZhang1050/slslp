"""Pair independently discretized adjacent-floor rooms without snapping cells."""
from collections import defaultdict
from shapely.ops import unary_union
from shapely.strtree import STRtree
import compas_conversions as cc
from .data_models import ConstraintDefinition, RegionCandidate


def assemble_duplex_candidates(strips, definition, access, window_lengths, windows, exterior):
    from .geometry_utils import assemble_cells_into_multistory_regions
    access = access or {}
    result = [[] for _ in strips]
    footprints = {c: cc.compas_polygon_to_shapely_round(c.boundary) for s in strips for c in s}
    for typ in definition.region_type_list:
        if typ.story_count not in (1, 2):
            raise ValueError('Only single-floor and two-floor dwellings are supported')
        if typ.story_count == 1:
            groups = assemble_cells_into_multistory_regions(strips, ConstraintDefinition([typ]), access,
                                                            window_lengths, windows, exterior)
            for out, group in zip(result, groups):
                out.extend(group)
            continue
        if not 0 < typ.min_vertical_overlap <= 1:
            raise ValueError('VerticalOverlap must be in (0,1]')
        # Area on the duplex type is TOTAL area. Each component is independently
        # tested for windows and shape; only the lower component requires entry.
        component = typ._replace(story_count=1, area_range=(1e-7, typ.area_range[1]),
                                 min_access=0, min_frontage=0)
        groups = assemble_cells_into_multistory_regions(strips, ConstraintDefinition([component]), access,
                                                        window_lengths, windows, exterior)
        by_floor = defaultdict(list)
        for index, group in enumerate(groups):
            for candidate in group:
                polygon = unary_union([footprints[c] for c in candidate.cell_list])
                if polygon.geom_type == 'Polygon' and polygon.is_valid and not polygon.interiors:
                    by_floor[candidate.floor_level].append((index, candidate, polygon))
        for floor, lower in by_floor.items():
            upper = by_floor.get(floor + 1, [])
            if not upper:
                continue
            tree = STRtree([p for _, _, p in upper])
            for index, bottom, bottom_poly in lower:
                if sum(access.get(c, 0) for c in bottom.cell_list) + 1e-6 < max(typ.min_access, typ.min_frontage):
                    continue
                for j in tree.query(bottom_poly, predicate='intersects'):
                    _, top, top_poly = upper[j]
                    area = bottom.area + top.area
                    if not typ.area_range[0] - 1e-6 <= area <= typ.area_range[1] + 1e-6:
                        continue
                    overlap = bottom_poly.intersection(top_poly).area
                    # Require the specified fraction on BOTH floors, not merely
                    # on the smaller footprint. Touching at an edge is insufficient.
                    if overlap <= 1e-8 or overlap + 1e-6 < typ.min_vertical_overlap * max(bottom_poly.area, top_poly.area):
                        continue
                    result[index].append(RegionCandidate(area=area, region_type=typ,
                        cell_list=list(bottom.cell_list), occupied_cells=list(top.cell_list),
                        story_count=2, floor_level=floor))
    return result
