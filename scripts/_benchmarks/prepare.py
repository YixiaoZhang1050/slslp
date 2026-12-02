"""Discretize a D2 request and enumerate its candidate pool before optimization."""
import json
from time import perf_counter
import rhino3dm as rhino
import compas_conversions as cc
from app import _solve_strip_layout
from lib import run_records, strip_solver

class Captured(BaseException):
    """Local early return after candidate generation, not a solver failure."""
    pass


def prepare(req, scale):
    """Capture the joint instance at the production candidate-generation boundary."""
    params = {p['ParamName']: p['InnerTree'] for p in req['values']}

    def branch(name):
        return [[json.loads(v['data']) for v in b] for b in params[name].values()]

    begin = perf_counter()
    sb = [list(map(rhino.CommonObject.Decode, b)) for b in branch('SiteBoundary')]
    gv = [[rhino.Vector3d(v['X'], v['Y'], v['Z']) for v in b] for b in branch('GenerationVector')]
    boundaries = {f'{{0;{i}}}': b for i, b in enumerate(sb * scale)}
    vectors = {f'{{0;{i}}}': b for i, b in enumerate(gv * scale)}
    metrics = {}
    token = run_records.ACTIVE.set(metrics)
    original = strip_solver.assemble_cells_into_multistory_regions
    result = {}

    def capture(cells, definition, access, windows, overlaps, exterior):
        assert not windows and not overlaps
        start_grid = perf_counter()
        strips = [
            [
                dict(
                    poly=list(cc.compas_polygon_to_shapely_round(c.boundary).exterior.coords),
                    area=c.area,
                    access=access.get(c, 0),
                    exterior=exterior.get(c, 0),
                    start=c.is_start,
                    terminal=c.is_terminal,
                )
                for c in strip
            ]
            for strip in cells
        ]
        result.update(
            strips=strips,
            types=[t._asdict() for t in definition.region_type_list],
            rings=[not s[-1].is_terminal for s in cells],
            config=None,
            synergy=None,
            copies=scale,
            source_case='D2',
        )
        grid_end = perf_counter()
        groups = original(cells, definition, access, windows, overlaps, exterior)
        pool = []
        for strip, group in zip(cells, groups, strict=True):
            ids = {c: i for i, c in enumerate(strip)}
            pool.append(
                [
                    dict(
                        ids=[ids[c] for c in cand.cell_list],
                        type=cand.region_type.unit_name,
                        area=cand.area,
                        value=cand.region_type.rent,
                    )
                    for cand in group
                ]
            )
        result.update(
            groups=pool,
            shared_s=grid_end - begin,
            grid_export_s=grid_end - start_grid,
            candidate_gen_s=perf_counter() - grid_end,
        )
        raise Captured

    strip_solver.assemble_cells_into_multistory_regions = capture
    try:
        _solve_strip_layout(
            boundaries,
            vectors,
            branch('TargetCellArea')[0][0],
            branch('PartitionAlgorithm')[0][0],
            branch('Context')[0][0],
            branch('ConstraintDefinition')[0],
        )
    except Captured:
        pass
    finally:
        strip_solver.assemble_cells_into_multistory_regions = original
        run_records.ACTIVE.reset(token)
    return result | {k: metrics[k] for k in ('discretize_s', 'extension_s')}


