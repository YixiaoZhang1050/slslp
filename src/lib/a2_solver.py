import re
from time import perf_counter
from collections import defaultdict
import rhino3dm as r
import compas.geometry as cg
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union
import compas_conversions as cc
from .data_models import RegionType, ConstraintDefinition, GeometricSpecification
from .formatters import parse_constraints_from_strings
from .strip_solver import StripSolver
from .geometry_utils import compute_adjacency_rule, assemble_cells_into_multistory_regions, optimize_multistory_layout
from .run_records import record


def solve_a2(boundaries, vectors, tca, algorithm, context, rules, windows, access_edges):
    # Display floors in columns; align by their usable-outline bounding boxes.
    floor_curves=defaultdict(list)
    for path, curves in boundaries.items():
        floor_curves[int(re.findall(r'\d+',path)[0])].extend(curves)
    def points(c):return [(p.X,p.Y) for p in c.TryGetPolyline()]
    origins={f:(min(x for c in cs for x,y in points(c)),min(y for c in cs for x,y in points(c))) for f,cs in floor_curves.items()}
    if sorted(origins)!=[0,1,2]:raise ValueError('A2 expects floor paths 0, 1 and 2')
    specs=[]; offsets=[]
    for path, curves in boundaries.items():
        f,strip=map(int,re.findall(r'\d+',path));ox,oy=origins[f]
        ps=[cg.Polygon([(x-ox,y-oy,0) for x,y in points(c)[:-1]]) for c in curves]
        specs.append(GeometricSpecification(ps,[cg.Vector(v.X,v.Y,v.Z) for v in vectors[path]],compute_adjacency_rule(ps),strip,f));offsets.append((f,strip))
    begin=perf_counter();cells=StripSolver(specs,tca,algorithm).normalize_and_discretize_geometry()
    record(discretize_s=perf_counter()-begin,cells=sum(map(len,cells)))
    floor_outlines={f:unary_union([Polygon(points(c)) for c in cs]) for f,cs in floor_curves.items()}
    def floor_of(c):
        line=LineString(points(c))
        return min(origins,key=lambda f:floor_outlines[f].boundary.distance(line))
    wins=defaultdict(list);edges=defaultdict(list)
    for curves,target in [(windows,wins),(access_edges,edges)]:
        for curve in curves:
            f=floor_of(curve);ox,oy=origins[f];target[f].append(LineString([(round(x-ox,7),round(y-oy,7)) for x,y in points(curve)]))
    lengths=[]; indexed={}
    for f,ws in wins.items():
        indexed[f]=[(len(lengths)+i,w) for i,w in enumerate(ws)];lengths.extend(w.length for w in ws)
    access={};overlaps={};footprints={}
    for group in cells:
        for c in group:
            p=cc.compas_polygon_to_shapely_round(c.boundary);footprints[c]=p
            access[c]=p.boundary.intersection(unary_union(edges[c.floor_level])).length
            overlaps[c]=[(i,p.boundary.intersection(w).length) for i,w in indexed[c.floor_level] if p.boundary.intersection(w).length>1e-6]
    for f, entries in indexed.items():
        for i,w in entries:
            mapped=sum(length for c, pairs in overlaps.items() if c.floor_level==f for j,length in pairs if j==i)
            if abs(mapped-w.length)>1e-5:raise ValueError('A2 window does not align with floor facade')
    types=[]
    for d in parse_constraints_from_strings(rules):
        types.append(RegionType(**{k:v for k,v in d.items() if k in RegionType._fields}))
    definition=ConstraintDefinition(types);begin=perf_counter()
    candidates=assemble_cells_into_multistory_regions(cells,definition,access,tuple(lengths),overlaps)
    record(generation_s=perf_counter()-begin,candidates=sum(map(len,candidates)))
    result=optimize_multistory_layout(definition,cells,candidates,export_csv=False)
    if result.get('status') not in ('optimal','feasible'):raise ValueError('A2 infeasible: '+str(result.get('reason')))
    output=[{}, {}, {}, {}]
    def curve(p,f):
        ox,oy=origins[f];return r.PolylineCurve([r.Point3d(x+ox,y+oy,0) for x,y,*_ in p.exterior.coords])
    for group,(f,strip) in zip(cells,offsets):output[0][f'{f};{strip}']=[curve(footprints[c],f) for c in group]
    selected=[c for g in result['selected_regions_list'] for c in g];record(selected=len(selected))
    summaries=[]
    for uid,c in enumerate(selected):
        floors=defaultdict(list)
        for member in [*c.cell_list,*c.occupied_cells]:floors[member.floor_level].append(member)
        summaries.append(dict(id=uid+1,type=c.region_type.unit_name,area=c.area,floors={str(f):list(unary_union([footprints[m] for m in ms]).exterior.coords) for f,ms in floors.items()}))
        for f,members in floors.items():
            path=f'{f};{members[0].cell_index[0]}'
            output[1].setdefault(path,[]).append(curve(unary_union([footprints[m] for m in members]),f))
            output[2].setdefault(path,[]).append(sum(m.area for m in members))
            output[3].setdefault(path,[]).append(c.region_type.unit_name)
    record(dwelling_summary=summaries)
    return tuple(output)
